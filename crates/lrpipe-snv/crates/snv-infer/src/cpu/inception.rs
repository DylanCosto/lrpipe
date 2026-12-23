//! DeepVariant's main network on the CPU.
//!
//! The stem, which has most of the network's work, looks at one image at a time and only makes the
//! rows of its maps that the image's reads have a part in. Those below are an empty image's.

use std::convert::Infallible;
use std::path::Path;

use super::conv::ConvScratch;
use super::{Conv, Epilogue, softmax};
use crate::Error;
use crate::inception::{
    CLASSES, IMAGE_LEN, IMAGE_SHAPE, ImageBatch, Layer, Network, Pooling, REACH, ROW_LEN, drawn_rows,
};

/// Images that go through the blocks together, so that the deeper layers, whose weights outweigh
/// one image's maps, read their weights once for several.
const BATCH: usize = 4;

/// The main network of DeepVariant's PacBio model, on the CPU in `float32`.
#[derive(Debug)]
pub struct CpuImageModel {
    network: Network<Conv>,
    /// What each layer of the stem makes of an empty image.
    empty: Vec<Maps>,
}

/// Feature maps of a few images, `[image][row][column][channel]`.
#[derive(Clone, Debug, Default)]
struct Maps {
    values: Vec<f32>,
    images: usize,
    height: usize,
    width: usize,
    channels: usize,
}

impl CpuImageModel {
    /// Loads the network from its SavedModel, the directory `path`.
    ///
    /// # Errors
    ///
    /// If the directory cannot be read or does not hold this network.
    pub fn load(path: &Path) -> Result<Self, Error> {
        Network::load(path).map(Self::new)
    }

    /// The model with this network.
    pub(crate) fn new(network: Network<Layer>) -> Self {
        let Ok(network) = network.map(|layer| Ok::<_, Infallible>(Conv::from(layer)));
        let (mut maps, mut scratch) = (Maps::default(), ConvScratch::default());
        maps.show(&[0; IMAGE_LEN], IMAGE_SHAPE[0]);
        let mut empty: Vec<Maps> = Vec::new();
        for layer in network.stem_layers() {
            let mut next = Maps::default();
            empty.last().unwrap_or(&maps).pass(layer, &mut next, &mut scratch);
            empty.push(next);
        }
        Self { network, empty }
    }

    /// The probabilities of the reference, one alternate allele and two for each of `images`.
    #[must_use]
    pub fn predict(&self, images: ImageBatch<'_>) -> Vec<[f32; CLASSES]> {
        let mut buffers = Buffers::default();
        let images: Vec<&[u8]> = images.iter().collect();
        images.chunks(BATCH).flat_map(|images| self.probabilities(images, &mut buffers)).collect()
    }

    /// Adds what the stem makes of the image whose first rows are `image`, and the rest empty, to
    /// the maps in `joined`. Works in `maps` and `next`.
    fn stem(&self, image: &[u8], [maps, next]: [&mut Maps; 2], joined: &mut Maps, scratch: &mut ConvScratch) {
        // How many rows of the maps are not an empty image's. A window of the first layer has three.
        let mut drawn = (image.len() / ROW_LEN).max(1);
        maps.show(image, (drawn + REACH).min(IMAGE_SHAPE[0]));
        for (i, (layer, empty)) in self.network.stem_layers().zip(&self.empty).enumerate() {
            maps.pass(layer, next, scratch);
            let (padding, stride) = layer.map_or((0, 2), |conv| (conv.padding[0], conv.stride));
            drawn = drawn_rows(drawn, padding, stride, empty.height);
            // The blocks see the whole map.
            let below = if i + 1 == self.empty.len() { empty.height } else { REACH };
            next.complete(drawn, below, empty);
            std::mem::swap(maps, next);
        }
        joined.add(maps);
    }

    fn probabilities(&self, images: &[&[u8]], buffers: &mut Buffers) -> Vec<[f32; CLASSES]> {
        let Buffers { maps, joined, pooled, chain, scratch } = buffers;
        maps.reset(0, 0, 0, 0);
        for image in images {
            let [one, next] = &mut *chain;
            self.stem(image, [one, next], maps, scratch);
        }
        for block in &self.network.blocks {
            let channels = block.iter().map(|branch| branch.outputs(maps.channels)).sum();
            let (mut at, [from, to]) = (0, &mut *chain);
            for branch in block {
                match branch.pooling {
                    Pooling::None => {}
                    Pooling::Average => maps.average(pooled),
                    Pooling::Largest => maps.largest(pooled),
                }
                let input = if branch.pooling == Pooling::None { &*maps } else { &*pooled };
                for (i, conv) in branch.chain.iter().enumerate() {
                    conv.apply(if i == 0 { input } else { from }, to, scratch);
                    std::mem::swap(from, to);
                }
                let input = if branch.chain.is_empty() { input } else { &*from };
                for conv in &branch.ends {
                    conv.apply(input, to, scratch);
                    joined.join(to, &mut at, channels);
                }
                if branch.ends.is_empty() {
                    joined.join(input, &mut at, channels);
                }
            }
            std::mem::swap(maps, joined);
        }
        let positions = maps.height * maps.width;
        let mut means = vec![0.0; maps.images * maps.channels];
        let images = maps.values.chunks_exact(positions * maps.channels);
        for (means, image) in means.chunks_exact_mut(maps.channels).zip(images) {
            for position in image.chunks_exact(maps.channels) {
                means.iter_mut().zip(position).for_each(|(mean, value)| *mean += value);
            }
            means.iter_mut().for_each(|mean| *mean /= positions as f32);
        }
        let mut probabilities = self.network.classes.forward(&means, maps.images, |x| x);
        let (rows, _) = probabilities.as_chunks_mut::<CLASSES>();
        rows.iter_mut().for_each(|row| softmax(row));
        rows.to_vec()
    }
}

/// Memory that the layers use again and again.
#[derive(Debug, Default)]
struct Buffers {
    maps: Maps,
    joined: Maps,
    pooled: Maps,
    chain: [Maps; 2],
    scratch: ConvScratch,
}

impl Conv {
    /// The convolution of `maps`, its batch norm and a ReLU, into `out`.
    fn apply(&self, maps: &Maps, out: &mut Maps, scratch: &mut ConvScratch) {
        let (height, width) = self.output_size(maps.height, maps.width);
        out.reset(maps.images, height, width, self.out_channels);
        let dims = (maps.images, maps.height, maps.width);
        self.forward(&maps.values, dims, Epilogue::Relu, &mut out.values, scratch);
    }
}

impl Maps {
    /// Makes these maps of the given shape, without values.
    fn reset(&mut self, images: usize, height: usize, width: usize, channels: usize) {
        self.values.clear();
        (self.images, self.height, self.width, self.channels) = (images, height, width, channels);
    }

    /// Makes this the first `height` rows of an image that has the rows `image`, and empty ones
    /// below them, scaled as DeepVariant scales them.
    fn show(&mut self, image: &[u8], height: usize) {
        let [_, width, channels] = IMAGE_SHAPE;
        self.reset(1, height, width, channels);
        let scaled = |value: u8| (f32::from(value) - 128.0) / 128.0;
        self.values.extend(image.iter().map(|&value| scaled(value)));
        self.values.resize(height * ROW_LEN, scaled(0));
    }

    /// Passes these maps through a layer of the stem, a convolution or else a max pool.
    fn pass(&self, layer: Option<&Conv>, out: &mut Self, scratch: &mut ConvScratch) {
        match layer {
            Some(conv) => conv.apply(self, out, scratch),
            None => self.largest(out),
        }
    }

    /// Keeps the first `drawn` rows of one image's map, and puts the next `below` of an `empty`
    /// image's under them, if it has as many.
    fn complete(&mut self, drawn: usize, below: usize, empty: &Self) {
        let row = self.width * self.channels;
        self.height = (drawn + below).min(empty.height);
        self.values.truncate(drawn * row);
        self.values.extend_from_slice(&empty.values[drawn * row..self.height * row]);
    }

    /// Adds the maps of more images.
    fn add(&mut self, more: &Self) {
        if self.images == 0 {
            self.reset(0, more.height, more.width, more.channels);
        }
        self.images += more.images;
        self.values.extend_from_slice(&more.values);
    }

    /// The values at the positions of `rows` and `columns` of an image.
    fn window(
        &self,
        image: usize,
        rows: std::ops::Range<usize>,
        columns: std::ops::Range<usize>,
    ) -> impl Iterator<Item = &[f32]> {
        rows.flat_map(move |y| {
            let start = (image * self.height + y) * self.width;
            let row = &self.values[(start + columns.start) * self.channels..(start + columns.end) * self.channels];
            row.chunks_exact(self.channels)
        })
    }

    /// The largest values of 3x3 positions, at every second position whose 3x3 are all inside.
    fn largest(&self, out: &mut Self) {
        out.reset(self.images, (self.height - 1) / 2, (self.width - 1) / 2, self.channels);
        for image in 0..self.images {
            for y in 0..out.height {
                for x in 0..out.width {
                    let at = out.values.len();
                    out.values.resize(at + self.channels, f32::NEG_INFINITY);
                    for position in self.window(image, 2 * y..2 * y + 3, 2 * x..2 * x + 3) {
                        out.values[at..].iter_mut().zip(position).for_each(|(most, &value)| *most = most.max(value));
                    }
                }
            }
        }
    }

    /// The means of the 3x3 positions around each, of those that are inside.
    fn average(&self, out: &mut Self) {
        out.reset(self.images, self.height, self.width, self.channels);
        let around = |at: usize, len: usize| at.saturating_sub(1)..(at + 2).min(len);
        for image in 0..self.images {
            for y in 0..out.height {
                for x in 0..out.width {
                    let (rows, columns) = (around(y, self.height), around(x, self.width));
                    let count = (rows.len() * columns.len()) as f32;
                    let at = out.values.len();
                    out.values.resize(at + self.channels, 0.0);
                    for position in self.window(image, rows, columns) {
                        out.values[at..].iter_mut().zip(position).for_each(|(sum, value)| *sum += value);
                    }
                    out.values[at..].iter_mut().for_each(|sum| *sum /= count);
                }
            }
        }
    }

    /// Puts `part` into these maps of `channels` channels, from channel `at` on, and moves that.
    fn join(&mut self, part: &Self, at: &mut usize, channels: usize) {
        if *at == 0 {
            self.reset(part.images, part.height, part.width, channels);
            self.values.resize(part.images * part.height * part.width * channels, 0.0);
        }
        let positions = part.values.chunks_exact(part.channels);
        for (joined, part) in self.values.chunks_exact_mut(channels).zip(positions) {
            joined[*at..][..part.len()].copy_from_slice(part);
        }
        *at += part.channels;
    }
}
