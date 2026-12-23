//! DeepVariant's main network, an InceptionV3 that looks at pileup images, as its model file has
//! it: every backend runs it from here.

use std::path::Path;

use crate::Error;
use crate::cpu::{Dense, Weights};
use crate::saved_model::read_variables;

/// Rows, columns and channels of the images that DeepVariant's PacBio model looks at.
pub const IMAGE_SHAPE: [usize; 3] = [100, 147, 10];

/// Bytes in a row of one of those images.
pub(crate) const ROW_LEN: usize = IMAGE_SHAPE[1] * IMAGE_SHAPE[2];

/// Bytes in one of those images.
pub const IMAGE_LEN: usize = IMAGE_SHAPE[0] * ROW_LEN;

/// The probabilities of the reference, one alternate allele and two.
pub(crate) const CLASSES: usize = 3;

/// Keras's `epsilon` in every batch norm.
const EPSILON: f32 = 1e-3;

/// The convolutions, by number, whose kernel stays inside its input (the rest have zeros around
/// it, so that the output is as large), and those that move two positions at a time.
const INSIDE: [usize; 8] = [0, 1, 3, 4, 26, 29, 71, 75];
const STRIDED: [usize; 5] = [0, 26, 29, 71, 75];

/// A weight this small has no part in a result: the values it multiplies would have to pass 1e12,
/// and a batch norm keeps them near 1. Training leaves whole channels of such weights.
const NEGLIGIBLE: f32 = 1e-20;

/// Convolutions in the two halves of the stem, each before a max pool.
const STEM: [usize; 2] = [3, 2];

/// What a branch does with its input before the convolutions: 3x3 pools, the average one at every
/// position and the largest one inside the input at every second.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Pooling {
    None,
    Average,
    Largest,
}

/// The branches of a block: the pooling, how many convolutions follow one another, and how many
/// then share the output of those.
type Shape = &'static [(Pooling, usize, usize)];

/// The blocks `mixed0` to `mixed10`, whose convolutions are numbered in this order.
const BLOCKS: [Shape; 11] = {
    use Pooling::{Average, Largest, None};
    const WIDE: Shape = &[(None, 0, 1), (None, 1, 1), (None, 2, 1), (Average, 0, 1)];
    const FACTORED: Shape = &[(None, 0, 1), (None, 2, 1), (None, 4, 1), (Average, 0, 1)];
    const SPLIT: Shape = &[(None, 0, 1), (None, 1, 2), (None, 2, 2), (Average, 0, 1)];
    const SMALLER: [Shape; 2] =
        [&[(None, 0, 1), (None, 2, 1), (Largest, 0, 0)], &[(None, 1, 1), (None, 3, 1), (Largest, 0, 0)]];
    [WIDE, WIDE, WIDE, SMALLER[0], FACTORED, FACTORED, FACTORED, FACTORED, SMALLER[1], SPLIT, SPLIT]
};

/// The rows below a map's own that a layer of the stem reads, whose windows are three rows high.
pub(crate) const REACH: usize = 2;

/// Images for the network, one after another, each without the empty rows at its bottom, whose
/// bytes are all 0.
///
/// An image has a row for each read, and most have far fewer than would fill them. What the first
/// layers make of the empty rows is the same for every image, so the networks work it out once.
#[derive(Clone, Copy, Debug)]
pub struct ImageBatch<'a> {
    rows: &'a [u8],
    bytes: &'a [u8],
}

impl<'a> ImageBatch<'a> {
    /// The images of which `bytes` are the first rows, `[row][column][channel]` as
    /// [`IMAGE_SHAPE`] has them, so many of each as `rows` says.
    ///
    /// # Errors
    ///
    /// [`Error::InputLength`] if there are more or fewer `bytes` than those rows have, or an image
    /// is said to have more rows than there are in one.
    pub fn new(rows: &'a [u8], bytes: &'a [u8]) -> Result<Self, Error> {
        if let Some(&rows) = rows.iter().find(|&&rows| usize::from(rows) > IMAGE_SHAPE[0]) {
            return Err(Error::InputLength { len: usize::from(rows) * ROW_LEN, tensor_len: IMAGE_LEN });
        }
        let expected = rows.iter().map(|&rows| usize::from(rows)).sum::<usize>() * ROW_LEN;
        if bytes.len() != expected {
            return Err(Error::InputLength { len: bytes.len(), tensor_len: expected });
        }
        Ok(Self { rows, bytes })
    }

    /// How many images there are.
    #[must_use]
    pub fn len(&self) -> usize {
        self.rows.len()
    }

    /// Whether there are none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// The bytes of each image's first rows.
    pub(crate) fn iter(self) -> impl Iterator<Item = &'a [u8]> {
        let mut rest = self.bytes;
        self.rows.iter().map(move |&rows| {
            let (image, after) = rest.split_at(usize::from(rows) * ROW_LEN);
            rest = after;
            image
        })
    }
}

/// The rows of a map that can differ from those of an empty image's, if of the map it is made from
/// only the first `drawn` do. `height` is how many it has, the first of them made from the rows
/// from `padding` above the other's first on, and each of the next from rows `stride` further down.
pub(crate) fn drawn_rows(drawn: usize, padding: usize, stride: usize, height: usize) -> usize {
    (drawn + padding).div_ceil(stride).min(height)
}

/// The network, with its convolutions as `C`.
#[derive(Debug)]
pub(crate) struct Network<C> {
    /// Convolutions one after another, in two halves with a max pool after each.
    pub(crate) stem: [Vec<C>; 2],
    pub(crate) blocks: Vec<Vec<Branch<C>>>,
    /// From the mean over the last block's positions to the classes, before the softmax.
    pub(crate) classes: Dense,
}

/// One of the paths through a block. Their outputs are joined channel by channel.
#[derive(Debug)]
pub(crate) struct Branch<C> {
    pub(crate) pooling: Pooling,
    /// Convolutions one after another.
    pub(crate) chain: Vec<C>,
    /// The last ones, which share the output of those.
    pub(crate) ends: Vec<C>,
}

/// A convolution without a bias, and the batch norm after it. A ReLU follows both.
#[derive(Debug)]
pub(crate) struct Layer {
    /// Rows and columns of the kernel.
    pub(crate) kernel: [usize; 2],
    pub(crate) inputs: usize,
    pub(crate) outputs: usize,
    pub(crate) stride: usize,
    /// Rows of zeros above and below the input, and columns of them left and right.
    pub(crate) padding: [usize; 2],
    /// `[row][column][input][output]`.
    pub(crate) weight: Vec<f32>,
    /// What the batch norm multiplies each output by, and what it adds then.
    pub(crate) scale: Vec<f32>,
    pub(crate) bias: Vec<f32>,
}

impl Network<Layer> {
    /// Loads the network from its SavedModel, the directory `path`, without the channels that are
    /// always 0.
    ///
    /// # Errors
    ///
    /// If the directory cannot be read or does not hold this network.
    pub(crate) fn load(path: &Path) -> Result<Self, Error> {
        let mut weights = Weights::new(path, read_variables(path)?);
        let mut network = Self::from_weights(&mut weights)?;
        if !network.drop_dead_channels() {
            return Err(weights.bad("a block of the network is always 0".to_owned()));
        }
        Ok(network)
    }

    /// Takes out the channels whose weights are negligible and whose bias is negative, which the
    /// ReLU makes 0 whatever the image: the sums that leaves are the same without their zeros.
    /// Returns whether every block still has a channel.
    fn drop_dead_channels(&mut self) -> bool {
        // The channels that are left of the maps so far, and how many there were.
        let (mut live, mut channels): (Vec<_>, _) = ((0..IMAGE_SHAPE[2]).collect(), IMAGE_SHAPE[2]);
        for layer in self.stem.iter_mut().flatten() {
            channels = layer.outputs;
            live = layer.drop_dead_channels(&live, 1);
        }
        for block in &mut self.blocks {
            let (mut joined, mut at) = (Vec::new(), 0);
            block.retain_mut(|branch| {
                if branch.ends.is_empty() {
                    joined.extend(live.iter().map(|channel| at + channel));
                    at += channels;
                    return true;
                }
                let mut inside = live.clone();
                for layer in &mut branch.chain {
                    inside = layer.drop_dead_channels(&inside, 1);
                }
                branch.ends.retain_mut(|layer| {
                    let outputs = layer.outputs;
                    joined.extend(layer.drop_dead_channels(&inside, 0).iter().map(|channel| at + channel));
                    at += outputs;
                    layer.outputs > 0
                });
                !branch.ends.is_empty()
            });
            (live, channels) = (joined, at);
        }
        let rows = self.classes.weight.as_chunks::<CLASSES>().0;
        self.classes.weight = live.iter().flat_map(|&channel| rows[channel]).collect();
        !live.is_empty()
    }

    pub(crate) fn from_weights(weights: &mut Weights) -> Result<Self, Error> {
        let mut channels = IMAGE_SHAPE[2];
        let mut numbers = 0..;
        let mut layer = |inputs| Layer::from_weights(weights, numbers.next().expect("no end"), inputs);
        let mut chain = |len, inputs: &mut usize| {
            let layers = (0..len).map(|_| {
                let next = layer(*inputs)?;
                *inputs = next.outputs;
                Ok(next)
            });
            layers.collect::<Result<Vec<_>, Error>>()
        };
        let stem = [chain(STEM[0], &mut channels)?, chain(STEM[1], &mut channels)?];
        let mut blocks = Vec::with_capacity(BLOCKS.len());
        for shape in BLOCKS {
            let mut joined = 0;
            let mut branches = Vec::with_capacity(shape.len());
            for &(pooling, len, sharing) in shape {
                let mut inputs = channels;
                let branch = Branch {
                    pooling,
                    chain: chain(len, &mut inputs)?,
                    ends: (0..sharing)
                        .map(|_| Ok(chain(1, &mut inputs.clone())?.remove(0)))
                        .collect::<Result<_, Error>>()?,
                };
                joined += branch.outputs(channels);
                branches.push(branch);
            }
            blocks.push(branches);
            channels = joined;
        }
        let (shape, weight) = weights.take("classification/kernel")?;
        if shape != [channels, CLASSES] {
            return Err(weights.bad(format!("the classes' weights have shape {shape:?}, expected [{channels}, 3]")));
        }
        let classes = Dense { weight, bias: weights.take_vector("classification/bias", CLASSES)? };
        Ok(Self { stem, blocks, classes })
    }
}

impl<C> Network<C> {
    /// The layers of the stem in order: a convolution, or `None` for a max pool.
    pub(crate) fn stem_layers(&self) -> impl Iterator<Item = Option<&C>> {
        self.stem.iter().flat_map(|half| half.iter().map(Some).chain([None]))
    }

    /// The same network with its convolutions as `make` makes them.
    pub(crate) fn map<D, E>(self, mut make: impl FnMut(C) -> Result<D, E>) -> Result<Network<D>, E> {
        let mut all = |layers: Vec<C>| layers.into_iter().map(&mut make).collect::<Result<Vec<_>, _>>();
        let [first, second] = self.stem;
        let stem = [all(first)?, all(second)?];
        let mut branch = |b: Branch<C>| Ok(Branch { pooling: b.pooling, chain: all(b.chain)?, ends: all(b.ends)? });
        let mut blocks = Vec::with_capacity(self.blocks.len());
        for block in self.blocks {
            blocks.push(block.into_iter().map(&mut branch).collect::<Result<_, _>>()?);
        }
        Ok(Network { stem, blocks, classes: self.classes })
    }
}

/// A convolution, as far as the shape of what comes out of it goes.
pub(crate) trait Outputs {
    fn outputs(&self) -> usize;
}

impl Outputs for Layer {
    fn outputs(&self) -> usize {
        self.outputs
    }
}

impl<C: Outputs> Branch<C> {
    /// The channels of the branch's output, if its input has `inputs`.
    pub(crate) fn outputs(&self, inputs: usize) -> usize {
        // A branch without convolutions only pools.
        if self.ends.is_empty() { inputs } else { self.ends.iter().map(Outputs::outputs).sum() }
    }
}

impl Layer {
    /// Takes out the outputs that are always 0, unless that leaves fewer than `least`, and the
    /// inputs that are not in `inputs`. Returns the numbers of the outputs that are left.
    fn drop_dead_channels(&mut self, inputs: &[usize], least: usize) -> Vec<usize> {
        let taps = self.weight.chunks_exact(self.inputs * self.outputs);
        let rows: Vec<&[f32]> =
            taps.flat_map(|tap| inputs.iter().map(|&input| &tap[input * self.outputs..][..self.outputs])).collect();
        let mut alive: Vec<bool> = self.bias.iter().map(|&bias| bias >= 0.0).collect();
        for row in &rows {
            alive.iter_mut().zip(*row).for_each(|(alive, weight)| *alive |= weight.abs() >= NEGLIGIBLE);
        }
        let mut left: Vec<usize> = (0..self.outputs).filter(|&output| alive[output]).collect();
        if left.len() < least {
            left = (0..least).collect();
        }
        let of_left = |values: &[f32]| left.iter().map(|&output| values[output]).collect::<Vec<_>>();
        self.weight = rows.iter().flat_map(|row| of_left(row)).collect();
        (self.scale, self.bias) = (of_left(&self.scale), of_left(&self.bias));
        (self.inputs, self.outputs) = (inputs.len(), left.len());
        left
    }

    /// Convolution `number` and its batch norm, for `inputs` channels.
    fn from_weights(weights: &mut Weights, number: usize, inputs: usize) -> Result<Self, Error> {
        let suffix = if number == 0 { String::new() } else { format!("_{number}") };
        let name = format!("conv2d{suffix}/kernel");
        let (shape, weight) = weights.take(&name)?;
        let [height, width, found, outputs] = weights.dims(&name, &shape)?;
        if found != inputs {
            return Err(weights.bad(format!("{name} takes {found} channels, expected {inputs}")));
        }
        let mut norm = |kind: &str| weights.take_vector(&format!("batch_normalization{suffix}/{kind}"), outputs);
        let (beta, mean, variance) = (norm("beta")?, norm("moving_mean")?, norm("moving_variance")?);
        let scale: Vec<f32> = variance.iter().map(|v| 1.0 / (v + EPSILON).sqrt()).collect();
        let bias = beta.iter().zip(&mean).zip(&scale).map(|((beta, mean), scale)| beta - mean * scale).collect();
        let padding = if INSIDE.contains(&number) { [0, 0] } else { [(height - 1) / 2, (width - 1) / 2] };
        let stride = if STRIDED.contains(&number) { 2 } else { 1 };
        Ok(Self { kernel: [height, width], inputs, outputs, stride, padding, weight, scale, bias })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cpu::CpuImageModel;
    use crate::cpu::synthetic::{first_rows, image_network, images, largest_difference};

    #[test]
    fn channels_that_are_always_0_have_no_part_in_the_answers() {
        // Outputs of a convolution that only negligible weights lead to, and whose bias is negative.
        fn silence(layer: &mut Layer, outputs: std::ops::Range<usize>) {
            for weights in layer.weight.chunks_exact_mut(layer.outputs) {
                weights[outputs.clone()].fill(1e-25);
            }
            layer.bias[outputs].fill(-0.1);
        }
        let network = || {
            let mut network = image_network();
            silence(&mut network.stem[0][0], 2..5);
            silence(&mut network.stem[1][1], 40..48);
            // A branch's only end, all of a layer inside a branch, and one of two ends.
            silence(&mut network.blocks[1][0].ends[0], 0..16);
            silence(&mut network.blocks[4][2].chain[1], 0..32);
            silence(&mut network.blocks[9][1].ends[1], 0..96);
            network
        };
        let mut fewer = network();
        assert!(fewer.drop_dead_channels());
        assert_eq!((fewer.stem[0][0].outputs, fewer.stem[0][1].inputs, fewer.stem[1][1].outputs), (5, 5, 40));
        assert_eq!((fewer.blocks[1].len(), fewer.blocks[9][1].ends.len()), (3, 1));
        assert_eq!(fewer.blocks[4][2].chain[1].outputs, 1, "a layer inside a branch keeps an output");

        let rows = [60, 25];
        let bytes = first_rows(&images(&rows), &rows);
        let images = ImageBatch::new(&rows, &bytes).expect("two images");
        let [all, fewer] = [network(), fewer].map(|network| CpuImageModel::new(network).predict(images));
        let difference = largest_difference(all.as_flattened(), fewer.as_flattened());
        assert!(difference < 1e-5, "largest difference {difference}");

        let mut dead = image_network();
        for layer in dead.blocks[10].iter_mut().flat_map(|branch| &mut branch.ends) {
            silence(layer, 0..layer.outputs);
        }
        assert!(!dead.drop_dead_channels(), "nothing is left of the last block");
    }

    #[test]
    fn images_are_as_long_as_their_rows() {
        let bytes: Vec<u8> = (0..3 * ROW_LEN).map(|i| (i / ROW_LEN) as u8).collect();
        let images = ImageBatch::new(&[2, 0, 1], &bytes).expect("three rows");
        assert_eq!((images.len(), images.is_empty()), (3, false));
        let first: Vec<Option<u8>> = images.iter().map(|image| image.first().copied()).collect();
        assert_eq!(first, [Some(0), None, Some(2)]);
        assert_eq!(images.iter().map(|image| image.len() / ROW_LEN).collect::<Vec<_>>(), [2, 0, 1]);

        ImageBatch::new(&[1, 1], &bytes).expect_err("a row too many");
        ImageBatch::new(&[4], &bytes).expect_err("a row too few");
        let too_high = vec![0; 101 * ROW_LEN];
        ImageBatch::new(&[101], &too_high).expect_err("an image has 100 rows");
    }

    /// The rows a layer makes of its input's first ones, against every row it reads.
    #[test]
    fn a_row_differs_if_one_that_it_is_made_from_does() {
        // The stem's windows: their rows, the rows of zeros above the input, and the stride.
        for (kernel, padding, stride) in [(3, 0, 2), (3, 0, 1), (3, 1, 1), (1, 0, 1)] {
            for input in 5..=20 {
                let height = (input + 2 * padding - kernel) / stride + 1;
                for drawn in 0..=input {
                    let differs = |row: usize| (row * stride..row * stride + kernel).any(|at| at < drawn + padding);
                    let expected = (0..height).filter(|&row| differs(row)).count();
                    let rows = drawn_rows(drawn, padding, stride, height);
                    assert_eq!(rows, expected, "{drawn} of {input} rows, kernel {kernel}, stride {stride}");
                    // No row that is drawn is made from one further down than the maps are kept.
                    assert!(rows == 0 || (rows - 1) * stride + kernel <= drawn + padding + REACH);
                }
            }
        }
    }
}
