//! DeepVariant's main network on the GPU.
//!
//! Images that have about as many rows go through the network together. Of the maps in its stem,
//! which are large, only the rows are made that the images' reads have a part in. Those below are
//! an empty image's.

use std::collections::VecDeque;
use std::path::Path;
use std::sync::Arc;

use cudarc::driver::{CudaEvent, CudaSlice, CudaStream, PushKernelArg};

use super::{
    Activation, Address, Buffer, DeviceConv, DeviceDense, DevicePointer, Direction, Gpu, Maps, NULL, Networks,
    Rounding, Staging, backend,
};
use crate::Error;
use crate::inception::{
    CLASSES, IMAGE_LEN, IMAGE_SHAPE, ImageBatch, Layer, Network, Pooling, REACH, ROW_LEN, drawn_rows,
};

/// The main network of DeepVariant's PacBio model, in Rust kernels on a CUDA GPU. Convolutions
/// round their operands to TF32, as TensorFlow lets cuDNN do.
#[derive(Debug)]
pub struct GpuImageModel {
    gpu: Gpu,
    /// Copies images to the device while the network runs on the others.
    copies: Arc<CudaStream>,
    network: Network<DeviceConv>,
    classes: DeviceDense,
    /// What each layer of the stem makes of an empty image.
    empty: Vec<CudaSlice<f32>>,
    buffers: Buffers,
    /// Batches that have not been asked about, in the order they were begun.
    begun: VecDeque<Batch>,
    /// The memory of batches that are finished.
    spare: Vec<Ends>,
}

/// Images that were given to the GPU.
#[derive(Debug)]
struct Batch {
    /// Their places among those given, in the order the GPU has them.
    order: Vec<usize>,
    ends: Ends,
    /// The end of the copy of their probabilities.
    done: CudaEvent,
}

/// Where a batch's images start and its probabilities end.
#[derive(Debug)]
struct Ends {
    upload: Staging<u8>,
    images: Buffer<u8>,
    download: Staging<f32>,
}

/// Memory that every group of images goes through, one after another.
#[derive(Debug, Default)]
struct Buffers {
    maps: [Buffer<f32>; 2],
    pooled: Buffer<f32>,
    chain: [Buffer<f32>; 2],
    means: Buffer<f32>,
    logits: Buffer<f32>,
    probabilities: Buffer<f32>,
}

/// Values per image that the stem's maps, a block's maps and the maps inside a branch take at most.
const STEM_VALUES: usize = 47 * 71 * 64;
const BLOCK_VALUES: usize = 10 * 16 * 288;
const BRANCH_VALUES: usize = 10 * 16 * 96;

/// Images that go through the network together at most, so that what one layer writes is still in
/// the device's cache when the next reads it.
const GROUP: usize = 256;

/// Images of a batch in [`GpuImageModel::predict`].
const BATCH: usize = 1024;

/// Batches that are under way at once in [`GpuImageModel::predict`]: one that the network runs on,
/// and one that is copied to the device.
const UNDER_WAY: usize = 2;

/// The maps of a group of images: `[image][row][column][channel]`.
#[derive(Clone, Copy, Debug)]
struct Shape {
    images: usize,
    height: usize,
    width: usize,
    channels: usize,
    /// The rows at the top of each map that are not those of an empty image's.
    drawn: usize,
}

impl Shape {
    /// Of whole images, of which only the first `drawn` rows are not empty.
    fn of_images(images: usize, drawn: usize) -> Self {
        let [height, width, channels] = IMAGE_SHAPE;
        Self { images, height, width, channels, drawn }
    }

    /// The values in a map.
    fn values(self) -> usize {
        self.height * self.width * self.channels
    }

    /// What a layer of the stem makes of these maps: a convolution, or else a max pool.
    fn after(self, layer: Option<&DeviceConv>) -> Result<Self, Error> {
        let (height, width, channels, padding, stride) = match layer {
            Some(conv) => {
                let sliding = conv.sliding(self.height, self.width)?;
                (sliding.oh as usize, sliding.ow as usize, conv.outputs, conv.padding[0], conv.stride)
            }
            None => ((self.height - 1) / 2, (self.width - 1) / 2, self.channels, 0, 2),
        };
        Ok(Self { height, width, channels, drawn: drawn_rows(self.drawn, padding, stride, height), ..self })
    }
}

impl GpuImageModel {
    /// Loads the network from its SavedModel, the directory `path`, onto CUDA device `device`.
    ///
    /// # Errors
    ///
    /// As [`CpuImageModel::load`](crate::CpuImageModel::load), and if the CUDA driver or NVRTC is
    /// missing, the device does not exist, or the kernels cannot be compiled or the weights copied.
    pub fn load(path: &Path, device: usize) -> Result<Self, Error> {
        Self::on(Network::load(path)?, Gpu::new(device, Networks::DeepVariant)?)
    }

    /// `network` on `gpu`.
    pub(crate) fn on(network: Network<Layer>, gpu: Gpu) -> Result<Self, Error> {
        // cuDNN rounds the operands of every convolution to TF32 but those of the first, which it
        // does not run on the tensor cores.
        let mut rounding = Rounding::Float32;
        let network = network.map(|layer| {
            let rounding = std::mem::replace(&mut rounding, Rounding::Tf32);
            DeviceConv::from_layer(&gpu, &layer, rounding)
        })?;
        Ok(Self {
            classes: DeviceDense::new(&gpu, &network.classes)?,
            copies: gpu.stream.context().new_stream().map_err(backend)?,
            empty: Self::empty_maps(&gpu, &network)?,
            gpu,
            network,
            buffers: Buffers::default(),
            begun: VecDeque::new(),
            spare: Vec::new(),
        })
    }

    /// What each layer of the stem makes of an empty image.
    fn empty_maps(gpu: &Gpu, network: &Network<DeviceConv>) -> Result<Vec<CudaSlice<f32>>, Error> {
        let image = gpu.upload(&[0_u8; IMAGE_LEN][..])?;
        let mut input = Maps::Images { at: image.ptr(&gpu.stream), height: IMAGE_SHAPE[0] };
        let mut shape = Shape::of_images(1, IMAGE_SHAPE[0]);
        let mut empty = Vec::new();
        for layer in network.stem_layers() {
            let after = shape.after(layer)?;
            let maps = gpu.stream.alloc_zeros(after.values()).map_err(backend)?;
            let at = maps.ptr(&gpu.stream);
            gpu.stem_layer(layer, input, shape, after, at)?;
            (input, shape) = (Maps::Floats(at), after);
            empty.push(maps);
        }
        // What the kernels read must not go before they are done.
        gpu.stream.synchronize().map_err(backend)?;
        Ok(empty)
    }

    /// The probabilities of the reference, one alternate allele and two for each of `images`.
    ///
    /// # Errors
    ///
    /// [`Error::Backend`] if the GPU fails.
    pub fn predict(&mut self, images: ImageBatch<'_>) -> Result<Vec<[f32; CLASSES]>, Error> {
        let mut probabilities = Vec::with_capacity(images.len());
        let images: Vec<&[u8]> = images.iter().collect();
        for images in images.chunks(BATCH) {
            if self.begun.len() == UNDER_WAY {
                probabilities.extend(self.finish()?);
            }
            self.begin_all(images)?;
        }
        while !self.begun.is_empty() {
            probabilities.extend(self.finish()?);
        }
        Ok(probabilities)
    }

    /// Begins to look at a batch of images, those of `images` one after another, and returns before
    /// the GPU is done. [`finish`](Self::finish) has the answers.
    ///
    /// The images are on their way to the GPU while it looks at the batch before, so that it need
    /// not wait for them if there are always two batches under way.
    ///
    /// # Errors
    ///
    /// As [`predict`](Self::predict).
    pub fn begin(&mut self, images: &[ImageBatch<'_>]) -> Result<(), Error> {
        self.begin_all(&images.iter().flat_map(|images| images.iter()).collect::<Vec<_>>())
    }

    /// [`begin`](Self::begin) with the first rows of each image.
    fn begin_all(&mut self, images: &[&[u8]]) -> Result<(), Error> {
        let mut order: Vec<usize> = (0..images.len()).collect();
        order.sort_by_key(|&i| images[i].len());
        let group_len = images.len().div_ceil(images.len().div_ceil(GROUP).max(1)).max(1);
        // For each group how many images it has, how many rows of them are not empty, and how many
        // the first layer reads.
        let groups: Vec<[usize; 3]> = order
            .chunks(group_len)
            .map(|group| {
                let drawn = group.last().map_or(0, |&i| images[i].len() / ROW_LEN).max(1);
                [group.len(), drawn, (drawn + REACH).min(IMAGE_SHAPE[0])]
            })
            .collect();
        let len = groups.iter().map(|[count, _, height]| count * height * ROW_LEN).sum();

        let mut ends = self.spare.pop().unwrap_or_else(|| Ends {
            upload: Staging::new(Direction::ToDevice),
            images: Buffer::default(),
            download: Staging::new(Direction::ToHost),
        });
        let mut on_device = ends.images.ptr(&self.copies, len)?;
        ends.upload.upload_with(&self.copies, len, on_device, |mut to| {
            for (group, [_, _, height]) in order.chunks(group_len).zip(&groups) {
                for &i in group {
                    let (image, after) = std::mem::take(&mut to).split_at_mut(height * ROW_LEN);
                    let (rows, below) = image.split_at_mut(images[i].len());
                    rows.copy_from_slice(images[i]);
                    below.fill(0);
                    to = after;
                }
            }
        })?;
        self.gpu.stream.join(&self.copies).map_err(backend)?;

        let found = self.buffers.probabilities.ptr(&self.gpu.stream, order.len() * CLASSES)?;
        let mut to = found;
        for [count, drawn, height] in groups {
            self.forward(Maps::Images { at: on_device, height }, Shape::of_images(count, drawn), to)?;
            on_device += (count * height * ROW_LEN) as DevicePointer;
            to += (count * CLASSES * size_of::<f32>()) as DevicePointer;
        }
        ends.download.queue(&self.gpu.stream, found, order.len() * CLASSES)?;
        let done = self.gpu.stream.record_event(None).map_err(backend)?;
        self.begun.push_back(Batch { order, ends, done });
        Ok(())
    }

    /// The batches that were begun and not finished.
    #[must_use]
    pub fn under_way(&self) -> usize {
        self.begun.len()
    }

    /// Waits for the batch that was begun first, and returns what [`predict`](Self::predict) does
    /// of its images: nothing if none is under way.
    ///
    /// # Errors
    ///
    /// [`Error::Backend`] if the GPU fails.
    pub fn finish(&mut self) -> Result<Vec<[f32; CLASSES]>, Error> {
        let Some(Batch { order, mut ends, done }) = self.begun.pop_front() else { return Ok(Vec::new()) };
        done.synchronize().map_err(backend)?;
        let mut probabilities = vec![[0.0; CLASSES]; order.len()];
        for (&i, &found) in order.iter().zip(ends.download.read(order.len() * CLASSES)?.as_chunks().0) {
            probabilities[i] = found;
        }
        self.spare.push(ends);
        Ok(probabilities)
    }

    /// Queues the network's kernels for a group of `images`, whose probabilities go to
    /// `probabilities`.
    fn forward(&mut self, images: Maps, mut shape: Shape, probabilities: DevicePointer) -> Result<(), Error> {
        let (gpu, buffers, n) = (&self.gpu, &mut self.buffers, shape.images);
        let stream = &gpu.stream;
        let buffer = |buffer: &mut Buffer<f32>, values: usize| buffer.ptr(stream, n * values);
        let [a, b] = &mut buffers.maps;
        let [mut maps, mut next] = [buffer(a, STEM_VALUES)?, buffer(b, STEM_VALUES)?];
        let pooled = buffer(&mut buffers.pooled, BLOCK_VALUES)?;
        let [a, b] = &mut buffers.chain;
        let chain = [buffer(a, BRANCH_VALUES)?, buffer(b, BRANCH_VALUES)?];

        let mut input = images;
        for (i, (layer, empty)) in self.network.stem_layers().zip(&self.empty).enumerate() {
            let after = shape.after(layer)?;
            gpu.stem_layer(layer, input, shape, after, next)?;
            // The blocks see the whole map.
            let below = if i + 1 == self.empty.len() { after.height } else { REACH };
            gpu.fill_rows(empty.ptr(stream), next, after, below)?;
            (maps, next, shape) = (next, maps, after);
            input = Maps::Floats(maps);
        }
        let Shape { height, width, mut channels, .. } = shape;
        let mut size = (height, width);
        for block in &self.network.blocks {
            let joined: usize = block.iter().map(|branch| branch.outputs(channels)).sum();
            // Where the next output's channels start, and the size of the block's maps.
            let (mut at, mut after) = (next, size);
            for branch in block {
                let (mut from, mut size) = (maps, size);
                match branch.pooling {
                    Pooling::None => {}
                    Pooling::Average => {
                        gpu.pool(Pooling::Average, maps, (n, size.0, size.1, channels), size.0, (pooled, channels))?;
                        from = pooled;
                    }
                    Pooling::Largest => {
                        let rows = (size.0 - 1) / 2;
                        after = gpu.pool(Pooling::Largest, maps, (n, size.0, size.1, channels), rows, (at, joined))?;
                        at += (channels * size_of::<f32>()) as DevicePointer;
                    }
                }
                for (i, conv) in branch.chain.iter().enumerate() {
                    let to = chain[i % 2];
                    size = gpu.conv(conv, Maps::Floats(from), (n, size.0, size.1), (to, conv.outputs), NULL)?;
                    from = to;
                }
                for conv in &branch.ends {
                    after = gpu.conv(conv, Maps::Floats(from), (n, size.0, size.1), (at, joined), NULL)?;
                    at += (conv.outputs * size_of::<f32>()) as DevicePointer;
                }
            }
            (maps, next, channels, size) = (next, maps, joined, after);
        }

        let int = |v: usize| i32::try_from(v).map_err(backend);
        let means = buffer(&mut buffers.means, channels)?;
        let (n_, positions, c) = (int(n)?, int(size.0 * size.1)?, int(channels)?);
        let mut launch = stream.launch_builder(&gpu.kernels.mean_positions);
        launch.arg(&maps).arg(&means).arg(&n_).arg(&positions).arg(&c);
        // SAFETY: the arguments match `mean_positions`'s parameters; `maps` holds `n` maps of
        // `positions x c` and `means` `n x c` values.
        unsafe { launch.launch(Gpu::config((Gpu::blocks(n * channels), 1, 1))?) }.map_err(backend)?;
        let logits = buffer(&mut buffers.logits, CLASSES)?;
        gpu.dense(means, channels, &self.classes, (logits, CLASSES), n, Activation::None)?;
        gpu.softmax(logits, probabilities, n, CLASSES, (CLASSES, 0))
    }
}

impl Gpu {
    /// Makes the rows of the maps `after` that are not an empty image's, at `out`, from the maps
    /// `before` at `input`: a layer of the stem, a convolution or else a max pool.
    fn stem_layer(
        &self,
        layer: Option<&DeviceConv>,
        input: Maps,
        before: Shape,
        after: Shape,
        out: DevicePointer,
    ) -> Result<(), Error> {
        let Shape { images, height, width, channels, .. } = before;
        let out = (out, after.channels);
        match (layer, input) {
            (Some(conv), _) => self.conv_rows(conv, input, (images, height, width), after.drawn, out, NULL)?,
            (None, Maps::Floats(input)) => {
                self.pool(Pooling::Largest, input, (images, height, width, channels), after.drawn, out)?
            }
            (None, Maps::Images { .. }) => return Err(backend("images go through a convolution first")),
        };
        Ok(())
    }

    /// Puts the next `below` rows of an `empty` image's map under the drawn ones of each of the maps
    /// of `shape` at `maps`, if they have as many.
    fn fill_rows(&self, empty: DevicePointer, maps: DevicePointer, shape: Shape, below: usize) -> Result<(), Error> {
        let Shape { images, height, width, channels, drawn } = shape;
        let (row, to) = (width * channels, (drawn + below).min(height));
        let values = images * (to - drawn) * row;
        if values == 0 {
            return Ok(());
        }
        let int = |v: usize| i32::try_from(v).map_err(backend);
        int(values)?;
        let (images, height, row, from, to) = (int(images)?, int(height)?, int(row)?, int(drawn)?, int(to)?);
        let mut launch = self.stream.launch_builder(&self.kernels.fill_rows);
        launch.arg(&empty).arg(&maps).arg(&images).arg(&height).arg(&row).arg(&from).arg(&to);
        // SAFETY: the arguments match `fill_rows`'s parameters; `empty` holds a map of `height`
        // rows of `row` values and `maps` `images` of them, and `to` is at most `height`.
        unsafe { launch.launch(Self::config((Self::blocks(values), 1, 1))?) }.map(|_| ()).map_err(backend)
    }

    /// A 3x3 pool of `images` maps of `height x width x channels` at `input` into `out`, whose rows
    /// are `ldc` apart; only the first `rows` rows of each output map are written. Returns the
    /// output size.
    fn pool(
        &self,
        pooling: Pooling,
        input: DevicePointer,
        (images, height, width, channels): (usize, usize, usize, usize),
        rows: usize,
        (out, ldc): (DevicePointer, usize),
    ) -> Result<(usize, usize), Error> {
        let largest = pooling == Pooling::Largest;
        let (oh, ow) = if largest { ((height - 1) / 2, (width - 1) / 2) } else { (height, width) };
        let values = images * rows * ow * channels;
        let int = |v: usize| i32::try_from(v).map_err(backend);
        int(values)?;
        let (n, h, w, c, ldc) = (int(images)?, int(height)?, int(width)?, int(channels)?, int(ldc)?);
        let (largest, rows) = (i32::from(largest), int(rows)?);
        let mut launch = self.stream.launch_builder(&self.kernels.pool_3x3);
        launch.arg(&input).arg(&out).arg(&n).arg(&h).arg(&w).arg(&c).arg(&ldc).arg(&largest).arg(&rows);
        // SAFETY: the arguments match `pool_3x3`'s parameters; `input` holds `images` maps of
        // `height x width x channels` and `out` their pools, rows `ldc` apart.
        unsafe { launch.launch(Self::config((Self::blocks(values), 1, 1))?) }.map_err(backend)?;
        Ok((oh, ow))
    }
}
