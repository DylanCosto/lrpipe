//! DeepVariant's main network on the GPU.

use std::collections::VecDeque;
use std::path::Path;
use std::sync::Arc;

use cudarc::driver::{CudaEvent, CudaStream, PushKernelArg};

use super::{
    Activation, Buffer, DeviceConv, DeviceDense, DevicePointer, Direction, Gpu, Maps, NULL, Rounding, Staging, backend,
};
use crate::Error;
use crate::inception::{CLASSES, IMAGE_LEN, IMAGE_SHAPE, Layer, Network, Pooling};

/// The main network of DeepVariant's PacBio model, in Rust kernels on a CUDA GPU. Convolutions
/// round their operands to TF32, as TensorFlow lets cuDNN do.
#[derive(Debug)]
pub struct GpuImageModel {
    gpu: Gpu,
    /// Copies images to the device while the network runs on the others.
    copies: Arc<CudaStream>,
    network: Network<DeviceConv>,
    classes: DeviceDense,
    buffers: Buffers,
    /// Batches that have not been asked about, in the order they were begun.
    begun: VecDeque<Batch>,
    /// The memory of batches that are finished.
    spare: Vec<Ends>,
}

/// Images that were given to the GPU.
#[derive(Debug)]
struct Batch {
    count: usize,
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

/// Memory that every batch goes through, one after another.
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

/// Images that go through the network together at most: 2 GB of maps. More would not be faster, and
/// a grid of the first convolution's blocks has room for little more.
const BATCH: usize = 1024;

/// Batches that are under way at once in [`GpuImageModel::predict`]: one that the network runs on,
/// and one that is copied to the device.
const UNDER_WAY: usize = 2;

impl GpuImageModel {
    /// Loads the network from its SavedModel, the directory `path`, onto CUDA device `device`.
    ///
    /// # Errors
    ///
    /// As [`CpuImageModel::load`](crate::CpuImageModel::load), and if the CUDA driver or NVRTC is
    /// missing, the device does not exist, or the kernels cannot be compiled or the weights copied.
    pub fn load(path: &Path, device: usize) -> Result<Self, Error> {
        Self::on(Network::load(path)?, Gpu::new(device)?)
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
            gpu,
            network,
            buffers: Buffers::default(),
            begun: VecDeque::new(),
            spare: Vec::new(),
        })
    }

    /// The probabilities of the reference, one alternate allele and two for each of `images`,
    /// [`IMAGE_LEN`] bytes each (`[row][column][channel]`).
    ///
    /// # Errors
    ///
    /// [`Error::InputLength`] if `images` is not a whole number of images, and [`Error::Backend`]
    /// if the GPU fails.
    pub fn predict(&mut self, images: &[u8]) -> Result<Vec<[f32; CLASSES]>, Error> {
        let mut probabilities = Vec::with_capacity(images.len() / IMAGE_LEN);
        for images in images.chunks(BATCH * IMAGE_LEN) {
            if self.begun.len() == UNDER_WAY {
                probabilities.extend(self.finish()?);
            }
            self.begin(&[images])?;
        }
        while !self.begun.is_empty() {
            probabilities.extend(self.finish()?);
        }
        Ok(probabilities)
    }

    /// Begins to look at a batch of images, the parts of `images` one after another, and returns
    /// before the GPU is done. [`finish`](Self::finish) has the answers.
    ///
    /// The images are on their way to the GPU while it looks at the batch before, so that it need
    /// not wait for them if there are always two batches under way. All of a batch should be no
    /// more than 1,024 images.
    ///
    /// # Errors
    ///
    /// As [`predict`](Self::predict).
    pub fn begin(&mut self, images: &[&[u8]]) -> Result<(), Error> {
        let len = images.iter().map(|part| part.len()).sum();
        if images.iter().any(|part| !part.len().is_multiple_of(IMAGE_LEN)) {
            return Err(Error::InputLength { len, tensor_len: IMAGE_LEN });
        }
        let mut ends = self.spare.pop().unwrap_or_else(|| Ends {
            upload: Staging::new(Direction::ToDevice),
            images: Buffer::default(),
            download: Staging::new(Direction::ToHost),
        });
        let count = len / IMAGE_LEN;
        let on_device = ends.images.ptr(&self.copies, len)?;
        ends.upload.upload_parts(&self.copies, images, on_device)?;
        self.gpu.stream.join(&self.copies).map_err(backend)?;
        let found = self.forward(on_device, count)?;
        ends.download.queue(&self.gpu.stream, found, count * CLASSES)?;
        let done = self.gpu.stream.record_event(None).map_err(backend)?;
        self.begun.push_back(Batch { count, ends, done });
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
        let Some(Batch { count, mut ends, done }) = self.begun.pop_front() else { return Ok(Vec::new()) };
        done.synchronize().map_err(backend)?;
        let probabilities = ends.download.read(count * CLASSES)?.as_chunks().0.to_vec();
        self.spare.push(ends);
        Ok(probabilities)
    }

    /// Queues the network's kernels for the `n` images at `images`; the result is where their
    /// probabilities will be.
    fn forward(&mut self, images: DevicePointer, n: usize) -> Result<DevicePointer, Error> {
        let (gpu, buffers) = (&self.gpu, &mut self.buffers);
        let stream = &gpu.stream;
        let buffer = |buffer: &mut Buffer<f32>, values: usize| buffer.ptr(stream, n * values);
        let [a, b] = &mut buffers.maps;
        let [mut maps, mut next] = [buffer(a, STEM_VALUES)?, buffer(b, STEM_VALUES)?];
        let pooled = buffer(&mut buffers.pooled, BLOCK_VALUES)?;
        let [a, b] = &mut buffers.chain;
        let chain = [buffer(a, BRANCH_VALUES)?, buffer(b, BRANCH_VALUES)?];

        let [height, width, mut channels] = IMAGE_SHAPE;
        let mut size = (height, width);
        let mut input = Maps::Images(images);
        for half in &self.network.stem {
            for conv in half {
                size = gpu.conv(conv, input, (n, size.0, size.1), (next, conv.outputs), NULL)?;
                (maps, next, channels) = (next, maps, conv.outputs);
                input = Maps::Floats(maps);
            }
            size = gpu.pool(Pooling::Largest, maps, (n, size.0, size.1), channels, (next, channels))?;
            (maps, next) = (next, maps);
            input = Maps::Floats(maps);
        }
        for block in &self.network.blocks {
            let joined: usize = block.iter().map(|branch| branch.outputs(channels)).sum();
            // Where the next output's channels start, and the size of the block's maps.
            let (mut at, mut after) = (next, size);
            for branch in block {
                let (mut from, mut size) = (maps, size);
                match branch.pooling {
                    Pooling::None => {}
                    Pooling::Average => {
                        gpu.pool(Pooling::Average, maps, (n, size.0, size.1), channels, (pooled, channels))?;
                        from = pooled;
                    }
                    Pooling::Largest => {
                        after = gpu.pool(Pooling::Largest, maps, (n, size.0, size.1), channels, (at, joined))?;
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
        let probabilities = buffer(&mut buffers.probabilities, CLASSES)?;
        gpu.softmax(logits, probabilities, n, CLASSES, (CLASSES, 0))?;
        Ok(probabilities)
    }
}

impl Gpu {
    /// A 3x3 pool of `images` maps of `height x width x channels` at `input` into `out`, whose rows
    /// are `ldc` apart. Returns the output size.
    fn pool(
        &self,
        pooling: Pooling,
        input: DevicePointer,
        (images, height, width): (usize, usize, usize),
        channels: usize,
        (out, ldc): (DevicePointer, usize),
    ) -> Result<(usize, usize), Error> {
        let largest = pooling == Pooling::Largest;
        let (oh, ow) = if largest { ((height - 1) / 2, (width - 1) / 2) } else { (height, width) };
        let int = |v: usize| i32::try_from(v).map_err(backend);
        let (n, h, w, c, ldc, largest) =
            (int(images)?, int(height)?, int(width)?, int(channels)?, int(ldc)?, i32::from(largest));
        let mut launch = self.stream.launch_builder(&self.kernels.pool_3x3);
        launch.arg(&input).arg(&out).arg(&n).arg(&h).arg(&w).arg(&c).arg(&ldc).arg(&largest);
        let config = Self::config((Self::blocks(images * oh * ow * channels), 1, 1))?;
        // SAFETY: the arguments match `pool_3x3`'s parameters; `input` holds `images` maps of
        // `height x width x channels` and `out` their pools, rows `ldc` apart.
        unsafe { launch.launch(config) }.map_err(backend)?;
        Ok((oh, ow))
    }
}
