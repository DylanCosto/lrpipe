//! Scores raw pileup images with DeepVariant's main network and writes the probabilities as
//! little-endian `float32`, to compare them with DeepVariant's own.
//!
//! usage: images MODEL_DIR IMAGES OUTPUT cpu|cuda:N [THREADS or BATCH]

use std::path::Path;
use std::time::Instant;

use snv_infer::{CpuImageModel, IMAGE_LEN, IMAGE_SHAPE, ImageBatch, InferenceDevice};

/// Bytes of one row of an image.
const ROW_LEN: usize = IMAGE_LEN / IMAGE_SHAPE[0];

/// Images without the empty rows at their bottom.
#[derive(Default)]
struct Rows {
    count: Vec<u8>,
    bytes: Vec<u8>,
}

impl Rows {
    /// Those of whole `images`.
    fn of(images: &[u8]) -> Self {
        let mut rows = Self::default();
        for image in images.as_chunks::<IMAGE_LEN>().0 {
            let lines = image.as_chunks::<ROW_LEN>().0;
            let height = lines.iter().rposition(|line| line.iter().any(|&byte| byte != 0)).map_or(0, |last| last + 1);
            rows.count.push(height as u8);
            rows.bytes.extend_from_slice(lines[..height].as_flattened());
        }
        rows
    }

    fn batch(&self) -> Result<ImageBatch<'_>, snv_infer::Error> {
        ImageBatch::new(&self.count, &self.bytes)
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [model, images, output, device, rest @ ..] = &args[..] else {
        return Err("usage: images MODEL_DIR IMAGES OUTPUT cpu|cuda:N [THREADS or BATCH]".into());
    };
    let number = rest.first().map(|number| number.parse()).transpose()?;
    let (model, images) = (Path::new(model), std::fs::read(images)?);
    let count = images.len() / IMAGE_LEN;
    let start = Instant::now();
    let loaded;
    let probabilities: Vec<Vec<[f32; 3]>> = match device.parse()? {
        #[cfg(feature = "gpu")]
        InferenceDevice::Cuda(device) => {
            let batches: Vec<Rows> = images.chunks(number.unwrap_or(1024) * IMAGE_LEN).map(Rows::of).collect();
            let mut model = snv_infer::GpuImageModel::load(model, device)?;
            // The kernels' first batch is slower.
            batches.first().map(|batch| model.predict(batch.batch()?)).transpose()?;
            loaded = Instant::now();
            batches.iter().map(|batch| model.predict(batch.batch()?)).collect::<Result<Vec<_>, _>>()?
        }
        InferenceDevice::Cpu => {
            let model = &CpuImageModel::load(model)?;
            let share = count.div_ceil(number.unwrap_or(1)) * IMAGE_LEN;
            let shares: Vec<Rows> = images.chunks(share).map(Rows::of).collect();
            loaded = Instant::now();
            std::thread::scope(|scope| {
                let workers = shares.iter().map(|share| {
                    let images = share.batch()?;
                    Ok(scope.spawn(move || model.predict(images)))
                });
                let workers = workers.collect::<Result<Vec<_>, snv_infer::Error>>()?;
                Ok::<_, snv_infer::Error>(workers.into_iter().map(|worker| worker.join().expect("no panic")).collect())
            })?
        }
        device => return Err(format!("{device:?} cannot run this network").into()),
    };
    let seconds = loaded.elapsed().as_secs_f64();
    let load = (loaded - start).as_secs_f64();
    eprintln!("loaded in {load:.2} s; {count} images in {seconds:.2} s: {:.1} us each", seconds / count as f64 * 1e6);
    let bytes: Vec<u8> = probabilities.concat().as_flattened().iter().flat_map(|p| p.to_le_bytes()).collect();
    std::fs::write(output, bytes)?;
    Ok(())
}
