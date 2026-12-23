//! Scores raw pileup images with DeepVariant's main network and writes the probabilities as
//! little-endian `float32`, to compare them with DeepVariant's own.
//!
//! usage: images MODEL_DIR IMAGES OUTPUT cpu|cuda:N [THREADS or BATCH]

use std::path::Path;
use std::time::Instant;

use snv_infer::{CpuImageModel, IMAGE_LEN, InferenceDevice};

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
    let probabilities = match device.parse()? {
        #[cfg(feature = "gpu")]
        InferenceDevice::Cuda(device) => {
            let batch = number.unwrap_or(1024) * IMAGE_LEN;
            let mut model = snv_infer::GpuImageModel::load(model, device)?;
            // The kernels' first batch is slower.
            model.predict(&images[..batch.min(images.len())])?;
            loaded = Instant::now();
            images.chunks(batch).map(|images| model.predict(images)).collect::<Result<Vec<_>, _>>()?
        }
        InferenceDevice::Cpu => {
            let model = &CpuImageModel::load(model)?;
            loaded = Instant::now();
            let share = count.div_ceil(number.unwrap_or(1)) * IMAGE_LEN;
            std::thread::scope(|scope| {
                let start = |images| scope.spawn(move || model.predict(images));
                let workers: Vec<_> = images.chunks(share).map(start).collect();
                workers.into_iter().map(|worker| worker.join().expect("no panic")).collect::<Result<Vec<_>, _>>()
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
