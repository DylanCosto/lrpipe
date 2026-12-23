//! Scores raw pileup images with DeepVariant's main network and writes the probabilities as
//! little-endian `float32`, to compare them with DeepVariant's own.
//!
//! usage: images MODEL_DIR IMAGES OUTPUT [THREADS]

use std::path::Path;
use std::time::Instant;

use snv_infer::{CpuImageModel, IMAGE_LEN};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [model, images, output, rest @ ..] = &args[..] else {
        return Err("usage: images MODEL_DIR IMAGES OUTPUT [THREADS]".into());
    };
    let threads: usize = rest.first().map_or(Ok(1), |threads| threads.parse())?;
    let start = Instant::now();
    let model = CpuImageModel::load(Path::new(model))?;
    eprintln!("loaded in {:.3} s", start.elapsed().as_secs_f64());
    let images = std::fs::read(images)?;
    let count = images.len() / IMAGE_LEN;
    let start = Instant::now();
    let share = count.div_ceil(threads) * IMAGE_LEN;
    let probabilities = std::thread::scope(|scope| {
        let model = &model;
        let workers: Vec<_> = images.chunks(share).map(|images| scope.spawn(move || model.predict(images))).collect();
        workers.into_iter().map(|worker| worker.join().expect("no panic")).collect::<Result<Vec<_>, _>>()
    })?;
    let seconds = start.elapsed().as_secs_f64();
    eprintln!("{count} images in {seconds:.2} s on {threads} threads: {:.0} us each", seconds / count as f64 * 1e6);
    let bytes: Vec<u8> = probabilities.concat().as_flattened().iter().flat_map(|p| p.to_le_bytes()).collect();
    std::fs::write(output, bytes)?;
    Ok(())
}
