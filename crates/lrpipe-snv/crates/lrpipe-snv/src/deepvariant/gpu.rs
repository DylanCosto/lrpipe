//! DeepVariant's main network on a GPU: one thread has it look at the images that the others draw.

use std::collections::VecDeque;
use std::sync::mpsc::{self, Receiver, SyncSender};

use anyhow::Result;
use snv_deepvariant::pileup::Drawn;
use snv_infer::{GpuImageModel, ImageBatch};

use super::calling::{Spare, Step, Stopped, Summary};

/// Requests that wait for the GPU.
const WAITING: usize = 32;

/// The images the GPU looks at together, or a few more.
const BATCH: usize = 512;

/// Images for the GPU, and where its answers go.
pub(super) struct Request {
    images: Drawn,
    answers: SyncSender<Vec<[f32; 3]>>,
}

/// A request without its images, of which there were so many.
struct Awaiting(usize, SyncSender<Vec<[f32; 3]>>);

/// Where the others leave their images.
pub(super) struct Queue(SyncSender<Request>);

impl Queue {
    /// A queue, and the end of it that [`score`] takes the images from.
    pub(super) fn new() -> (Self, Receiver<Request>) {
        let (sender, receiver) = mpsc::sync_channel(WAITING);
        (Self(sender), receiver)
    }

    /// Asks about `images`, and returns where the answers will come.
    pub(super) fn ask(&self, images: Drawn) -> Result<Receiver<Vec<[f32; 3]>>, Stopped> {
        let (answers, receiver) = mpsc::sync_channel(1);
        self.0.send(Request { images, answers }).map_err(|_| Stopped)?;
        Ok(receiver)
    }
}

/// Has the GPU look at the images of `queue`, as many together as have come, until there are no
/// more. Their buffers are `spare` then.
pub(super) fn score(
    model: &mut GpuImageModel,
    queue: &Receiver<Request>,
    spare: &Spare<Drawn>,
    summary: &Summary,
) -> Result<()> {
    // What waits to be begun, and who waits for the answers to what is under way.
    let (mut requests, mut images): (Vec<Request>, usize) = (Vec::new(), 0);
    let mut waiting: VecDeque<Vec<Awaiting>> = VecDeque::new();
    let mut clock = summary.clock();
    loop {
        while images < BATCH {
            let idle = requests.is_empty() && waiting.is_empty();
            let next = if idle { queue.recv().ok() } else { queue.try_recv().ok() };
            if idle {
                clock = summary.clock();
            }
            let Some(next) = next else { break };
            images += next.images.rows.len();
            requests.push(next);
        }
        // A second batch is begun early only if it is full: more may come while the first runs.
        if !requests.is_empty() && (waiting.is_empty() || images >= BATCH && waiting.len() < 2) {
            let batches = requests.iter().map(|request| ImageBatch::new(&request.images.rows, &request.images.pixels));
            model.begin(&batches.collect::<Result<Vec<_>, _>>()?)?;
            let without_images = |Request { images, answers }| {
                let count = images.rows.len();
                spare.give(images);
                Awaiting(count, answers)
            };
            waiting.push_back(requests.drain(..).map(without_images).collect());
            images = 0;
        } else if let Some(first) = waiting.pop_front() {
            let mut answers = model.finish()?.into_iter();
            for Awaiting(count, to) in first {
                // Nobody waits for them if another thread failed.
                let _ = to.send(answers.by_ref().take(count).collect());
            }
        } else {
            return Ok(());
        }
        clock.lap(Step::MainModel);
    }
}
