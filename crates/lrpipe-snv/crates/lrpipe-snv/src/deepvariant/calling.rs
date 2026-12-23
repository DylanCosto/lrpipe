//! Calls a genome a chunk at a time on many threads, and writes the files in order as it goes.
//!
//! A thread reads a chunk's reads once and calls its partitions. Some of these are hundreds of
//! times the work of others, so a thread with nothing to do takes partitions, or some of a
//! partition's images, off one that has them. With a GPU, the images go to the thread that has it.
//! The chunks go to the thread that writes, which puts them back in order, waits for the GPU's
//! answers, phases the partitions together and merges the calls with the reference blocks.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::sync::mpsc::{self, Receiver, Sender};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, Weak};
use std::time::{Duration, Instant};

use anyhow::{Context, Result, anyhow, ensure};
use lrpipe_reads::{IndexedReads, Reference};
use rayon::prelude::*;
use snv_deepvariant::alleles::{AlleleCounts, AlleleSet, Candidate};
use snv_deepvariant::assemble::{Assembler, Partition};
use snv_deepvariant::calls::{Answer, Call, Model};
use snv_deepvariant::gvcf::{self, Block};
use snv_deepvariant::phase_sets::ReadPhases;
use snv_deepvariant::phasing::{self, AllelePhases};
use snv_deepvariant::pileup::{Drawn, Images};
use snv_deepvariant::reads::{PartitionReads, Reads};
use snv_deepvariant::regions::{CalledContig, Interval};
use snv_deepvariant::small_model::{Encoder, is_sure};
use snv_deepvariant::vcf::Contig;
#[cfg(feature = "gpu")]
use snv_infer::GpuImageModel;
use snv_infer::{CpuImageModel, ImageBatch, InferenceDevice, SmallModel};

use super::files::Files;
#[cfg(feature = "gpu")]
use super::gpu;

/// The bases a chunk spans at most. A read across the border of two is read twice.
const CHUNK_BASES: u32 = 500_000;

/// The gap between two partitions that ends a chunk: the reads in between would be read for nothing.
const MAX_GAP: u32 = 20_000;

/// How many chunks a worker the workers may be ahead of the files: what is called waits in memory
/// until everything before it is written, about two megabytes a chunk. Where a genome's repeats are
/// aligned to one place, a chunk can take as long as hundreds of others.
const AHEAD: usize = 32;

/// The images that are drawn as one piece of work, or a few more.
const PIECE: usize = 64;

/// The images of a piece where each could show any of very many reads.
const SMALL_PIECE: usize = 8;

/// The reads a partition usually has at most.
const USUAL_READS: usize = 200;

/// The stack of a thread: one that waits for others to finish its work takes up theirs meanwhile.
const STACK: usize = 16 << 20;

/// How long a thread that is too far ahead waits before it looks again for others' work.
const LOOK_AGAIN: Duration = Duration::from_millis(1);

/// Is told how much of the calling is done, and what goes on.
pub(super) type Report<'a> = dyn Fn(f64, &str) + Sync + 'a;

/// DeepVariant's main network, where it runs.
pub(super) enum MainModel {
    /// On the threads that draw.
    Cpu(CpuImageModel),
    /// On a GPU, for all of them.
    #[cfg(feature = "gpu")]
    Cuda(Box<GpuImageModel>),
}

impl MainModel {
    /// Loads the network in the directory `path` onto `device`.
    pub(super) fn load(path: &Path, device: InferenceDevice) -> Result<Self> {
        match device {
            InferenceDevice::Cpu => Ok(Self::Cpu(CpuImageModel::load(path)?)),
            #[cfg(feature = "gpu")]
            InferenceDevice::Cuda(i) => Ok(Self::Cuda(Box::new(GpuImageModel::load(path, i)?))),
            device => Err(anyhow!("DeepVariant's main network does not run on {device:?}")),
        }
    }
}

/// What is called, and of what.
#[derive(Debug)]
pub(super) struct Genome<'a> {
    /// The BAM or CRAM.
    pub(super) reads: &'a Path,
    /// The reference it was aligned to.
    pub(super) reference: &'a Reference,
    /// The contigs to call.
    pub(super) contigs: &'a [CalledContig],
    /// Their numbers in the files' headers.
    pub(super) ids: Vec<i32>,
}

/// Neighbouring partitions of a contig, whose reads are read together.
#[derive(Debug)]
struct Chunk {
    contig: usize,
    partitions: Vec<Interval>,
}

/// The chunks of `contigs`, in order.
fn chunks(contigs: &[CalledContig]) -> Vec<Chunk> {
    let mut chunks: Vec<Chunk> = Vec::new();
    for (contig, called) in contigs.iter().enumerate() {
        let mut begin = None;
        let mut end = 0;
        for partition in called.partitions() {
            match (begin, chunks.last_mut()) {
                (Some(begin), Some(chunk))
                    if partition.end - begin <= CHUNK_BASES && partition.start - end <= MAX_GAP =>
                {
                    chunk.partitions.push(partition);
                }
                _ => {
                    begin = Some(partition.start);
                    chunks.push(Chunk { contig, partitions: vec![partition] });
                }
            }
            end = partition.end;
        }
    }
    chunks
}

/// The bases of the contigs that are being called, in upper case.
#[derive(Debug)]
struct Bases<'a> {
    genome: &'a Genome<'a>,
    loaded: Mutex<HashMap<usize, Weak<Vec<u8>>>>,
}

impl Bases<'_> {
    /// Those of `contig`, which stay in memory as long as someone holds them.
    fn of(&self, contig: usize) -> Result<Arc<Vec<u8>>> {
        // Whoever needs a contig that is being read waits for it here.
        let mut loaded = self.loaded.lock().expect("lock poisoned");
        if let Some(bases) = loaded.get(&contig).and_then(Weak::upgrade) {
            return Ok(bases);
        }
        let name = &self.genome.contigs[contig].name;
        let sequence = self.genome.reference.sequence(name)?.with_context(|| format!("the reference has no {name}"))?;
        let bases = Arc::new(sequence.as_ref().as_ref().to_ascii_uppercase());
        // The reference would keep every contig. A CRAM's reader has it read the one it needs again.
        self.genome.reference.clear();
        loaded.insert(contig, Arc::downgrade(&bases));
        Ok(bases)
    }
}

/// Whose turn it is: hands out the chunks in order, but not too far ahead of the files.
#[derive(Debug)]
struct Turns {
    state: Mutex<State>,
    changed: Condvar,
    chunks: usize,
    ahead: usize,
}

#[derive(Debug, Default)]
struct State {
    taken: usize,
    written: usize,
    stopped: bool,
}

impl Turns {
    fn new(chunks: usize, ahead: usize) -> Self {
        Self { state: Mutex::default(), changed: Condvar::new(), chunks, ahead }
    }

    fn state(&self) -> MutexGuard<'_, State> {
        self.state.lock().expect("lock poisoned")
    }

    /// The next chunk, or `None` if there are no more or a thread failed. A thread that is too far
    /// ahead helps the others until it is not.
    fn take(&self) -> Option<usize> {
        let is_ahead = |state: &mut State| {
            !state.stopped && state.taken < self.chunks && state.taken >= state.written + self.ahead
        };
        loop {
            let mut state = self.state();
            if !is_ahead(&mut state) {
                if state.stopped || state.taken == self.chunks {
                    return None;
                }
                state.taken += 1;
                return Some(state.taken - 1);
            }
            drop(state);
            if rayon::yield_now() != Some(rayon::Yield::Executed) {
                let waited = self.changed.wait_timeout_while(self.state(), LOOK_AGAIN, is_ahead);
                drop(waited.expect("lock poisoned"));
            }
        }
    }

    /// One more chunk is written.
    fn wrote_one(&self) {
        self.state().written += 1;
        self.changed.notify_all();
    }

    /// Runs one thread's `work`; if it fails, the others stop too.
    fn work<T>(&self, work: impl FnOnce() -> Result<T>) -> Result<T> {
        /// Stops the others when a thread ends early, by a panic too.
        struct Stop<'a>(&'a Turns);
        impl Drop for Stop<'_> {
            fn drop(&mut self) {
                if let Ok(mut state) = self.0.state.lock() {
                    state.stopped = true;
                }
                self.0.changed.notify_all();
            }
        }
        let stop = Stop(self);
        let done = work()?;
        std::mem::forget(stop);
        Ok(done)
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Step {
    Reading,
    Counting,
    Phasing,
    SmallModel,
    Drawing,
    MainModel,
    Writing,
}

impl Step {
    const COUNT: usize = 7;
    const ALL: [(Self, &str); Self::COUNT] = [
        (Self::Reading, "reading"),
        (Self::Counting, "finding candidates"),
        (Self::Phasing, "phasing"),
        (Self::SmallModel, "small model"),
        (Self::Drawing, "drawing"),
        (Self::MainModel, "main network"),
        (Self::Writing, "writing"),
    ];
}

/// What a run found, and the time its steps took, added up over the threads.
#[derive(Debug, Default)]
pub(super) struct Summary {
    /// Calls with a variant.
    variants: AtomicU64,
    candidates: AtomicU64,
    images: AtomicU64,
    nanoseconds: [AtomicU64; Step::COUNT],
}

impl Summary {
    /// The calls with a variant.
    pub(super) fn variants(&self) -> u64 {
        self.variants.load(Relaxed)
    }

    /// Starts to time a thread's steps.
    pub(super) fn clock(&self) -> Clock<'_> {
        Clock { summary: self, last: Instant::now() }
    }
}

impl fmt::Display for Summary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let [candidates, images] = [&self.candidates, &self.images].map(|count| count.load(Relaxed));
        write!(f, "{candidates} candidates, {images} images; thread-seconds:")?;
        for (i, (step, name)) in Step::ALL.into_iter().enumerate() {
            let separator = if i == 0 { "" } else { "," };
            let time = Duration::from_nanos(self.nanoseconds[step as usize].load(Relaxed));
            write!(f, "{separator} {name} {:.1}", time.as_secs_f64())?;
        }
        Ok(())
    }
}

/// Times a thread's steps, one after another.
pub(super) struct Clock<'a> {
    summary: &'a Summary,
    last: Instant,
}

impl Clock<'_> {
    /// Adds the time since the last step to `step`.
    pub(super) fn lap(&mut self, step: Step) {
        let now = Instant::now();
        let time = u64::try_from((now - self.last).as_nanos()).unwrap_or(u64::MAX);
        self.summary.nanoseconds[step as usize].fetch_add(time, Relaxed);
        self.last = now;
    }
}

/// Buffers that no thread is using, kept so that the next to need one has it at hand.
#[derive(Debug, Default)]
pub(super) struct Spare<T>(Mutex<Vec<T>>);

impl<T: Default> Spare<T> {
    /// One of them, as it was left, or a new one.
    fn take(&self) -> T {
        self.0.lock().expect("lock poisoned").pop().unwrap_or_default()
    }

    /// Leaves `buffer` for the next to need one.
    pub(super) fn give(&self, buffer: T) {
        self.0.lock().expect("lock poisoned").push(buffer);
    }
}

/// Why a thread ends early when another failed. That one says what happened.
#[derive(Clone, Copy, Debug)]
pub(super) struct Stopped;

impl fmt::Display for Stopped {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("another thread stopped")
    }
}

impl std::error::Error for Stopped {}

/// A candidate, how its alleles are phased, and what the networks have said about it so far.
#[derive(Debug)]
struct Site {
    candidate: Candidate,
    phases: Option<AllelePhases>,
    answers: Vec<Answer>,
}

/// The alleles of a site the small model was not sure about.
#[derive(Debug)]
struct Unsure {
    site: usize,
    sets: Vec<AlleleSet>,
}

/// Splits `unsure`, the sites of a partition with so many `reads`, into pieces of [`PIECE`] images
/// or a few more, or of fewer where an image is more work.
fn pieces(unsure: &[Unsure], reads: usize) -> Vec<&[Unsure]> {
    let enough = (PIECE * USUAL_READS / reads.max(1)).clamp(SMALL_PIECE, PIECE);
    let mut images = 0;
    let is_together = |one: &Unsure, _: &Unsure| {
        images += one.sets.len();
        let is_enough = images >= enough;
        if is_enough {
            images = 0;
        }
        !is_enough
    };
    unsure.chunk_by(is_together).collect()
}

/// Images that were drawn together.
#[derive(Debug)]
struct Piece {
    /// The site and the alleles each is of.
    drawn: Vec<(usize, AlleleSet)>,
    answers: Answers,
}

/// What the main network says about a piece's images, in their order.
#[derive(Debug)]
enum Answers {
    Known(Vec<[f32; 3]>),
    /// The GPU's, once it has them.
    #[cfg(feature = "gpu")]
    Awaited(Receiver<Vec<[f32; 3]>>),
}

impl Answers {
    /// Waits for them.
    fn get(self) -> Result<Vec<[f32; 3]>> {
        match self {
            Self::Known(answers) => Ok(answers),
            #[cfg(feature = "gpu")]
            Self::Awaited(answers) => Ok(answers.recv().map_err(|_| Stopped)?),
        }
    }
}

/// A partition that is called but for what the main network says.
#[derive(Debug)]
struct Draft {
    contig: usize,
    end: u32,
    sites: Vec<Site>,
    pieces: Vec<Piece>,
    blocks: Vec<Block>,
    reads: Option<ReadPhases>,
}

impl Draft {
    /// The partition, with what the main network said about its images.
    fn finish(self, contig: &CalledContig) -> Result<Partition> {
        let Self { end, mut sites, pieces, blocks, reads, .. } = self;
        for Piece { drawn, answers } in pieces {
            let answers = answers.get()?;
            ensure!(answers.len() == drawn.len(), "{} answers about {} images", answers.len(), drawn.len());
            for ((site, set), answer) in drawn.into_iter().zip(answers) {
                sites[site].answers.push(Answer::new(set, Model::Main, answer));
            }
        }
        let call = |site: &mut Site| {
            let ploidy = contig.ploidy(site.candidate.start);
            Call::new(&site.candidate, ploidy, site.phases.as_ref(), &mut site.answers)
        };
        Ok(Partition { contig: self.contig, end, calls: sites.iter_mut().map(call).collect(), blocks, reads })
    }
}

/// A chunk's partitions.
struct Called {
    chunk: usize,
    drafts: Vec<Draft>,
}

/// Where images are looked at.
enum Scorer<'a> {
    /// On the thread that drew them.
    Here(&'a CpuImageModel),
    /// On a GPU.
    #[cfg(feature = "gpu")]
    Gpu(gpu::Queue),
}

/// What the threads that call share.
struct Caller<'a> {
    genome: &'a Genome<'a>,
    chunks: &'a [Chunk],
    bases: &'a Bases<'a>,
    small: &'a SmallModel,
    scorer: Scorer<'a>,
    called: Sender<Called>,
    /// Whether reference blocks are wanted.
    blocks: bool,
    counts: Spare<AlleleCounts>,
    images: &'a Spare<Drawn>,
    summary: &'a Summary,
}

impl Caller<'_> {
    /// Calls chunks, as one of the pool's threads, until there are no more.
    fn run(&self, turns: &Turns) -> Result<()> {
        let mut source = IndexedReads::open(self.genome.reads, Some(self.genome.reference))?;
        Reads::prepare(&mut source);
        let mut reads = Reads::default();
        while let Some(number) = turns.take() {
            let chunk = &self.chunks[number];
            let contig = &self.genome.contigs[chunk.contig];
            let bases = self.bases.of(chunk.contig)?;
            let mut clock = self.summary.clock();
            reads.load(&mut source, &contig.name, &chunk.partitions).with_context(|| {
                let [first, last] = [chunk.partitions.first(), chunk.partitions.last()].map(|p| p.expect("not empty"));
                format!("reading {}:{}-{}", contig.name, first.start + 1, last.end)
            })?;
            clock.lap(Step::Reading);
            let draft = |(i, &partition): (usize, &Interval)| {
                self.draft(chunk.contig, partition, &reads.of_partition(i), &bases)
            };
            let drafts = chunk.partitions.par_iter().enumerate().map(draft).collect::<Result<_>>()?;
            self.called.send(Called { chunk: number, drafts }).map_err(|_| Stopped)?;
        }
        Ok(())
    }

    /// Calls `partition` of a contig, from its `reads`, but for what the main network says.
    fn draft(&self, number: usize, partition: Interval, reads: &PartitionReads<'_>, bases: &[u8]) -> Result<Draft> {
        let contig = &self.genome.contigs[number];
        let mut clock = self.summary.clock();
        let padded = partition.padded(contig.len);
        let mut counts = self.counts.take();
        counts.count(padded, reads, bases);
        let candidates = counts.candidates(reads, bases);
        let mut blocks = Vec::new();
        if self.blocks {
            let within = counts.depths().skip((partition.start - padded.start) as usize).take(partition.len());
            gvcf::blocks(partition.start, within, bases, &mut blocks, |position| contig.ploidy(position));
        }
        self.counts.give(counts);
        clock.lap(Step::Counting);

        let phasing = phasing::phase(&candidates, reads);
        let phases = phasing.as_ref().map(|phasing| &phasing.reads[..]);
        let read_phases = phases.filter(|_| !reads.is_empty()).map(|phases| ReadPhases::new(reads, phases));
        clock.lap(Step::Phasing);

        let mut features = Vec::new();
        let mut sites: Vec<Site> = Vec::with_capacity(candidates.len());
        for (i, candidate) in candidates.into_iter().enumerate() {
            if (partition.start..partition.end).contains(&candidate.start) {
                let encoder = Encoder::new(&candidate, phases);
                AlleleSet::all(candidate.alternates.len()).for_each(|set| encoder.write(set, &mut features));
                let phases = phasing.as_ref().map(|phasing| phasing.candidates[i].clone());
                sites.push(Site { candidate, phases, answers: Vec::new() });
            }
        }
        let mut answers = self.small.predict(&features)?.into_iter();
        let mut unsure = Vec::new();
        for (i, Site { candidate, answers: sure, .. }) in sites.iter_mut().enumerate() {
            let mut sets = Vec::new();
            for (set, answer) in AlleleSet::all(candidate.alternates.len()).zip(&mut answers) {
                if is_sure(candidate, set, &answer) {
                    sure.push(Answer::new(set, Model::Small, answer));
                } else {
                    sets.push(set);
                }
            }
            if !sets.is_empty() {
                unsure.push(Unsure { site: i, sets });
            }
        }
        clock.lap(Step::SmallModel);

        let draw = |unsure| self.draw(unsure, &sites, reads, phases, bases);
        let pieces = pieces(&unsure, reads.len()).into_par_iter().map(draw).collect::<Result<_>>()?;
        for Site { candidate, .. } in &mut sites {
            // What only the steps so far needed.
            candidate.support = Vec::new();
            candidate.context = Vec::new();
        }
        self.summary.candidates.fetch_add(sites.len() as u64, Relaxed);
        Ok(Draft { contig: number, end: partition.end, sites, pieces, blocks, reads: read_phases })
    }

    /// Draws the images of `unsure`, some of a partition's `sites`, and has them looked at.
    fn draw(
        &self,
        unsure: &[Unsure],
        sites: &[Site],
        reads: &PartitionReads<'_>,
        phases: Option<&[u8]>,
        bases: &[u8],
    ) -> Result<Piece> {
        let mut clock = self.summary.clock();
        let mut images = self.images.take();
        images.clear();
        let mut drawing = Images::new(reads, phases, bases);
        let mut drawn = Vec::new();
        for &Unsure { site, ref sets } in unsure {
            drawing.draw(&sites[site].candidate, sets, &mut images);
            drawn.extend(sets.iter().map(|&set| (site, set)));
        }
        self.summary.images.fetch_add(drawn.len() as u64, Relaxed);
        clock.lap(Step::Drawing);
        let answers = match &self.scorer {
            Scorer::Here(model) => {
                let answers = model.predict(ImageBatch::new(&images.rows, &images.pixels)?);
                self.images.give(images);
                clock.lap(Step::MainModel);
                Answers::Known(answers)
            }
            #[cfg(feature = "gpu")]
            Scorer::Gpu(queue) => Answers::Awaited(queue.ask(images)?),
        };
        Ok(Piece { drawn, answers })
    }
}

/// Writes the chunks in order as they are `called`.
fn write(
    genome: &Genome<'_>,
    bases: &Bases<'_>,
    turns: &Turns,
    called: Receiver<Called>,
    mut files: Files,
    summary: &Summary,
    report: &Report<'_>,
) -> Result<()> {
    let mut waiting: BTreeMap<usize, Vec<Draft>> = BTreeMap::new();
    let mut written = 0;
    let mut assembler = Assembler::default();
    // The bases of the contigs that records may still be of: the last one's and the one before.
    let mut held: BTreeMap<usize, Arc<Vec<u8>>> = BTreeMap::new();
    for Called { chunk, drafts } in called {
        waiting.insert(chunk, drafts);
        while let Some(drafts) = waiting.remove(&written) {
            for draft in drafts {
                let contig = draft.contig;
                if let Entry::Vacant(entry) = held.entry(contig) {
                    entry.insert(bases.of(contig)?);
                }
                let partition = draft.finish(&genome.contigs[contig])?;
                let mut clock = summary.clock();
                assembler.push(partition, |i, record| files.push(genome.contig(i), &held[&i], record));
                held.retain(|&i, _| i >= contig);
                clock.lap(Step::Writing);
            }
            let mut clock = summary.clock();
            files.write()?;
            written += 1;
            turns.wrote_one();
            clock.lap(Step::Writing);
            let share = written as f64 / turns.chunks as f64;
            report(share, &format!("calling: {written} of {} chunks", turns.chunks));
        }
    }
    // Without the chunks of a thread that failed the files are left as they are, incomplete.
    if written == turns.chunks {
        assembler.finish(|i, record| files.push(genome.contig(i), &held[&i], record));
        summary.variants.store(files.variants, Relaxed);
        files.finish()?;
    }
    Ok(())
}

impl Genome<'_> {
    /// Contig number `i`, as the files know it.
    fn contig(&self, i: usize) -> Contig<'_> {
        Contig { id: self.ids[i], name: &self.contigs[i].name }
    }
}

/// Calls `genome` on `threads` threads, besides the GPU's and the one that writes `files`, and
/// tells `report` how far it is.
///
/// # Errors
///
/// If the reads or the reference cannot be read, a network fails, or the files cannot be written.
pub(super) fn call(
    genome: &Genome<'_>,
    small: &SmallModel,
    main: &mut MainModel,
    files: Files,
    threads: usize,
    report: &Report<'_>,
) -> Result<Summary> {
    let chunks = &chunks(genome.contigs)[..];
    let turns = &Turns::new(chunks.len(), AHEAD * threads);
    let bases = &Bases { genome, loaded: Mutex::default() };
    let images = &Spare::default();
    let summary = Summary::default();
    let blocks = files.has_blocks();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).stack_size(STACK).build()?;
    report(0.0, &format!("calling: 0 of {} chunks", chunks.len()));
    let results: Vec<Result<()>> = std::thread::scope(|scope| {
        let summary = &summary;
        let (called, to_write) = mpsc::channel();
        let writer = scope.spawn(move || turns.work(|| write(genome, bases, turns, to_write, files, summary, report)));
        let (scorer, gpu) = match main {
            MainModel::Cpu(model) => (Scorer::Here(model), None),
            #[cfg(feature = "gpu")]
            MainModel::Cuda(model) => {
                let (queue, requests) = gpu::Queue::new();
                let work = move || turns.work(|| gpu::score(model, &requests, images, summary));
                (Scorer::Gpu(queue), Some(scope.spawn(work)))
            }
        };
        let counts = Spare::default();
        let caller = Caller { genome, chunks, bases, small, scorer, called, blocks, counts, images, summary };
        let mut results = pool.broadcast(|_| turns.work(|| caller.run(turns)));
        // The caller's own keep the queues open.
        drop(caller);
        let join = |thread: std::thread::ScopedJoinHandle<'_, Result<()>>| {
            thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic))
        };
        results.extend([Some(writer), gpu].into_iter().flatten().map(join));
        results
    });
    let (stopped, failed): (Vec<_>, Vec<_>) =
        results.into_iter().filter_map(Result::err).partition(anyhow::Error::is::<Stopped>);
    failed.into_iter().chain(stopped).next().map_or(Ok(summary), Err)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn contig(intervals: &[(u32, u32)]) -> CalledContig {
        let intervals = intervals.iter().map(|&(start, end)| Interval { start, end }).collect();
        CalledContig { name: String::new(), len: 90_000_000, intervals, haploid_but: None }
    }

    #[test]
    fn a_chunk_has_neighbours_of_one_contig() {
        let contigs = [contig(&[(0, 1_010_000), (1_020_000, 1_030_000), (1_060_000, 1_060_001)]), contig(&[(5, 9)])];
        let chunks = chunks(&contigs);
        let shape: Vec<_> = chunks
            .iter()
            .map(|chunk| {
                let (first, last) = (chunk.partitions[0], chunk.partitions[chunk.partitions.len() - 1]);
                (chunk.contig, first.start, last.end, chunk.partitions.len())
            })
            .collect();
        let expected = [
            (0, 0, 500_000, 20),
            (0, 500_000, 1_000_000, 20),
            (0, 1_000_000, 1_030_000, 2),
            (0, 1_060_000, 1_060_001, 1),
            (1, 5, 9, 1),
        ];
        assert_eq!(shape, expected);
        let partitions: usize = contigs.iter().map(|contig| contig.partitions().count()).sum();
        assert_eq!(chunks.iter().map(|chunk| chunk.partitions.len()).sum::<usize>(), partitions);
    }

    #[test]
    fn pieces_have_enough_images_and_split_no_site() {
        let unsure = |images: &[usize]| -> Vec<Unsure> {
            let set = AlleleSet::all(1).next().expect("one allele");
            images.iter().enumerate().map(|(site, &n)| Unsure { site, sets: vec![set; n] }).collect()
        };
        let sizes = |images: &[usize], reads| -> Vec<usize> {
            pieces(&unsure(images), reads).iter().map(|p| p.len()).collect()
        };
        assert!(sizes(&[], 0).is_empty());
        assert_eq!(sizes(&[1, 3], 30), [2]);
        assert_eq!(sizes(&[1; 130], 200), [64, 64, 2]);
        assert_eq!(sizes(&[60, 3, 6, 64, 1], 30), [3, 1, 1]);
        assert_eq!(sizes(&[1; 40], 800), [16, 16, 8]);
        assert_eq!(sizes(&[1; 20], 100_000), [8, 8, 4]);
    }

    #[test]
    fn chunks_are_handed_out_in_order_until_a_thread_fails() {
        let turns = Turns::new(5, 2);
        assert_eq!([turns.take(), turns.take()], [Some(0), Some(1)]);
        turns.wrote_one();
        assert_eq!(turns.take(), Some(2));
        turns.work(|| Ok(())).expect("nothing failed");
        turns.wrote_one();
        assert_eq!(turns.take(), Some(3));
        turns.work::<()>(|| Err(anyhow!("this one"))).expect_err("failed");
        assert_eq!(turns.take(), None);
    }

    #[test]
    fn the_last_chunk_ends_the_work() {
        let turns = Turns::new(1, 9);
        assert_eq!([turns.take(), turns.take(), turns.take()], [Some(0), None, None]);
    }
}
