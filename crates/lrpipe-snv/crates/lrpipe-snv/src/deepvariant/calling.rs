//! Calls a genome on worker threads, a chunk at a time, and writes the files in order as it goes.
//!
//! A worker reads a chunk's reads once and does every step of its partitions but one: with a GPU,
//! the images go to the thread that has it. What the networks said then goes to the thread that
//! writes, which puts the chunks back in order, phases their partitions together and merges the
//! calls with the reference blocks.

use std::collections::btree_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::fmt;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver, Sender, SyncSender};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, Weak};
use std::time::{Duration, Instant};

use anyhow::{Context, Result, anyhow};
use lrpipe_reads::progress::Progress;
use lrpipe_reads::{IndexedReads, Reference};
use pasta::variant::Header;
use pasta::variant::io::writer::{IndexRequest, OutputType, WriteOptions, Writer};
use snv_deepvariant::alleles::{AlleleCounts, AlleleSet, Candidate};
use snv_deepvariant::assemble::{Assembler, Partition, Record};
use snv_deepvariant::calls::{Answer, Call, Filter, Model};
use snv_deepvariant::gvcf::{self, Block};
use snv_deepvariant::phase_sets::ReadPhases;
use snv_deepvariant::phasing::{self, AllelePhases};
use snv_deepvariant::pileup::{IMAGE_BYTES, Images};
use snv_deepvariant::reads::Reads;
use snv_deepvariant::regions::{CalledContig, Interval};
use snv_deepvariant::small_model::{Encoder, is_sure};
use snv_deepvariant::vcf::{Contig, FileKind, Records};
#[cfg(feature = "gpu")]
use snv_infer::GpuImageModel;
use snv_infer::{CpuImageModel, InferenceDevice, SmallModel};

use crate::settings::RunArgs;

/// The bases a chunk spans at most. A read across the border of two is read twice.
const CHUNK_BASES: u32 = 500_000;

/// The gap between two partitions that ends a chunk: the reads in between would be read for nothing.
const MAX_GAP: u32 = 20_000;

/// How many chunks a worker the workers may be ahead of the files: what is called waits in memory
/// until everything before it is written.
const AHEAD: usize = 4;

/// The images a worker collects before it has them looked at.
const BATCH: usize = 512;

/// Batches that wait for the GPU.
const QUEUE: usize = 4;

/// DeepVariant's main network, where it runs.
pub(super) enum MainModel {
    /// On every worker.
    Cpu(CpuImageModel),
    /// On a GPU, for all workers.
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

/// Neighbouring partitions of a contig, which one worker calls.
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

    /// The next chunk, or `None` if there are no more or a thread failed.
    fn take(&self) -> Option<usize> {
        let waiting = |state: &mut State| {
            !state.stopped && state.taken < self.chunks && state.taken >= state.written + self.ahead
        };
        let mut state = self.changed.wait_while(self.state(), waiting).expect("lock poisoned");
        if state.stopped || state.taken == self.chunks {
            return None;
        }
        state.taken += 1;
        Some(state.taken - 1)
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

/// The time the steps took, added up over the threads.
#[derive(Clone, Copy, Debug, Default)]
struct Times([Duration; Step::COUNT]);

#[derive(Clone, Copy, Debug)]
enum Step {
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

impl Times {
    /// Adds the time since `last` to `step`, and starts the next there.
    fn add(&mut self, step: Step, last: &mut Instant) {
        let now = Instant::now();
        self.0[step as usize] += now - *last;
        *last = now;
    }
}

/// What a run found, and what it took.
#[derive(Debug, Default)]
pub(super) struct Summary {
    /// Calls with a variant.
    pub(super) variants: u64,
    candidates: u64,
    images: u64,
    times: Times,
}

impl Summary {
    fn merge(&mut self, other: &Self) {
        self.variants += other.variants;
        self.candidates += other.candidates;
        self.images += other.images;
        for (sum, time) in self.times.0.iter_mut().zip(other.times.0) {
            *sum += time;
        }
    }
}

impl fmt::Display for Summary {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} candidates, {} images; thread-seconds:", self.candidates, self.images)?;
        for (i, (step, name)) in Step::ALL.into_iter().enumerate() {
            let separator = if i == 0 { "" } else { "," };
            write!(f, "{separator} {name} {:.1}", self.times.0[step as usize].as_secs_f64())?;
        }
        Ok(())
    }
}

/// A candidate, how its alleles are phased, and what the networks have said about it so far.
#[derive(Debug)]
struct Site {
    candidate: Candidate,
    phases: Option<AllelePhases>,
    answers: Vec<Answer>,
}

/// A partition the main network has not answered about yet.
#[derive(Debug)]
struct Draft {
    contig: usize,
    end: u32,
    sites: Vec<Site>,
    /// The site and the alleles each image is of, in the order they were drawn.
    drawn: Vec<(u32, AlleleSet)>,
    blocks: Vec<Block>,
    reads: Option<ReadPhases>,
}

impl Draft {
    /// The partition's calls, with the main network's answers about its images.
    fn finish(self, contig: &CalledContig, answers: &mut impl Iterator<Item = [f32; 3]>) -> Result<Partition> {
        let Self { end, mut sites, drawn, blocks, reads, .. } = self;
        for (site, set) in drawn {
            let answer = answers.next().context("the main network did not answer about every image")?;
            sites[site as usize].answers.push(Answer::new(set, Model::Main, answer));
        }
        let call = |site: &mut Site| {
            let ploidy = contig.ploidy(site.candidate.start);
            Call::new(&site.candidate, ploidy, site.phases.as_ref(), &mut site.answers)
        };
        Ok(Partition { contig: self.contig, end, calls: sites.iter_mut().map(call).collect(), blocks, reads })
    }
}

/// A chunk on which the networks have spoken.
struct Called {
    chunk: usize,
    drafts: Vec<Draft>,
    /// The main network's answers, in the order of the drafts' images.
    answers: Vec<[f32; 3]>,
}

/// What the workers send the GPU's thread.
#[cfg_attr(not(feature = "gpu"), expect(dead_code, reason = "only a GPU has a thread of its own"))]
enum ForGpu {
    /// The next images of a chunk.
    Images(usize, Vec<u8>),
    /// The chunk itself, after all its images.
    Chunk(usize, Vec<Draft>),
}

/// Where a worker has its images looked at.
#[derive(Clone)]
enum Scorer<'a> {
    /// By itself. The chunk then goes to the thread that writes.
    Here(&'a CpuImageModel, Sender<Called>),
    /// By the GPU's thread, which the chunk goes to as well.
    #[cfg_attr(not(feature = "gpu"), expect(dead_code, reason = "only a GPU has a thread of its own"))]
    Gpu(SyncSender<ForGpu>),
}

/// A thread that calls chunks, with what it keeps between them.
struct Worker<'a> {
    genome: &'a Genome<'a>,
    chunks: &'a [Chunk],
    bases: &'a Bases<'a>,
    small: &'a SmallModel,
    scorer: Scorer<'a>,
    /// Whether reference blocks are wanted.
    blocks: bool,
    source: IndexedReads,
    reads: Reads,
    counts: AlleleCounts,
    features: Vec<f32>,
    images: Vec<u8>,
    answers: Vec<[f32; 3]>,
    summary: Summary,
}

impl Worker<'_> {
    fn run(mut self, turns: &Turns) -> Result<Summary> {
        while let Some(chunk) = turns.take() {
            self.call(chunk)?;
        }
        Ok(self.summary)
    }

    fn call(&mut self, number: usize) -> Result<()> {
        let chunk = &self.chunks[number];
        let contig = &self.genome.contigs[chunk.contig];
        let bases = self.bases.of(chunk.contig)?;
        let mut last = Instant::now();
        let [first, .., end] = [chunk.partitions.first(), chunk.partitions.last()].map(|p| *p.expect("no empty chunk"));
        let interval = Interval { start: first.start, end: end.end };
        self.reads
            .load(&mut self.source, &contig.name, interval)
            .with_context(|| format!("reading {}:{}-{}", contig.name, interval.start + 1, interval.end))?;
        self.summary.times.add(Step::Reading, &mut last);
        let mut drafts = Vec::with_capacity(chunk.partitions.len());
        for &partition in &chunk.partitions {
            drafts.push(self.draft(chunk.contig, partition, &bases)?);
            if self.images.len() >= BATCH * IMAGE_BYTES {
                self.score(number)?;
            }
        }
        self.score(number)?;
        match &self.scorer {
            Scorer::Here(_, called) => {
                let answers = std::mem::take(&mut self.answers);
                called.send(Called { chunk: number, drafts, answers }).ok()
            }
            Scorer::Gpu(queue) => queue.send(ForGpu::Chunk(number, drafts)).ok(),
        }
        .context("another thread stopped")
    }

    /// Has the main network look at the images so far.
    fn score(&mut self, chunk: usize) -> Result<()> {
        if self.images.is_empty() {
            return Ok(());
        }
        match &self.scorer {
            Scorer::Here(model, _) => {
                let mut last = Instant::now();
                self.answers.extend(model.predict(&self.images)?);
                self.images.clear();
                self.summary.times.add(Step::MainModel, &mut last);
                Ok(())
            }
            Scorer::Gpu(queue) => {
                let images = std::mem::take(&mut self.images);
                queue.send(ForGpu::Images(chunk, images)).ok().context("the GPU's thread stopped")
            }
        }
    }

    /// Everything that is called in `partition` but what the main network has to say, whose images
    /// are added to the worker's.
    fn draft(&mut self, number: usize, partition: Interval, bases: &[u8]) -> Result<Draft> {
        let contig = &self.genome.contigs[number];
        let times = &mut self.summary.times;
        let mut last = Instant::now();
        let reads = self.reads.of_partition(partition);
        let padded = partition.padded(contig.len);
        self.counts.count(padded, &reads, bases);
        let candidates = self.counts.candidates(&reads, bases);
        let mut blocks = Vec::new();
        if self.blocks {
            let within = self.counts.depths().skip((partition.start - padded.start) as usize).take(partition.len());
            gvcf::blocks(partition.start, within, bases, &mut blocks, |position| contig.ploidy(position));
        }
        times.add(Step::Counting, &mut last);

        let phasing = phasing::phase(&candidates, &reads);
        let phases = phasing.as_ref().map(|phasing| &phasing.reads[..]);
        let read_phases = phases.filter(|_| !reads.is_empty()).map(|phases| ReadPhases::new(&reads, phases));
        times.add(Step::Phasing, &mut last);

        let alleles = |i: usize| phasing.as_ref().map(|phasing| phasing.candidates[i].clone());
        let within = |candidate: &Candidate| (partition.start..partition.end).contains(&candidate.start);
        let candidates: Vec<(Candidate, Option<AllelePhases>)> = candidates
            .into_iter()
            .enumerate()
            .filter(|(_, candidate)| within(candidate))
            .map(|(i, candidate)| (candidate, alleles(i)))
            .collect();
        self.features.clear();
        for (candidate, _) in &candidates {
            let encoder = Encoder::new(candidate, phases);
            AlleleSet::all(candidate.alternates.len()).for_each(|set| encoder.write(set, &mut self.features));
        }
        let mut answers = self.small.predict(&self.features)?.into_iter();
        times.add(Step::SmallModel, &mut last);

        let mut images = Images::new(&reads, phases, bases);
        let mut sites = Vec::with_capacity(candidates.len());
        let mut drawn = Vec::new();
        for (mut candidate, phases) in candidates {
            let mut sure = Vec::new();
            let mut unsure = Vec::new();
            for (set, answer) in AlleleSet::all(candidate.alternates.len()).zip(&mut answers) {
                if is_sure(&candidate, set, &answer) {
                    sure.push(Answer::new(set, Model::Small, answer));
                } else {
                    unsure.push(set);
                }
            }
            if !unsure.is_empty() {
                images.draw(&candidate, &unsure, &mut self.images);
                drawn.extend(unsure.iter().map(|&set| (sites.len() as u32, set)));
            }
            // What only the steps so far needed.
            candidate.support = Vec::new();
            candidate.context = Vec::new();
            sites.push(Site { candidate, phases, answers: sure });
        }
        times.add(Step::Drawing, &mut last);
        self.summary.candidates += sites.len() as u64;
        self.summary.images += drawn.len() as u64;
        Ok(Draft { contig: number, end: partition.end, sites, drawn, blocks, reads: read_phases })
    }
}

/// Has the GPU look at the images as they come, and passes the chunks on with its answers.
#[cfg(feature = "gpu")]
fn score_on_gpu(model: &mut GpuImageModel, queue: Receiver<ForGpu>, called: Sender<Called>) -> Result<Summary> {
    let mut summary = Summary::default();
    let mut answers: HashMap<usize, Vec<[f32; 3]>> = HashMap::new();
    for message in queue {
        match message {
            ForGpu::Images(chunk, images) => {
                let mut last = Instant::now();
                answers.entry(chunk).or_default().extend(model.predict(&images)?);
                summary.times.add(Step::MainModel, &mut last);
            }
            ForGpu::Chunk(chunk, drafts) => {
                let answers = answers.remove(&chunk).unwrap_or_default();
                called.send(Called { chunk, drafts, answers }).ok().context("the writing thread stopped")?;
            }
        }
    }
    Ok(summary)
}

/// A VCF or gVCF that is being written, in a directory of its own until it is complete.
struct File {
    kind: FileKind,
    writer: Writer,
    records: Records,
    path: PathBuf,
    /// Where it belongs.
    destination: PathBuf,
}

/// The index beside a file.
fn index(path: &Path) -> PathBuf {
    path.with_added_extension("tbi")
}

impl File {
    fn create(path: PathBuf, destination: PathBuf, header: &Header, kind: FileKind, threads: usize) -> Result<Self> {
        let options = WriteOptions { output_type: OutputType::VcfBgzf, level: None, threads };
        let context = || format!("writing {}", path.display());
        let mut writer = Writer::create(Some(&path), &options).with_context(context)?;
        writer.request_index(IndexRequest { path: index(&path), min_shift: 0 })?;
        writer.write_header(header).with_context(context)?;
        Ok(Self { kind, writer, records: Records::default(), path, destination })
    }

    /// Writes the records there are.
    fn write(&mut self, header: &Header) -> Result<()> {
        self.writer
            .write_spans(header, &self.records.text, &self.records.spans)
            .with_context(|| format!("writing {}", self.path.display()))?;
        self.records.clear();
        Ok(())
    }

    fn finish(self) -> Result<()> {
        self.writer.finish().with_context(|| format!("writing {}", self.path.display()))?;
        for (from, to) in [(&self.path, &self.destination), (&index(&self.path), &index(&self.destination))] {
            fs::rename(from, to).with_context(|| format!("moving {} to {}", from.display(), to.display()))?;
        }
        Ok(())
    }
}

/// The files a run writes.
pub(super) struct Files {
    header: Header,
    vcf: File,
    gvcf: Option<File>,
    /// Whether the VCF has the candidates that turned out not to be variants too.
    all_calls: bool,
    variants: u64,
}

impl Files {
    /// Creates the files `args` ask for in the directory `tmp`, to be moved to `--output` once they
    /// are complete.
    pub(super) fn create(args: &RunArgs, tmp: &Path, header: &str, threads: usize) -> Result<Self> {
        let header = Header::parse(header.as_bytes()).map_err(|e| anyhow!("the VCF header: {e}"))?;
        // Compression is a small part of the work, but on one thread it would hold up the rest.
        let threads = threads.div_ceil(4);
        let file = |name: &str, kind| File::create(tmp.join(name), args.output.join(name), &header, kind, threads);
        let vcf = file("merge_output.vcf.gz", FileKind::Vcf)?;
        let gvcf = args.gvcf.on().then(|| file("merge_output.gvcf.gz", FileKind::Gvcf)).transpose()?;
        Ok(Self { vcf, gvcf, all_calls: args.print_ref_calls, header, variants: 0 })
    }

    /// Adds a record of `contig`, which has these `bases`.
    fn push(&mut self, contig: Contig<'_>, bases: &[u8], record: Record<'_>) {
        match record {
            Record::Call(call) => {
                let is_variant = call.filter == Filter::Pass;
                self.variants += u64::from(is_variant);
                if self.all_calls || is_variant {
                    self.vcf.records.push_call(contig, call, self.vcf.kind);
                }
                if let Some(gvcf) = &mut self.gvcf {
                    gvcf.records.push_call(contig, call, gvcf.kind);
                }
            }
            Record::Block(block) => {
                if let Some(gvcf) = &mut self.gvcf {
                    gvcf.records.push_block(contig, &block, bases[block.interval.start as usize]);
                }
            }
        }
    }

    /// Writes the records there are.
    fn write(&mut self) -> Result<()> {
        self.vcf.write(&self.header)?;
        self.gvcf.as_mut().map_or(Ok(()), |gvcf| gvcf.write(&self.header))
    }

    fn finish(mut self) -> Result<()> {
        self.write()?;
        self.vcf.finish()?;
        self.gvcf.map_or(Ok(()), File::finish)
    }
}

/// Writes the chunks in order as they are `called`.
fn write(
    genome: &Genome<'_>,
    bases: &Bases<'_>,
    turns: &Turns,
    called: Receiver<Called>,
    mut files: Files,
    progress: &Progress,
) -> Result<Summary> {
    let mut summary = Summary::default();
    let mut waiting: BTreeMap<usize, Called> = BTreeMap::new();
    let mut written = 0;
    let mut assembler = Assembler::default();
    // The bases of the contigs that records may still be of: the last one's and the one before.
    let mut held: BTreeMap<usize, Arc<Vec<u8>>> = BTreeMap::new();
    for chunk in called {
        waiting.insert(chunk.chunk, chunk);
        while let Some(Called { drafts, answers, .. }) = waiting.remove(&written) {
            let mut last = Instant::now();
            let mut answers = answers.into_iter();
            for draft in drafts {
                let contig = draft.contig;
                if let Entry::Vacant(entry) = held.entry(contig) {
                    entry.insert(bases.of(contig)?);
                }
                let partition = draft.finish(&genome.contigs[contig], &mut answers)?;
                assembler.push(partition, |i, record| files.push(genome.contig(i), &held[&i], record));
                held.retain(|&i, _| i >= contig);
            }
            files.write()?;
            written += 1;
            turns.wrote_one();
            summary.times.add(Step::Writing, &mut last);
            let share = written as f64 / turns.chunks as f64;
            progress.report(share, &format!("calling: {written} of {} chunks", turns.chunks));
        }
    }
    // Without the chunks of a thread that failed the files are left as they are, incomplete.
    if written == turns.chunks {
        assembler.finish(|i, record| files.push(genome.contig(i), &held[&i], record));
        summary.variants = files.variants;
        files.finish()?;
    }
    Ok(summary)
}

impl Genome<'_> {
    /// Contig number `i`, as the files know it.
    fn contig(&self, i: usize) -> Contig<'_> {
        Contig { id: self.ids[i], name: &self.contigs[i].name }
    }
}

/// Calls `genome` on `workers` threads, besides the GPU's and the one that writes `files`.
///
/// # Errors
///
/// If the reads or the reference cannot be read, a network fails, or the files cannot be written.
pub(super) fn call(
    genome: &Genome<'_>,
    small: &SmallModel,
    main: &mut MainModel,
    files: Files,
    workers: usize,
    progress: &Progress,
) -> Result<Summary> {
    let chunks = &chunks(genome.contigs)[..];
    let turns = &Turns::new(chunks.len(), AHEAD * workers);
    let bases = &Bases { genome, loaded: Mutex::default() };
    let blocks = files.gvcf.is_some();
    progress.mark(0.0, &format!("calling: 0 of {} chunks", chunks.len()));
    std::thread::scope(|scope| {
        let (called, to_write) = mpsc::channel();
        // In the order their errors matter: one thread's failure is why those after it fail.
        let mut threads =
            vec![scope.spawn(move || turns.work(|| write(genome, bases, turns, to_write, files, progress)))];
        let scorer = match main {
            MainModel::Cpu(model) => Scorer::Here(model, called),
            #[cfg(feature = "gpu")]
            MainModel::Cuda(model) => {
                let (images, queue) = mpsc::sync_channel(QUEUE);
                threads.push(scope.spawn(move || turns.work(|| score_on_gpu(model, queue, called))));
                Scorer::Gpu(images)
            }
        };
        for _ in 0..workers {
            let scorer = scorer.clone();
            threads.push(scope.spawn(move || {
                turns.work(|| {
                    let mut source = IndexedReads::open(genome.reads, Some(genome.reference))?;
                    Reads::prepare(&mut source);
                    let worker = Worker {
                        genome,
                        chunks,
                        bases,
                        small,
                        scorer,
                        blocks,
                        source,
                        reads: Reads::default(),
                        counts: AlleleCounts::default(),
                        features: Vec::new(),
                        images: Vec::new(),
                        answers: Vec::new(),
                        summary: Summary::default(),
                    };
                    worker.run(turns)
                })
            }));
        }
        // The workers' own keep the queues open.
        drop(scorer);
        let mut summary = Ok(Summary::default());
        for thread in threads {
            let found = thread.join().unwrap_or_else(|panic| std::panic::resume_unwind(panic));
            if let Ok(sum) = &mut summary {
                match found {
                    Ok(found) => sum.merge(&found),
                    Err(e) => summary = Err(e),
                }
            }
        }
        summary
    })
}
