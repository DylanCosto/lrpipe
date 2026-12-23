//! `lrpipe-snv run --caller deepvariant`: small variants from PacBio HiFi reads as DeepVariant
//! 1.10.0 calls them, with the networks it comes with (the crate `snv-deepvariant` has its steps).

mod calling;
mod files;
#[cfg(feature = "gpu")]
mod gpu;

use std::collections::HashMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::time::Instant;

use anyhow::{Context, Result, bail, ensure};
use lrpipe_reads::progress::Progress;
use lrpipe_reads::{IndexedReads, Reference};
use serde_json::{Value, json};
use snv_deepvariant::regions::{CalledContig, Interval, called_contigs, is_excluded};
use snv_deepvariant::vcf;
use snv_infer::{InferenceDevice, SmallModel};
use snv_phase::{PhaseJob, haplotag_output, phase_output};

use crate::contigs::{bed_rows, fai_contigs};
use crate::pipeline::{check_files, check_values, clear_previous_run, remove_intermediate};
use crate::settings::{AmbiguousBases, GenderArg, Platform, RunArgs};
use calling::{Genome, MainModel};
use files::{Files, GVCF, PHASED, TO_PHASE, VCF, deliver};

/// The share of a run that is calling, if the calls are phased after it.
const CALLING: f64 = 0.85;

/// The file of a model directory that says how it wants to be used.
const MODEL_SETTINGS: &str = "model.example_info.json";

/// What [`MODEL_SETTINGS`] says of the model this caller is written for.
fn model_settings() -> Value {
    json!({
        "version": "1.10.0",
        "shape": [100, 147, 10],
        "channels": [1, 2, 3, 4, 5, 6, 7, 26, 9, 10],
        "flags_for_calling": {
            "alt_aligned_pileup": "diff_channels",
            "call_small_model_examples": true,
            "keep_supplementary_alignments": true,
            "max_reads_per_partition": 1500,
            "min_mapping_quality": 1,
            "parse_sam_aux_fields": true,
            "partition_size": 25000,
            "phase_reads": true,
            "pileup_image_height": 100,
            "pileup_image_width": 147,
            "realign_reads": false,
            "small_model_indel_gq_threshold": 22,
            "small_model_snp_gq_threshold": 19,
            "small_model_vaf_context_window_size": 51,
            "sort_by_haplotypes": true,
            "track_ref_reads": true,
            "trim_reads_for_pileup": true,
            "vsc_min_indel_fraction_for_small_indels": 0.12,
            "vsc_min_indel_fraction_for_large_indels": 0.05,
            "vsc_small_indel_threshold": 1,
            "vsc_min_fraction_indels": 0.12
        }
    })
}

/// Calls the variants `args` ask for.
///
/// # Errors
///
/// If an option, an input or a model does not suit DeepVariant, or calling fails.
pub(crate) fn run(args: &RunArgs) -> Result<()> {
    let started = Instant::now();
    check_options(args)?;
    let device = prepare_device(args)?;
    check_files(args)?;
    let bed = check_values(args)?;
    let small_model = small_model_path(args)?;
    check_settings(&args.model_path)?;
    let small = SmallModel::load(&small_model).context("checking --small-model-path")?;
    let mut main = MainModel::load(&args.model_path, device)
        .with_context(|| format!("checking --model-path {}", args.model_path.display()))?;

    let reference = Reference::open(&args.reference)?;
    let lens = contig_lens(&args.reference)?;
    let contigs = {
        let reads = IndexedReads::open(&args.bam, Some(&reference))?;
        let named: HashMap<&str, u32> = reads
            .header()
            .reference_sequences()
            .iter()
            .filter_map(|(name, map)| {
                Some((std::str::from_utf8(name.as_ref()).ok()?, u32::try_from(usize::from(map.length())).ok()?))
            })
            .collect();
        contigs_to_call(args, bed.as_deref(), &lens, &named)?
    };

    clear_previous_run(&args.output)?;
    let tmp = args.output.join("tmp");
    let progress = Progress::from_env();
    let threads = args.threads.clamp(1, std::thread::available_parallelism().map_or(usize::MAX, |n| n.get()));
    let header = header(args, &lens);
    let names: Vec<&str> = contigs.iter().map(|contig| contig.name.as_str()).collect();
    log::info!("calling variants as DeepVariant 1.10.0 does on {threads} threads in contigs: {}", names.join(" "));
    let files = Files::create(args, &tmp, &header, threads)?;
    let ids = names.iter().map(|name| lens.iter().position(|(n, _)| n == name).map_or(0, |i| i as i32)).collect();
    let genome = Genome { reads: &args.bam, reference: &reference, contigs: &contigs, ids };
    let calling = if phases_calls(args) { CALLING } else { 1.0 };
    let report = |share: f64, what: &str| progress.report(calling * share, what);
    let summary = calling::call(&genome, &small, &mut main, files, threads, &report)?;
    log::info!("{summary}");
    deliver(VCF, &tmp, &args.output)?;
    if args.gvcf.on() {
        deliver(GVCF, &tmp, &args.output)?;
    }
    log::info!("{} variants in {} ({:.1?})", summary.variants(), args.output.display(), started.elapsed());
    if phases_calls(args) {
        progress.mark(calling, "phasing the calls");
        phase(args, &tmp, threads)?;
        log::info!("phased calls in {} ({:.1?})", args.output.join(PHASED).display(), started.elapsed());
    }
    remove_intermediate(args, &tmp)?;
    progress.report(1.0, "done");
    Ok(())
}

/// Whether the calls are to be phased once more, along whole contigs.
fn phases_calls(args: &RunArgs) -> bool {
    args.enable_phasing || args.use_whatshap_for_final_output_phasing || haplotags(args)
}

/// Whether the reads are to be tagged with the haplotypes of those phased calls.
fn haplotags(args: &RunArgs) -> bool {
    args.use_whatshap_for_final_output_haplotagging
}

/// Phases the calls that were written for it, as after Clair3's calling. DeepVariant itself phases
/// within its partitions, and joins these where reads span them.
fn phase(args: &RunArgs, tmp: &Path, threads: usize) -> Result<()> {
    let phased = tmp.join(PHASED);
    phase_output(&PhaseJob {
        variants: &tmp.join(TO_PHASE),
        alignments: &args.bam,
        reference: &args.reference,
        contig: "the calls",
        output: &phased,
        threads,
    })?;
    ensure!(snv_merge::tabix_index(&phased)?, "could not index {}", phased.display());
    deliver(PHASED, tmp, &args.output)?;
    if haplotags(args) {
        let bam = args.output.join("phased_output.bam");
        haplotag_output(&args.output.join(PHASED), &args.bam, &args.reference, &bam, threads)?;
        log::info!("reads with haplotypes in {}", bam.display());
    }
    Ok(())
}

/// Fails if `args` ask for something this caller does not do.
fn check_options(args: &RunArgs) -> Result<()> {
    if args.platform != Platform::Hifi {
        bail!(
            "--caller deepvariant has DeepVariant's calling of PacBio HiFi reads: give --platform hifi with such reads, \
             or --caller clair3 with others"
        );
    }
    let clair3s = [
        ("--vcf-fn", args.vcf_fn.is_some()),
        ("--ambiguous-bases n", args.ambiguous_bases != AmbiguousBases::Vcf),
        ("--qual", args.qual != 2),
        ("--chunk-num", args.chunk_num != 0),
        ("--chunk-size", args.chunk_size != 5_000_000),
        ("--snp-min-af", args.snp_min_af != 0.0),
        ("--indel-min-af", args.indel_min_af != 0.0),
        ("--var-pct-full", args.var_pct_full != 0.0),
        ("--ref-pct-full", args.ref_pct_full != 0.0),
        ("--var-pct-phasing", args.var_pct_phasing != 0.0),
        ("--pileup-model-prefix", args.pileup_model_prefix != "pileup"),
        ("--fa-model-prefix", args.fa_model_prefix != "full_alignment"),
        ("--min-mq", args.min_mq != 5),
        ("--min-coverage", args.min_coverage != 2),
        ("--fast-mode", args.fast_mode),
        ("--pileup-only", args.pileup_only),
        ("--call-snp-only", args.call_snp_only),
        ("--enable-variant-calling-at-sequence-head-and-tail", args.enable_variant_calling_at_sequence_head_and_tail),
        ("--enable-long-indel", args.enable_long_indel),
        ("--keep-iupac-bases", args.keep_iupac_bases),
        ("--no-phasing-for-fa", args.no_phasing_for_fa),
        ("--haploid-precise", args.haploid_precise),
        ("--haploid-sensitive", args.haploid_sensitive),
        ("--include-all-ctgs", args.include_all_ctgs),
        ("--disable-c-impl", args.disable_c_impl),
        ("--enable-dwell-time", args.enable_dwell_time),
        ("--approximate", args.approximate),
        ("--use-longphase-for-intermediate-phasing", args.use_longphase_for_intermediate_phasing),
        ("--longphase-for-phasing", args.longphase_for_phasing),
        ("--use-longphase-for-final-output-phasing", args.use_longphase_for_final_output_phasing),
    ];
    let given: Vec<&str> =
        clair3s.into_iter().chain(args.gvcf.changed()).filter(|(_, given)| *given).map(|(option, _)| option).collect();
    if !given.is_empty() {
        bail!("{} only apply to --caller clair3, not to --caller deepvariant", given.join(", "));
    }
    Ok(())
}

/// The device to run DeepVariant's main network on, set up for it.
fn prepare_device(args: &RunArgs) -> Result<InferenceDevice> {
    let device = match args.device {
        InferenceDevice::Cpu if args.use_gpu => InferenceDevice::Cuda(0),
        device => device,
    };
    match device {
        InferenceDevice::Cpu => {}
        #[cfg(not(feature = "gpu"))]
        InferenceDevice::Cuda(_) => bail!("this build has no GPU calling (--device cuda:N needs the `gpu` feature)"),
        #[cfg(feature = "gpu")]
        InferenceDevice::Cuda(i) => {
            if let Some(nvrtc) = &args.nvrtc {
                snv_infer::use_nvrtc(nvrtc)?;
            }
            if args.gpu_wait == crate::settings::GpuWait::Block && !snv_infer::block_while_waiting(i) {
                log::warn!("--gpu-wait block: could not set the CUDA runtime's blocking wait; waiting on a core");
            }
            snv_infer::check_cuda_device(i).context("checking --device")?;
        }
        _ => bail!("--caller deepvariant runs on the CPU or a CUDA GPU: give --device cpu or cuda:N"),
    }
    Ok(device)
}

/// `--small-model-path`, or where DeepVariant's image has the small model that goes with the model.
fn small_model_path(args: &RunArgs) -> Result<PathBuf> {
    if let Some(path) = &args.small_model_path {
        return Ok(path.clone());
    }
    let model = fs::canonicalize(&args.model_path)
        .with_context(|| format!("checking --model-path {}", args.model_path.display()))?;
    let beside = model.file_name().zip(model.parent().and_then(Path::parent));
    let beside = beside.map(|(name, images)| images.join("smallmodels").join(name).join("model.keras"));
    beside.filter(|path| path.is_file()).with_context(|| {
        format!(
            "the small model that goes with --model-path {} is not where DeepVariant's image has it \
             (../../smallmodels/NAME/model.keras): give its path as --small-model-path",
            args.model_path.display()
        )
    })
}

/// Fails unless the model in `dir` is the one this caller is written for: another needs other
/// images, or candidates chosen in another way.
fn check_settings(dir: &Path) -> Result<()> {
    let path = dir.join(MODEL_SETTINGS);
    let text = fs::read_to_string(&path)
        .with_context(|| format!("checking --model-path {}: cannot read {}", dir.display(), path.display()))?;
    let mut found: Value = serde_json::from_str(&text).with_context(|| format!("reading {}", path.display()))?;
    if let Some(flags) = found.get_mut("flags_for_calling").and_then(Value::as_object_mut) {
        // A path inside DeepVariant's image.
        flags.remove("trained_small_model_path");
    }
    if found != model_settings() {
        bail!(
            "--model-path {}: {} does not have the settings of DeepVariant 1.10.0's PacBio model, the one \
             --caller deepvariant is written for",
            dir.display(),
            path.display()
        );
    }
    Ok(())
}

/// The reference's contigs and their lengths, by its `.fai`.
fn contig_lens(reference: &Path) -> Result<Vec<(String, u32)>> {
    let contigs = fai_contigs(reference)?.into_iter();
    contigs
        .map(|(name, len)| {
            let len = u32::try_from(len).with_context(|| format!("{name} is too long: {len} bases"))?;
            Ok((name, len))
        })
        .collect()
}

/// The contigs to call and what of them, from `--ctg-name`, `--bed-fn` (its rows are `bed`) and the
/// sample's sex, in the reference's order. `lens` are the reference's contigs and `reads` those of
/// the reads' header.
fn contigs_to_call(
    args: &RunArgs,
    bed: Option<&[(String, i64, i64)]>,
    lens: &[(String, u32)],
    reads: &HashMap<&str, u32>,
) -> Result<Vec<CalledContig>> {
    let named: Option<Vec<&str>> = args.ctg_name.as_deref().filter(|n| !n.is_empty()).map(|n| n.split(',').collect());
    for name in named.iter().flatten() {
        if is_excluded(name) {
            log::warn!("{name} is not called: DeepVariant leaves it out, as its models are for the other contigs");
        } else if !lens.iter().any(|(contig, _)| contig == name) {
            log::warn!("Contig {name} given but not found in reference fai file");
        }
    }
    let base = |position: i64| u32::try_from(position).unwrap_or(u32::MAX);
    let regions: Option<Vec<(String, Interval)>> = match (&named, bed) {
        (None, None) => None,
        (Some(names), None) => {
            Some(names.iter().map(|name| ((*name).to_owned(), Interval { start: 0, end: u32::MAX })).collect())
        }
        (_, Some(rows)) => Some(
            rows.iter()
                .filter(|(contig, ..)| named.as_ref().is_none_or(|names| names.contains(&contig.as_str())))
                .map(|(contig, start, end)| (contig.clone(), Interval { start: base(*start), end: base(*end) }))
                .collect(),
        ),
    };
    let reference = lens.iter().map(|(name, len)| (name.as_str(), *len));
    let mut contigs = called_contigs(reference, reads, regions.as_deref())
        .with_context(|| format!("checking --bam {} against --ref", args.bam.display()))?;
    contigs.retain(|contig| i64::from(contig.len) >= args.min_contig_size);
    let is = |contig: &CalledContig, names: [&str; 2]| names.contains(&contig.name.as_str());
    match args.gender {
        GenderArg::Unknown => {}
        GenderArg::Female => contigs.retain(|contig| !is(contig, ["chrY", "Y"])),
        GenderArg::Male => {
            let shared = match &args.par_regions_bed {
                Some(bed) => bed_rows(bed).with_context(|| format!("checking --par-regions-bed {}", bed.display()))?,
                None => {
                    log::info!(
                        "--gender male without --par-regions-bed: chrX/chrY PAR regions will be treated as haploid"
                    );
                    Vec::new()
                }
            };
            for contig in contigs.iter_mut().filter(|contig| is(contig, ["chrX", "X"]) || is(contig, ["chrY", "Y"])) {
                let its = shared.iter().filter(|(name, ..)| *name == contig.name);
                contig.haploid_but =
                    Some(its.map(|(_, start, end)| Interval { start: base(*start), end: base(*end) }).collect());
            }
        }
    }
    Ok(contigs)
}

/// The header of both files.
fn header(args: &RunArgs, lens: &[(String, u32)]) -> String {
    let command: Vec<String> = std::env::args_os().map(|arg| arg.to_string_lossy().replace('\n', " ")).collect();
    let meta = format!(
        "##source=lrpipe-snv {}, calling as DeepVariant 1.10.0 does with its PacBio model\n##reference={}\n\
         ##cmdline={}\n",
        env!("CARGO_PKG_VERSION"),
        args.reference.display(),
        command.join(" ")
    );
    vcf::header(&meta, lens.iter().map(|(name, len)| (name.as_str(), *len)), &args.sample_name)
}

#[cfg(test)]
mod tests {
    use clap::Parser;

    use super::*;

    #[derive(Debug, Parser)]
    struct Cli {
        #[command(flatten)]
        run: RunArgs,
    }

    /// The arguments of a run with `--caller deepvariant` and those `given`.
    fn args(given: &[&str]) -> RunArgs {
        let line =
            ["lrpipe-snv", "-b", "in.bam", "-f", "ref.fa", "-m", "model", "-o", "out", "--caller", "deepvariant"];
        Cli::try_parse_from(line.iter().chain(given)).expect("parses").run
    }

    #[test]
    fn what_this_caller_does_not_do_is_refused() {
        let hifi = |given: &[&str]| check_options(&args(&[&["-p", "hifi"], given].concat()));
        hifi(&[]).expect("nothing is asked for");
        hifi(&["--gvcf", "--print-ref-calls", "--gender", "male", "--enable-phasing", "--read-order", "input"])
            .expect("all of this is done");
        let refused = |given: &[&str]| hifi(given).expect_err("not done").to_string();
        assert_eq!(
            refused(&["--qual", "5", "--approximate", "--gq-bin-size", "3"]),
            "--qual, --approximate, --gq-bin-size only apply to --caller clair3, not to --caller deepvariant"
        );
        assert!(refused(&["--vcf-fn", "sites.vcf"]).starts_with("--vcf-fn only apply"));
        let ont = check_options(&args(&["-p", "ont"])).expect_err("other reads").to_string();
        assert!(ont.contains("--platform hifi") && ont.contains("--caller clair3"), "{ont}");
    }

    #[test]
    fn calls_are_phased_again_when_that_or_tagged_reads_are_wanted() {
        assert!(!phases_calls(&args(&[])));
        assert!(phases_calls(&args(&["--enable-phasing"])) && !haplotags(&args(&["--enable-phasing"])));
        assert!(phases_calls(&args(&["--use-whatshap-for-final-output-phasing"])));
        let tagged = args(&["--use-whatshap-for-final-output-haplotagging"]);
        assert!(phases_calls(&tagged) && haplotags(&tagged));
    }

    /// An empty directory for a test's files.
    fn scratch(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("lrpipe-snv-deepvariant-{name}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("scratch directory");
        dir
    }

    #[test]
    fn a_model_with_other_settings_is_refused() {
        let dir = scratch("settings");
        let write = |settings: &Value| fs::write(dir.join(MODEL_SETTINGS), settings.to_string()).expect("written");
        assert!(check_settings(&dir).expect_err("no file").to_string().contains(MODEL_SETTINGS));
        let mut settings = model_settings();
        settings["flags_for_calling"]["trained_small_model_path"] = json!("/opt/smallmodels/pacbio/model.keras");
        write(&settings);
        check_settings(&dir).expect("DeepVariant's own, with a path in its image");
        settings["flags_for_calling"]["pileup_image_height"] = json!(200);
        write(&settings);
        assert!(check_settings(&dir).expect_err("another image").to_string().contains("does not have the settings"));
        fs::remove_dir_all(&dir).expect("removed");
    }

    #[test]
    fn the_small_model_is_found_where_the_image_has_it() {
        let dir = scratch("small-model");
        let (model, small) = (dir.join("models/pacbio"), dir.join("smallmodels/pacbio"));
        fs::create_dir_all(&model).expect("created");
        fs::create_dir_all(&small).expect("created");
        let mut args = args(&[]);
        args.model_path = model;
        assert!(small_model_path(&args).expect_err("none").to_string().contains("--small-model-path"));
        fs::write(small.join("model.keras"), "").expect("written");
        let found = small_model_path(&args).expect("beside the model");
        assert!(found.ends_with("smallmodels/pacbio/model.keras"), "{}", found.display());
        args.small_model_path = Some("elsewhere.keras".into());
        assert_eq!(small_model_path(&args).expect("given"), Path::new("elsewhere.keras"));
        fs::remove_dir_all(&dir).expect("removed");
    }

    #[test]
    fn contigs_follow_the_options() {
        let lens =
            [("chr1", 90_000), ("chrX", 50_000), ("chrY", 20_000), ("chrM", 900)].map(|(n, l)| (n.to_owned(), l));
        let reads: HashMap<&str, u32> = lens.iter().map(|(name, len)| (name.as_str(), *len)).collect();
        let called = |given: &[&str], bed: Option<&[(String, i64, i64)]>| {
            contigs_to_call(&args(given), bed, &lens, &reads).expect("contigs")
        };
        let names = |contigs: &[CalledContig]| contigs.iter().map(|c| c.name.clone()).collect::<Vec<_>>().join(",");
        let interval = |start, end| Interval { start, end };

        assert_eq!(names(&called(&[], None)), "chr1,chrX,chrY,chrM");
        assert_eq!(names(&called(&["--gender", "female"], None)), "chr1,chrX,chrM");
        assert_eq!(names(&called(&["--min-contig-size", "1000"], None)), "chr1,chrX,chrY");
        let some = called(&["--ctg-name", "chrX,chr1,chr9"], None);
        assert_eq!((names(&some).as_str(), &some[1].intervals[..]), ("chr1,chrX", &[interval(0, 50_000)][..]));

        let bed = [("chrX", 10, 60_000), ("chr1", 5, 9)].map(|(name, start, end)| (name.to_owned(), start, end));
        let both = called(&[], Some(&bed));
        assert_eq!((names(&both).as_str(), &both[1].intervals[..]), ("chr1,chrX", &[interval(10, 50_000)][..]));
        assert_eq!(names(&called(&["--ctg-name", "chrX"], Some(&bed))), "chrX");

        let man = called(&["--gender", "male"], None);
        assert_eq!(man[0].haploid_but, None);
        assert_eq!([&man[1].haploid_but, &man[2].haploid_but], [&Some(Vec::new()); 2], "no PARs were given");
        let dir = scratch("pars");
        let pars = dir.join("par.bed");
        fs::write(&pars, "chrX\t100\t200\nchrY\t50\t150\n").expect("written");
        let man = called(&["--gender", "male", "--par-regions-bed", pars.to_str().expect("UTF-8")], None);
        assert_eq!(man[1].haploid_but, Some(vec![interval(100, 200)]));
        assert_eq!(man[2].haploid_but, Some(vec![interval(50, 150)]));
        fs::remove_dir_all(&dir).expect("removed");
    }
}
