//! The text of VCF and gVCF files, which DeepVariant leaves to htslib.

use std::fmt::Write as _;

use pasta::variant::io::writer::RecordSpan;

use crate::calls::{Call, Filter};
use crate::gvcf::Block;

/// The header lines that say what the records' fields mean.
const FIELDS: &str = r#"##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=RefCall,Description="Genotyping model thinks this site is reference.">
##FILTER=<ID=LowQual,Description="Confidence in this variant being real is below calling threshold.">
##FILTER=<ID=NoCall,Description="Site has depth=0 resulting in no call.">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position (for use with symbolic alleles)">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Conditional genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block.">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Read depth for each allele">
##FORMAT=<ID=VAF,Number=A,Type=Float,Description="Variant allele fractions.">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods rounded to the closest integer">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">
##FORMAT=<ID=MID,Number=1,Type=String,Description="Identifies which model called this variant.">
"#;

/// The allele a gVCF record has for whatever its reads do not show.
const ANY_ALLELE: &str = "<*>";

/// The quality, as `PL` has it, of the genotypes with [`ANY_ALLELE`] at a call.
const ANY_ALLELE_LIKELIHOOD: u32 = 990;

/// The header of a file with one `sample`, whose `meta` lines say how it was made. `contigs` are
/// the reference's, with their lengths.
pub fn header<'a>(meta: &str, contigs: impl IntoIterator<Item = (&'a str, u32)>, sample: &str) -> String {
    let mut header = format!("##fileformat=VCFv4.2\n{FIELDS}{meta}");
    for (name, len) in contigs {
        writeln!(header, "##contig=<ID={name},length={len}>").expect("writing to a String cannot fail");
    }
    writeln!(header, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}")
        .expect("writing to a String cannot fail");
    header
}

/// A contig, by its number in the header and its name.
#[derive(Clone, Copy, Debug)]
pub struct Contig<'a> {
    /// The number, from 0.
    pub id: i32,
    /// The name.
    pub name: &'a str,
}

/// Which file a call is written for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FileKind {
    /// Variants only.
    Vcf,
    /// Variants only, without how DeepVariant phased them: for a phaser to read.
    Unphased,
    /// Every position.
    Gvcf,
}

/// Records as text, and where on the genome each lies.
#[derive(Clone, Debug, Default)]
pub struct Records {
    /// The lines.
    pub text: Vec<u8>,
    /// Each line's length and place.
    pub spans: Vec<RecordSpan>,
}

impl Records {
    /// Forgets the records, keeping the memory.
    pub fn clear(&mut self) {
        self.text.clear();
        self.spans.clear();
    }

    /// Adds a call.
    pub fn push_call(&mut self, contig: Contig<'_>, call: &Call, kind: FileKind) {
        let (mut genotype, mut phased, mut phase_set) = (call.genotype, call.phased, call.phase_set);
        if kind == FileKind::Unphased {
            genotype.sort_unstable();
            (phased, phase_set) = (false, None);
        }
        let begin = self.text.len();
        let out = &mut self.text;
        out.extend_from_slice(contig.name.as_bytes());
        out.push(b'\t');
        push_number(out, call.start + 1);
        out.extend_from_slice(b"\t.\t");
        out.extend_from_slice(&call.reference);
        out.push(b'\t');
        push_list(out, &call.alternates, |out, allele| out.extend_from_slice(allele));
        if kind == FileKind::Gvcf {
            out.push(b',');
            out.extend_from_slice(ANY_ALLELE.as_bytes());
        }
        out.push(b'\t');
        push_tenths(out, call.quality);
        out.push(b'\t');
        out.extend_from_slice(call.filter.as_str().as_bytes());
        out.extend_from_slice(b"\t.\tGT:GQ:DP:AD:VAF:");
        if phase_set.is_some() {
            out.extend_from_slice(b"PS:");
        }
        out.extend_from_slice(b"MID:PL\t");

        if call.filter == Filter::NoCall {
            out.extend_from_slice(b"./.");
        } else {
            push_number(out, genotype[0].into());
            out.push(if phased { b'|' } else { b'/' });
            push_number(out, genotype[1].into());
        }
        out.push(b':');
        push_number(out, call.genotype_quality.into());
        out.push(b':');
        push_number(out, call.depth);
        out.push(b':');
        push_list(out, &call.allele_depths, |out, &reads| push_number(out, reads));
        if kind == FileKind::Gvcf {
            out.extend_from_slice(b",0");
        }
        out.push(b':');
        push_list(out, &call.allele_depths[1..], |out, &reads| push_fraction(out, reads, call.depth));
        if kind == FileKind::Gvcf {
            out.extend_from_slice(b",0");
        }
        out.push(b':');
        if let Some(phase_set) = phase_set {
            push_number(out, phase_set);
            out.push(b':');
        }
        out.extend_from_slice(call.model.as_str().as_bytes());
        out.push(b':');
        push_likelihoods(out, &call.likelihoods);
        if kind == FileKind::Gvcf {
            for _ in 0..call.alternates.len() + 2 {
                out.push(b',');
                push_number(out, ANY_ALLELE_LIKELIHOOD);
            }
        }
        self.end(begin, contig, call.start, call.reference.len());
    }

    /// Adds a block of positions whose first base is `base`.
    pub fn push_block(&mut self, contig: Contig<'_>, block: &Block, base: u8) {
        let begin = self.text.len();
        let out = &mut self.text;
        let confidence = block.confidence;
        out.extend_from_slice(contig.name.as_bytes());
        out.push(b'\t');
        push_number(out, block.interval.start + 1);
        out.extend_from_slice(b"\t.\t");
        out.push(base);
        out.push(b'\t');
        out.extend_from_slice(ANY_ALLELE.as_bytes());
        out.extend_from_slice(b"\t0\t.\tEND=");
        push_number(out, block.interval.end);
        out.extend_from_slice(b"\tGT:GQ:MIN_DP:PL\t");
        out.extend_from_slice(if confidence.is_reference { b"0/0:" } else { b"./.:" });
        push_number(out, confidence.quality.into());
        out.push(b':');
        push_number(out, block.min_depth);
        out.push(b':');
        push_likelihoods(out, &confidence.likelihoods);
        self.end(begin, contig, block.interval.start, block.interval.len());
    }

    /// Ends the line that `begin`s there.
    fn end(&mut self, begin: usize, contig: Contig<'_>, start: u32, len: usize) {
        self.text.push(b'\n');
        self.spans.push(RecordSpan {
            len: (self.text.len() - begin) as u32,
            rid: contig.id,
            pos: start.into(),
            rlen: len as i64,
        });
    }
}

/// Appends `items` with commas between them.
fn push_list<T>(out: &mut Vec<u8>, items: &[T], push: impl Fn(&mut Vec<u8>, &T)) {
    for (i, item) in items.iter().enumerate() {
        if i > 0 {
            out.push(b',');
        }
        push(out, item);
    }
}

fn push_number(out: &mut Vec<u8>, number: u32) {
    push_padded(out, number.into(), 1);
}

/// Appends a number with zeros before it if it has fewer than `width` digits.
fn push_padded(out: &mut Vec<u8>, mut number: u64, width: usize) {
    let mut digits = [b'0'; 20];
    let mut at = digits.len();
    while number > 0 {
        at -= 1;
        digits[at] = b'0' + (number % 10) as u8;
        number /= 10;
    }
    out.extend_from_slice(&digits[at.min(digits.len() - width)..]);
}

/// Appends a quality to one decimal, which is left out if it is 0.
fn push_tenths(out: &mut Vec<u8>, quality: f64) {
    let tenths = (quality * 10.0 + 0.5).floor() as u32;
    push_number(out, tenths / 10);
    if !tenths.is_multiple_of(10) {
        out.push(b'.');
        push_number(out, tenths % 10);
    }
}

/// Appends `reads / depth` as htslib's `kputd` writes the `float`: to six significant digits, the
/// seventh rounded half up, without zeros at the end.
fn push_fraction(out: &mut Vec<u8>, reads: u32, depth: u32) {
    let fraction = f64::from((f64::from(reads) / f64::from(depth)) as f32);
    if reads == 0 || fraction >= 1.0 {
        out.push(if reads == 0 { b'0' } else { b'1' });
        return;
    }
    // Ten decimals, of which some are left out.
    let (mut value, mut drop) = ((fraction * 1e10) as u64, 10_000);
    let mut decimals = 6;
    while drop > 10 && value * 10 < 10_000_000_000 / 10_u64.pow(decimals - 6) {
        (drop, decimals) = (drop / 10, decimals + 1);
    }
    value = (value + drop / 2) / drop;
    if value == 10_u64.pow(decimals) {
        out.push(b'1');
        return;
    }
    out.extend_from_slice(b"0.");
    push_padded(out, value, decimals as usize);
    while out.ends_with(b"0") {
        out.pop();
    }
}

/// Appends how much less likely than the likeliest each genotype is, in whole tenths of `log10`.
fn push_likelihoods(out: &mut Vec<u8>, log10: &[f64]) {
    let most = log10.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    push_list(out, log10, |out, likelihood| push_number(out, (-10.0 * (likelihood - most)) as u32));
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::calls::Model;

    fn text(push: impl Fn(&mut Vec<u8>)) -> String {
        let mut out = Vec::new();
        push(&mut out);
        String::from_utf8(out).expect("ASCII")
    }

    #[test]
    fn numbers_are_as_htslib_writes_them() {
        let fraction = |reads, depth| text(|out| push_fraction(out, reads, depth));
        // The first are ties, which `printf` would round to even.
        assert_eq!(fraction(125, 128), "0.976563");
        assert_eq!(fraction(34, 512), "0.0664063");
        assert_eq!(fraction(24, 49), "0.489796");
        assert_eq!(fraction(2, 3), "0.666667");
        assert_eq!(fraction(3, 32), "0.09375");
        assert_eq!(fraction(1, 10), "0.1");
        assert_eq!(fraction(1, 100), "0.01");
        assert_eq!(fraction(2, 1500), "0.00133333");
        assert_eq!(fraction(1, 1500), "0.000666667");
        assert_eq!((fraction(0, 9), fraction(9, 9)), ("0".to_owned(), "1".to_owned()));

        let tenths = |quality| text(|out| push_tenths(out, quality));
        assert_eq!([0.0, 0.04, 0.05, 8.649_999, 30.0, 99.030_9].map(tenths), ["0", "0", "0.1", "8.6", "30", "99"]);
        assert_eq!(text(|out| push_likelihoods(out, &[-5.27, -0.001, -8.0])), "52,0,79");
    }

    #[test]
    fn each_file_has_its_own_of_a_call() {
        let call = Call {
            start: 101_337,
            reference: b"T".to_vec(),
            alternates: vec![b"C".to_vec()],
            genotype: [1, 0],
            phased: true,
            phase_set: Some(101_338),
            genotype_quality: 43,
            quality: 43.1,
            filter: Filter::Pass,
            depth: 61,
            allele_depths: vec![33, 28],
            likelihoods: vec![-4.35, 0.0, -5.55],
            model: Model::Small,
            in_phased_partition: true,
            starts_block: false,
        };
        let line = |kind| {
            let mut records = Records::default();
            records.push_call(Contig { id: 19, name: "chr20" }, &call, kind);
            let [span] = records.spans[..] else { panic!("{} records", records.spans.len()) };
            assert_eq!((span.rid, span.pos, span.rlen), (19, 101_337, 1));
            assert_eq!(span.len as usize, records.text.len());
            String::from_utf8(records.text).expect("ASCII")
        };
        // The first two are DeepVariant's own of the public sample HG002.
        assert_eq!(
            line(FileKind::Vcf),
            "chr20\t101338\t.\tT\tC\t43.1\tPASS\t.\tGT:GQ:DP:AD:VAF:PS:MID:PL\t\
             1|0:43:61:33,28:0.459016:101338:small_model:43,0,55\n"
        );
        assert_eq!(
            line(FileKind::Gvcf),
            "chr20\t101338\t.\tT\tC,<*>\t43.1\tPASS\t.\tGT:GQ:DP:AD:VAF:PS:MID:PL\t\
             1|0:43:61:33,28,0:0.459016,0:101338:small_model:43,0,55,990,990,990\n"
        );
        assert_eq!(
            line(FileKind::Unphased),
            "chr20\t101338\t.\tT\tC\t43.1\tPASS\t.\tGT:GQ:DP:AD:VAF:MID:PL\t\
             0/1:43:61:33,28:0.459016:small_model:43,0,55\n"
        );
    }

    #[test]
    fn a_header_names_the_contigs_and_the_sample() {
        let header = header("##source=here\n", [("chr1", 9), ("chr2", 7)], "HG002");
        assert!(header.starts_with("##fileformat=VCFv4.2\n##FILTER=<ID=PASS,"));
        let end = "##source=here\n##contig=<ID=chr1,length=9>\n##contig=<ID=chr2,length=7>\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n";
        assert!(header.ends_with(end), "{header}");
    }
}
