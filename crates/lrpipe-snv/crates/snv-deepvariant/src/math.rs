//! DeepVariant's arithmetic on probabilities (its `genomics_math`), operation for operation.

/// The probability of an error a quality is capped at.
const MAX_CONFIDENCE: f64 = 1.0 - 1.25e-10;

/// `-10 log10(1 - p)`, with `p` at most `max`.
#[must_use]
pub fn bounded_phred_below(p: f64, max: f64) -> f64 {
    -10.0 * (1.0 - p.min(max)).log10()
}

/// `-10 log10(1 - p)`, capped at about 99.
#[must_use]
pub fn bounded_phred(p: f64) -> f64 {
    bounded_phred_below(p, MAX_CONFIDENCE)
}

/// `log10(p)`, no lower than about -9.9.
#[must_use]
pub fn bounded_log10(p: f64) -> f64 {
    p.max(1.0 - MAX_CONFIDENCE).log10()
}

/// `log10(sum(10^x))`.
#[must_use]
pub fn log10_sum_exp(log10: &[f64]) -> f64 {
    let max = log10.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    max + log10.iter().map(|x| 10_f64.powf(x - max)).sum::<f64>().log10()
}

/// `log10` probabilities scaled to add up to 1.
#[must_use]
pub fn normalize_log10<const N: usize>(log10: [f64; N]) -> [f64; N] {
    let sum = log10_sum_exp(&log10);
    log10.map(|x| (x - sum).min(0.0))
}
