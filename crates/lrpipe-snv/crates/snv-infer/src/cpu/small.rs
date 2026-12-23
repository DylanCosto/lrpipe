//! DeepVariant's small model: the network that settles the clear candidates from what the reads
//! add up to, without an image of them.
//!
//! DeepVariant runs it with JAX on the CPU, 128 rows at a time. This adds up the same products in
//! the same order, so the probabilities are the same to the last bit. That order depends on the
//! rows of a batch and, in Eigen, on the threads: here it is that of a computer with 24 cores.

use std::path::Path;

use super::{Dense, Weights};
use crate::Error;
use crate::keras::read_layers;

/// Values the small model sees of a candidate.
pub const SMALL_MODEL_FEATURES: usize = 106;

/// The rows JAX takes at a time. How a row is summed depends on how many there are.
const BATCH: usize = 128;

/// DeepVariant's small model (`model.keras`): two layers with ReLU, then the probabilities of the
/// reference, one alternate allele and two.
#[derive(Debug)]
pub struct SmallModel {
    hidden: [Dense; 2],
    logits: Dense,
}

impl SmallModel {
    /// Loads the model from its Keras file.
    ///
    /// # Errors
    ///
    /// If the file cannot be read or does not hold this network.
    pub fn load(path: &Path) -> Result<Self, Error> {
        let mut weights = Weights::new(path, read_layers(path)?);
        let mut layer = |name: &str, inputs| Dense::from_keras(&mut weights, name, inputs);
        let first = layer("dense", SMALL_MODEL_FEATURES)?;
        let second = layer("dense_1", first.bias.len())?;
        let logits = layer("dense_2", second.bias.len())?;
        if logits.bias.len() != 3 {
            return Err(weights.bad(format!("{} classes, expected 3", logits.bias.len())));
        }
        Ok(Self { hidden: [first, second], logits })
    }

    /// The probabilities of the reference, one alternate allele and two for each
    /// [`SMALL_MODEL_FEATURES`] values of `features`, which DeepVariant gives a partition's of at
    /// once: the last digits depend on what else is asked about.
    ///
    /// # Errors
    ///
    /// [`Error::InputLength`] if `features` is not a whole number of rows.
    pub fn predict(&self, features: &[f32]) -> Result<Vec<[f32; 3]>, Error> {
        let (rows, rest) = features.as_chunks::<SMALL_MODEL_FEATURES>();
        if !rest.is_empty() {
            return Err(Error::InputLength { len: features.len(), tensor_len: SMALL_MODEL_FEATURES });
        }
        let relu = |values: &mut [f32]| values.iter_mut().for_each(|x| *x = x.max(0.0));
        let [mut first, mut second, mut logits] = [&self.hidden[0], &self.hidden[1], &self.logits].map(Sum::new);
        let mut probabilities = Vec::with_capacity(rows.len());
        for batch in rows.chunks(BATCH) {
            for (i, row) in batch.iter().enumerate() {
                let [to_first, to_second, to_logits] = Order::of(i, batch.len());
                let hidden = first.of(row, to_first);
                relu(hidden);
                let hidden = second.of(hidden, to_second);
                relu(hidden);
                let logits = logits.of(hidden, to_logits);
                probabilities.push(softmax([logits[0], logits[1], logits[2]]));
            }
        }
        Ok(probabilities)
    }
}

impl Dense {
    /// The Keras layer `name`, whose kernel is `[in][out]` as here.
    fn from_keras(weights: &mut Weights, name: &str, inputs: usize) -> Result<Self, Error> {
        let kernel = format!("{name}/0");
        let (shape, weight) = weights.take(&kernel)?;
        let [found, outputs] = weights.dims(&kernel, &shape)?;
        if found != inputs {
            return Err(weights.bad(format!("{name} takes {found} values, expected {inputs}")));
        }
        Ok(Self { weight, bias: weights.take_vector(&format!("{name}/1"), outputs)? })
    }
}

/// In which order a layer adds up the products of its inputs and their weights, each fused with
/// the sum so far.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Order {
    /// One after another, on top of the bias.
    OnBias,
    /// So many inputs at a time, the sums of which are added one after another, then the bias.
    Blocks(usize),
    /// The same, but four blocks at a time: the sums of the first two and of the last two are
    /// added; for the last `apart` outputs, the last three's are added up before the first's.
    Fours { inputs: usize, apart: usize },
}

impl Order {
    /// All products one after another, then the bias.
    const PLAIN: Self = Self::Blocks(usize::MAX);

    /// The orders in the three layers, of 750, 750 and 3 outputs, for row `row` of `rows`.
    ///
    /// A single row is a product with a vector, which XLA compiles itself. Others go to Eigen: if
    /// they are few, it shares the inputs out among threads and adds up their buffers, eight
    /// values at a time and the rest one by one; otherwise it splits the inputs so that a block
    /// stays in the cache, and takes 24 rows at a time (48 in the last layer), where a single one
    /// left over is a product with a vector again.
    fn of(row: usize, rows: usize) -> [Self; 3] {
        let is_last = row + 1 == rows;
        let second = match rows {
            1 => return [Self::OnBias; 3],
            2..50 => Self::Fours { inputs: 96, apart: if is_last { rows * 750 % 8 } else { 0 } },
            _ if is_last && rows % 24 == 1 => Self::PLAIN,
            _ => Self::Blocks(256),
        };
        let last = if rows < 4 || is_last && rows % 48 == 1 { Self::PLAIN } else { Self::Blocks(376) };
        [Self::PLAIN, second, last]
    }
}

/// A layer and the sums of its last row.
struct Sum<'a> {
    layer: &'a Dense,
    /// The inputs that are not 0, and their weights: most are, and add nothing.
    products: Vec<(f32, &'a [f32])>,
    /// The sums of up to four blocks.
    blocks: [Vec<f32>; 4],
    sums: Vec<f32>,
}

impl<'a> Sum<'a> {
    fn new(layer: &'a Dense) -> Self {
        let zeros = || vec![0.0; layer.bias.len()];
        Self { layer, products: Vec::new(), blocks: std::array::from_fn(|_| zeros()), sums: zeros() }
    }

    /// What the layer makes of `row`, before what follows it.
    fn of(&mut self, row: &[f32], order: Order) -> &mut [f32] {
        let Self { layer, products, blocks, sums } = self;
        let weights = layer.weight.chunks_exact(layer.bias.len());
        let mut inputs = row.iter().copied().zip(weights);
        // Sums the next block's products on top of `sums`.
        let mut add_block = |size: usize, sums: &mut [f32]| {
            products.clear();
            products.extend(inputs.by_ref().take(size).filter(|&(input, _)| input != 0.0));
            add_products(sums, products);
        };
        match order {
            Order::OnBias => {
                sums.copy_from_slice(&layer.bias);
                add_block(usize::MAX, sums);
                return sums;
            }
            Order::Blocks(size) => {
                sums.fill(0.0);
                add_block(size, sums);
                for _ in 1..row.len().div_ceil(size) {
                    blocks[0].fill(0.0);
                    add_block(size, &mut blocks[0]);
                    add(sums, &blocks[0]);
                }
            }
            Order::Fours { inputs, apart } => {
                sums.fill(0.0);
                for _ in 0..row.len().div_ceil(4 * inputs) {
                    for block in blocks.iter_mut() {
                        block.fill(0.0);
                        add_block(inputs, block);
                    }
                    let [a, b, c, d] = blocks;
                    let apart = sums.len().saturating_sub(apart);
                    for (i, sum) in sums.iter_mut().enumerate() {
                        *sum += if i < apart { (a[i] + b[i]) + (c[i] + d[i]) } else { a[i] + ((b[i] + c[i]) + d[i]) };
                    }
                }
            }
        }
        add(sums, &layer.bias);
        sums
    }
}

/// Adds `values` to `sums`.
fn add(sums: &mut [f32], values: &[f32]) {
    sums.iter_mut().zip(values).for_each(|(sum, value)| *sum += value);
}

/// Adds each input's products with its weights to `sums`, one input after another, every product
/// fused with its sum.
#[inline(always)]
fn add_products_on(sums: &mut [f32], products: &[(f32, &[f32])]) {
    let outputs = sums.len();
    let (fours, rest) = products.as_chunks::<4>();
    for &[(a, for_a), (b, for_b), (c, for_c), (d, for_d)] in fours {
        let weights = for_a[..outputs].iter().zip(&for_b[..outputs]).zip(&for_c[..outputs]).zip(&for_d[..outputs]);
        for (sum, (((for_a, for_b), for_c), for_d)) in sums.iter_mut().zip(weights) {
            *sum = d.mul_add(*for_d, c.mul_add(*for_c, b.mul_add(*for_b, a.mul_add(*for_a, *sum))));
        }
    }
    for (input, weights) in rest {
        sums.iter_mut().zip(*weights).for_each(|(sum, weight)| *sum = input.mul_add(*weight, *sum));
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
fn add_products_avx2(sums: &mut [f32], products: &[(f32, &[f32])]) {
    add_products_on(sums, products);
}

/// [`add_products_on`], vectorized for the CPU it runs on. The result does not depend on that.
fn add_products(sums: &mut [f32], products: &[(f32, &[f32])]) {
    #[cfg(target_arch = "x86_64")]
    if is_x86_feature_detected!("avx2") && is_x86_feature_detected!("fma") {
        // SAFETY: the CPU has AVX2 and FMA.
        unsafe { add_products_avx2(sums, products) };
        return;
    }
    add_products_on(sums, products);
}

/// The softmax XLA compiles for three classes, operation by operation.
fn softmax(logits: [f32; 3]) -> [f32; 3] {
    let largest = logits.into_iter().fold(f32::NEG_INFINITY, f32::max);
    let powers = logits.map(|x| exp(x - largest));
    let sum = powers[0] + powers[2] + powers[1];
    powers.map(|power| flush(power / sum))
}

/// `x`, or 0 if it is too small for a normal float: XLA's threads run with such values off.
fn flush(x: f32) -> f32 {
    if x.is_subnormal() { 0.0 } else { x }
}

/// XLA's `exp`: Cephes' polynomial, with fused products.
fn exp(x: f32) -> f32 {
    const LN_2_HIGH: f32 = 0.693_359_4;
    const LN_2_LOW: f32 = -2.121_944_4e-4;
    const COEFFICIENTS: [f32; 5] = [1.398_199_9e-3, 8.333_452e-3, 4.166_579_6e-2, 1.666_666_6e-1, 0.5];
    let x = x.clamp(-87.8, 88.8);
    let n = x.mul_add(std::f32::consts::LOG2_E, 0.5).floor().clamp(-127.0, 127.0);
    let rest = n.mul_add(-LN_2_LOW, n.mul_add(-LN_2_HIGH, x));
    let polynomial = COEFFICIENTS.iter().fold(1.987_569_1e-4, |sum: f32, &next| sum.mul_add(rest, next));
    let power = polynomial.mul_add(rest * rest, rest) + 1.0;
    // `2^n`: `n + 127` is the exponent of a float, or 0.
    flush(power * f32::from_bits(((n as i32 + 127) as u32) << 23))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `n` integers, as if at random.
    fn scatter(n: usize, seed: u32) -> impl Iterator<Item = u32> {
        (0..n as u32).map(move |i| {
            let x = (i + (seed << 24)).wrapping_mul(2_654_435_761);
            let x = (x ^ x >> 15).wrapping_mul(2_246_822_519);
            x ^ x >> 13
        })
    }

    /// The layer number `i` of the synthetic model in `tools/oracle_small_model.py`.
    fn layer(i: u32, inputs: usize, outputs: usize, scale: f64) -> Dense {
        let centred = |n, seed| {
            let centred = |x| ((f64::from(x) / 2_147_483_648.0 - 1.0) * scale) as f32;
            scatter(n, seed).map(centred).collect()
        };
        Dense { weight: centred(inputs * outputs, i), bias: centred(outputs, i + 10) }
    }

    #[test]
    fn gives_the_bits_jax_gives() {
        let hidden = [layer(0, SMALL_MODEL_FEATURES, 750, 0.01), layer(1, 750, 750, 0.1)];
        let model = SmallModel { hidden, logits: layer(2, 750, 3, 0.1) };
        let features: Vec<f32> = scatter(BATCH * SMALL_MODEL_FEATURES, 20)
            .map(|x| if x % 3 == 0 { (x % 101) as f32 } else { 0.0 })
            .collect();
        let jax = include_bytes!("../../tests/data/jax_small_model.f32").as_chunks::<4>().0;
        let mut jax = jax.as_chunks::<3>().0.iter().map(|row| row.map(u32::from_le_bytes));
        for rows in [1, 2, 5, 6, 48, 49, 50, 73, 97, 128] {
            let probabilities = model.predict(&features[..rows * SMALL_MODEL_FEATURES]).expect("whole rows");
            assert_eq!(probabilities.len(), rows);
            for (i, row) in probabilities.iter().enumerate() {
                assert_eq!(Some(row.map(f32::to_bits)), jax.next(), "row {i} of {rows}: {row:?}");
            }
        }
        assert_eq!(jax.next(), None);
    }

    #[test]
    fn takes_whole_rows_only() {
        let hidden = [layer(0, SMALL_MODEL_FEATURES, 4, 1.0), layer(1, 4, 4, 1.0)];
        let model = SmallModel { hidden, logits: layer(2, 4, 3, 1.0) };
        assert!(model.predict(&[]).expect("no rows").is_empty());
        assert!(model.predict(&[0.0; SMALL_MODEL_FEATURES + 1]).is_err());
    }

    #[test]
    fn exp_is_close_and_has_no_subnormals() {
        for i in -8700..=8800 {
            let x = i as f32 / 100.0;
            let want = f64::from(x).exp();
            assert!((f64::from(exp(x)) - want).abs() <= want * 2e-7, "exp({x}) = {}", exp(x));
        }
        assert_eq!((exp(0.0), exp(-87.7), exp(f32::NEG_INFINITY)), (1.0, 0.0, 0.0));
    }
}
