//! DeepVariant's main network, an InceptionV3 that looks at pileup images, as its model file has
//! it: every backend runs it from here.

use std::path::Path;

use crate::Error;
use crate::cpu::{Dense, Weights};
use crate::saved_model::read_variables;

/// Rows, columns and channels of the images that DeepVariant's PacBio model looks at.
pub const IMAGE_SHAPE: [usize; 3] = [100, 147, 10];

/// Bytes in one of those images.
pub const IMAGE_LEN: usize = IMAGE_SHAPE[0] * IMAGE_SHAPE[1] * IMAGE_SHAPE[2];

/// The probabilities of the reference, one alternate allele and two.
pub(crate) const CLASSES: usize = 3;

/// Keras's `epsilon` in every batch norm.
const EPSILON: f32 = 1e-3;

/// The convolutions, by number, whose kernel stays inside its input (the rest have zeros around
/// it, so that the output is as large), and those that move two positions at a time.
const INSIDE: [usize; 8] = [0, 1, 3, 4, 26, 29, 71, 75];
const STRIDED: [usize; 5] = [0, 26, 29, 71, 75];

/// A weight this small has no part in a result: the values it multiplies would have to pass 1e12,
/// and a batch norm keeps them near 1. Training leaves whole channels of such weights.
const NEGLIGIBLE: f32 = 1e-20;

/// Convolutions in the two halves of the stem, each before a max pool.
const STEM: [usize; 2] = [3, 2];

/// What a branch does with its input before the convolutions: 3x3 pools, the average one at every
/// position and the largest one inside the input at every second.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Pooling {
    None,
    Average,
    Largest,
}

/// The branches of a block: the pooling, how many convolutions follow one another, and how many
/// then share the output of those.
type Shape = &'static [(Pooling, usize, usize)];

/// The blocks `mixed0` to `mixed10`, whose convolutions are numbered in this order.
const BLOCKS: [Shape; 11] = {
    use Pooling::{Average, Largest, None};
    const WIDE: Shape = &[(None, 0, 1), (None, 1, 1), (None, 2, 1), (Average, 0, 1)];
    const FACTORED: Shape = &[(None, 0, 1), (None, 2, 1), (None, 4, 1), (Average, 0, 1)];
    const SPLIT: Shape = &[(None, 0, 1), (None, 1, 2), (None, 2, 2), (Average, 0, 1)];
    const SMALLER: [Shape; 2] =
        [&[(None, 0, 1), (None, 2, 1), (Largest, 0, 0)], &[(None, 1, 1), (None, 3, 1), (Largest, 0, 0)]];
    [WIDE, WIDE, WIDE, SMALLER[0], FACTORED, FACTORED, FACTORED, FACTORED, SMALLER[1], SPLIT, SPLIT]
};

/// The network, with its convolutions as `C`.
#[derive(Debug)]
pub(crate) struct Network<C> {
    /// Convolutions one after another, in two halves with a max pool after each.
    pub(crate) stem: [Vec<C>; 2],
    pub(crate) blocks: Vec<Vec<Branch<C>>>,
    /// From the mean over the last block's positions to the classes, before the softmax.
    pub(crate) classes: Dense,
}

/// One of the paths through a block. Their outputs are joined channel by channel.
#[derive(Debug)]
pub(crate) struct Branch<C> {
    pub(crate) pooling: Pooling,
    /// Convolutions one after another.
    pub(crate) chain: Vec<C>,
    /// The last ones, which share the output of those.
    pub(crate) ends: Vec<C>,
}

/// A convolution without a bias, and the batch norm after it. A ReLU follows both.
#[derive(Debug)]
pub(crate) struct Layer {
    /// Rows and columns of the kernel.
    pub(crate) kernel: [usize; 2],
    pub(crate) inputs: usize,
    pub(crate) outputs: usize,
    pub(crate) stride: usize,
    /// Rows of zeros above and below the input, and columns of them left and right.
    pub(crate) padding: [usize; 2],
    /// `[row][column][input][output]`.
    pub(crate) weight: Vec<f32>,
    /// What the batch norm multiplies each output by, and what it adds then.
    pub(crate) scale: Vec<f32>,
    pub(crate) bias: Vec<f32>,
}

impl Network<Layer> {
    /// Loads the network from its SavedModel, the directory `path`, without the channels that are
    /// always 0.
    ///
    /// # Errors
    ///
    /// If the directory cannot be read or does not hold this network.
    pub(crate) fn load(path: &Path) -> Result<Self, Error> {
        let mut weights = Weights::new(path, read_variables(path)?);
        let mut network = Self::from_weights(&mut weights)?;
        if !network.drop_dead_channels() {
            return Err(weights.bad("a block of the network is always 0".to_owned()));
        }
        Ok(network)
    }

    /// Takes out the channels whose weights are negligible and whose bias is negative, which the
    /// ReLU makes 0 whatever the image: the sums that leaves are the same without their zeros.
    /// Returns whether every block still has a channel.
    fn drop_dead_channels(&mut self) -> bool {
        // The channels that are left of the maps so far, and how many there were.
        let (mut live, mut channels): (Vec<_>, _) = ((0..IMAGE_SHAPE[2]).collect(), IMAGE_SHAPE[2]);
        for layer in self.stem.iter_mut().flatten() {
            channels = layer.outputs;
            live = layer.drop_dead_channels(&live, 1);
        }
        for block in &mut self.blocks {
            let (mut joined, mut at) = (Vec::new(), 0);
            block.retain_mut(|branch| {
                if branch.ends.is_empty() {
                    joined.extend(live.iter().map(|channel| at + channel));
                    at += channels;
                    return true;
                }
                let mut inside = live.clone();
                for layer in &mut branch.chain {
                    inside = layer.drop_dead_channels(&inside, 1);
                }
                branch.ends.retain_mut(|layer| {
                    let outputs = layer.outputs;
                    joined.extend(layer.drop_dead_channels(&inside, 0).iter().map(|channel| at + channel));
                    at += outputs;
                    layer.outputs > 0
                });
                !branch.ends.is_empty()
            });
            (live, channels) = (joined, at);
        }
        let rows = self.classes.weight.as_chunks::<CLASSES>().0;
        self.classes.weight = live.iter().flat_map(|&channel| rows[channel]).collect();
        !live.is_empty()
    }

    pub(crate) fn from_weights(weights: &mut Weights) -> Result<Self, Error> {
        let mut channels = IMAGE_SHAPE[2];
        let mut numbers = 0..;
        let mut layer = |inputs| Layer::from_weights(weights, numbers.next().expect("no end"), inputs);
        let mut chain = |len, inputs: &mut usize| {
            let layers = (0..len).map(|_| {
                let next = layer(*inputs)?;
                *inputs = next.outputs;
                Ok(next)
            });
            layers.collect::<Result<Vec<_>, Error>>()
        };
        let stem = [chain(STEM[0], &mut channels)?, chain(STEM[1], &mut channels)?];
        let mut blocks = Vec::with_capacity(BLOCKS.len());
        for shape in BLOCKS {
            let mut joined = 0;
            let mut branches = Vec::with_capacity(shape.len());
            for &(pooling, len, sharing) in shape {
                let mut inputs = channels;
                let branch = Branch {
                    pooling,
                    chain: chain(len, &mut inputs)?,
                    ends: (0..sharing)
                        .map(|_| Ok(chain(1, &mut inputs.clone())?.remove(0)))
                        .collect::<Result<_, Error>>()?,
                };
                joined += branch.outputs(channels);
                branches.push(branch);
            }
            blocks.push(branches);
            channels = joined;
        }
        let (shape, weight) = weights.take("classification/kernel")?;
        if shape != [channels, CLASSES] {
            return Err(weights.bad(format!("the classes' weights have shape {shape:?}, expected [{channels}, 3]")));
        }
        let classes = Dense { weight, bias: weights.take_vector("classification/bias", CLASSES)? };
        Ok(Self { stem, blocks, classes })
    }
}

impl<C> Network<C> {
    /// The same network with its convolutions as `make` makes them.
    pub(crate) fn map<D, E>(self, mut make: impl FnMut(C) -> Result<D, E>) -> Result<Network<D>, E> {
        let mut all = |layers: Vec<C>| layers.into_iter().map(&mut make).collect::<Result<Vec<_>, _>>();
        let [first, second] = self.stem;
        let stem = [all(first)?, all(second)?];
        let mut branch = |b: Branch<C>| Ok(Branch { pooling: b.pooling, chain: all(b.chain)?, ends: all(b.ends)? });
        let mut blocks = Vec::with_capacity(self.blocks.len());
        for block in self.blocks {
            blocks.push(block.into_iter().map(&mut branch).collect::<Result<_, _>>()?);
        }
        Ok(Network { stem, blocks, classes: self.classes })
    }
}

/// A convolution, as far as the shape of what comes out of it goes.
pub(crate) trait Outputs {
    fn outputs(&self) -> usize;
}

impl Outputs for Layer {
    fn outputs(&self) -> usize {
        self.outputs
    }
}

impl<C: Outputs> Branch<C> {
    /// The channels of the branch's output, if its input has `inputs`.
    pub(crate) fn outputs(&self, inputs: usize) -> usize {
        // A branch without convolutions only pools.
        if self.ends.is_empty() { inputs } else { self.ends.iter().map(Outputs::outputs).sum() }
    }
}

impl Layer {
    /// Takes out the outputs that are always 0, unless that leaves fewer than `least`, and the
    /// inputs that are not in `inputs`. Returns the numbers of the outputs that are left.
    fn drop_dead_channels(&mut self, inputs: &[usize], least: usize) -> Vec<usize> {
        let taps = self.weight.chunks_exact(self.inputs * self.outputs);
        let rows: Vec<&[f32]> =
            taps.flat_map(|tap| inputs.iter().map(|&input| &tap[input * self.outputs..][..self.outputs])).collect();
        let mut alive: Vec<bool> = self.bias.iter().map(|&bias| bias >= 0.0).collect();
        for row in &rows {
            alive.iter_mut().zip(*row).for_each(|(alive, weight)| *alive |= weight.abs() >= NEGLIGIBLE);
        }
        let mut left: Vec<usize> = (0..self.outputs).filter(|&output| alive[output]).collect();
        if left.len() < least {
            left = (0..least).collect();
        }
        let of_left = |values: &[f32]| left.iter().map(|&output| values[output]).collect::<Vec<_>>();
        self.weight = rows.iter().flat_map(|row| of_left(row)).collect();
        (self.scale, self.bias) = (of_left(&self.scale), of_left(&self.bias));
        (self.inputs, self.outputs) = (inputs.len(), left.len());
        left
    }

    /// Convolution `number` and its batch norm, for `inputs` channels.
    fn from_weights(weights: &mut Weights, number: usize, inputs: usize) -> Result<Self, Error> {
        let suffix = if number == 0 { String::new() } else { format!("_{number}") };
        let name = format!("conv2d{suffix}/kernel");
        let (shape, weight) = weights.take(&name)?;
        let [height, width, found, outputs] = weights.dims(&name, &shape)?;
        if found != inputs {
            return Err(weights.bad(format!("{name} takes {found} channels, expected {inputs}")));
        }
        let mut norm = |kind: &str| weights.take_vector(&format!("batch_normalization{suffix}/{kind}"), outputs);
        let (beta, mean, variance) = (norm("beta")?, norm("moving_mean")?, norm("moving_variance")?);
        let scale: Vec<f32> = variance.iter().map(|v| 1.0 / (v + EPSILON).sqrt()).collect();
        let bias = beta.iter().zip(&mean).zip(&scale).map(|((beta, mean), scale)| beta - mean * scale).collect();
        let padding = if INSIDE.contains(&number) { [0, 0] } else { [(height - 1) / 2, (width - 1) / 2] };
        let stride = if STRIDED.contains(&number) { 2 } else { 1 };
        Ok(Self { kernel: [height, width], inputs, outputs, stride, padding, weight, scale, bias })
    }
}
