//! DeepVariant's small model: the network that settles the clear candidates from what the reads
//! add up to, without an image of them.

use std::path::Path;

use super::{Dense, Weights, softmax};
use crate::Error;
use crate::keras::read_layers;

/// Values the small model sees of a candidate.
pub const SMALL_MODEL_FEATURES: usize = 106;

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
    /// [`SMALL_MODEL_FEATURES`] values of `features`.
    ///
    /// # Errors
    ///
    /// [`Error::InputLength`] if `features` is not a whole number of rows.
    pub fn predict(&self, features: &[f32]) -> Result<Vec<[f32; 3]>, Error> {
        let (rows, rest) = features.as_chunks::<SMALL_MODEL_FEATURES>();
        if !rest.is_empty() {
            return Err(Error::InputLength { len: features.len(), tensor_len: SMALL_MODEL_FEATURES });
        }
        let relu = |x: f32| x.max(0.0);
        let mut probabilities = Vec::with_capacity(rows.len());
        // Few enough rows at a time for the layers' outputs to stay in the cache.
        for rows in rows.chunks(128) {
            let hidden = self.hidden[0].forward(rows.as_flattened(), rows.len(), relu);
            let hidden = self.hidden[1].forward(&hidden, rows.len(), relu);
            let mut logits = self.logits.forward(&hidden, rows.len(), |x| x);
            for row in logits.as_chunks_mut::<3>().0 {
                softmax(row);
                probabilities.push(*row);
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
