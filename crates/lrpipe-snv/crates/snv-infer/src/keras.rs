//! Reader for the weights in a Keras model file (`model.keras`): a zip archive that holds them in
//! an HDF5 file.
//!
//! Only what Keras writes is understood: groups as symbol tables, and datasets stored in one piece
//! as `float32`. Anything else is an error rather than a guess.

use std::path::Path;

use crate::Error;
use crate::checkpoint::{CheckpointTensor, TensorValues};
use crate::zip::{Zip, le_u16, le_u32, le_u64, to_usize};

/// The member that holds the weights.
const WEIGHTS: &str = "model.weights.h5";

/// The weights of a model's layers, named `<layer>/<number>`.
///
/// # Errors
///
/// If the file is not a Keras model whose weights are `float32`.
pub(crate) fn read_layers(path: &Path) -> Result<Vec<(String, CheckpointTensor)>, Error> {
    let bad = |what: String| Error::Checkpoint { path: path.to_owned(), what };
    let data = std::fs::read(path).map_err(|e| bad(e.to_string()))?;
    let read = || {
        let file = Zip::parse(&data)?.get(WEIGHTS).map_err(|what| format!("{WEIGHTS}: {what}"))?;
        let file = Hdf5::parse(&file)?;
        let mut tensors = Vec::new();
        for (name, layer) in file.group(file.member(file.root()?, "layers")?)? {
            for (number, weights) in file.group(file.member(layer, "vars")?)? {
                let tensor = file.dataset(weights).map_err(|what| format!("{name}/{number}: {what}"))?;
                tensors.push((format!("{name}/{number}"), tensor));
            }
        }
        Ok(tensors)
    };
    read().map_err(bad)
}

/// An HDF5 file, as its first format has it.
struct Hdf5<'a> {
    data: &'a [u8],
}

/// Messages of an object's header.
const DATASPACE: usize = 0x01;
const DATATYPE: usize = 0x03;
const LAYOUT: usize = 0x08;
const CONTINUATION: usize = 0x10;
const SYMBOL_TABLE: usize = 0x11;

impl<'a> Hdf5<'a> {
    fn parse(data: &'a [u8]) -> Result<Self, String> {
        if data.get(..8) != Some(b"\x89HDF\r\n\x1a\n") {
            return Err("not an HDF5 file".into());
        }
        // The superblock's version, the bytes of an offset and of a length, and where offsets
        // count from.
        if data.get(8) != Some(&0) || data.get(13..15) != Some(&[8, 8]) || le_u64(data, 24)? != 0 {
            return Err("an HDF5 file of a newer format".into());
        }
        Ok(Self { data })
    }

    /// Where the header of the root group is.
    fn root(&self) -> Result<usize, String> {
        self.address(64)
    }

    fn address(&self, at: usize) -> Result<usize, String> {
        to_usize(le_u64(self.data, at)?)
    }

    fn expect(&self, at: usize, signature: &[u8]) -> Result<(), String> {
        if self.data.get(at..at + signature.len()) == Some(signature) {
            return Ok(());
        }
        Err(format!("no {} at byte {at} of the HDF5 file", String::from_utf8_lossy(signature)))
    }

    /// The kinds of the messages in the header at `at`, and where they are.
    fn messages(&self, at: usize) -> Result<Vec<(usize, usize)>, String> {
        self.expect(at, &[1])?;
        let mut messages = Vec::with_capacity(le_u16(self.data, at + 2)?);
        let mut blocks = vec![(at + 16, to_usize(le_u32(self.data, at + 8)?)?)];
        while let Some((mut at, len)) = blocks.pop() {
            let end = at + len;
            while at + 8 <= end {
                let (kind, len, body) = (le_u16(self.data, at)?, le_u16(self.data, at + 2)?, at + 8);
                if kind == CONTINUATION {
                    blocks.push((self.address(body)?, self.address(body + 8)?));
                } else {
                    messages.push((kind, body));
                }
                at = body + len;
            }
        }
        Ok(messages)
    }

    fn message(&self, at: usize, kind: usize) -> Result<usize, String> {
        let messages = self.messages(at)?;
        let found = messages.iter().find(|message| message.0 == kind);
        found.map(|message| message.1).ok_or_else(|| format!("no message {kind:#x} in the header at byte {at}"))
    }

    /// The names of what the group whose header is at `at` holds, and where the headers of those are.
    fn group(&self, at: usize) -> Result<Vec<(String, usize)>, String> {
        let table = self.message(at, SYMBOL_TABLE)?;
        let heap = self.address(table + 8)?;
        self.expect(heap, b"HEAP")?;
        let names = self.address(heap + 24)?;
        let mut members = Vec::new();
        let mut nodes = vec![self.address(table)?];
        while let Some(node) = nodes.pop() {
            self.expect(node, b"TREE")?;
            let is_leaf = self.data[node + 5] == 0;
            for i in 0..le_u16(self.data, node + 6)? {
                let child = self.address(node + 32 + 16 * i)?;
                if !is_leaf {
                    nodes.push(child);
                    continue;
                }
                self.expect(child, b"SNOD")?;
                for entry in (0..le_u16(self.data, child + 6)?).map(|i| child + 8 + 40 * i) {
                    let name = self.data.get(names + self.address(entry)?..).ok_or("truncated file")?;
                    let name = name.split(|&byte| byte == 0).next().unwrap_or_default();
                    members.push((String::from_utf8_lossy(name).into_owned(), self.address(entry + 8)?));
                }
            }
        }
        Ok(members)
    }

    /// Where the header of the member `name` of the group whose header is at `at` is.
    fn member(&self, at: usize, name: &str) -> Result<usize, String> {
        let members = self.group(at)?;
        members.iter().find(|member| member.0 == name).map(|member| member.1).ok_or_else(|| format!("no group {name}"))
    }

    /// The dataset whose header is at `at`.
    fn dataset(&self, at: usize) -> Result<CheckpointTensor, String> {
        let space = self.message(at, DATASPACE)?;
        self.expect(space, &[1])?;
        let dimensions = usize::from(self.data[space + 1]);
        let shape = (0..dimensions).map(|i| self.address(space + 8 + 8 * i)).collect::<Result<Vec<_>, _>>()?;

        // Version 1 of the message, floating-point, little-endian, of four bytes.
        let kind = self.message(at, DATATYPE)?;
        if self.data[kind] != 0x11 || self.data[kind + 1] & 1 != 0 || le_u32(self.data, kind + 4)? != 4 {
            return Err("not little-endian float32".into());
        }
        // Version 3 of the message, in one piece.
        let layout = self.message(at, LAYOUT)?;
        self.expect(layout, &[3, 1]).map_err(|_| "not stored in one piece")?;
        let (start, len) = (self.address(layout + 2)?, self.address(layout + 10)?);
        if len != 4 * shape.iter().product::<usize>() {
            return Err(format!("{len} bytes for shape {shape:?}"));
        }
        let values = self.data.get(start..start + len).ok_or("truncated file")?;
        let values = values.as_chunks().0.iter().map(|&bytes| f32::from_le_bytes(bytes)).collect();
        Ok(CheckpointTensor { shape, values: TensorValues::F32(values) })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn what_is_no_keras_model_is_an_error() {
        let error = |path: &str| read_layers(Path::new(path)).unwrap_err().to_string();
        assert!(error("tests/data/two_members.zip").contains("model.weights.h5: missing from the archive"));
        assert!(error("Cargo.toml").contains("not a zip archive"));
        assert_eq!(Hdf5::parse(b"\x89HDF").map(|_| ()), Err("not an HDF5 file".into()));
    }
}
