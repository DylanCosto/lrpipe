//! Reader for the weights in a TensorFlow SavedModel: a table (`variables.index`) that says where
//! in one data file each variable is.
//!
//! Only what TensorFlow writes for a model like DeepVariant's is understood: one data file, and
//! `float32` weights. Anything else is an error rather than a guess, and every checksum is checked.

use std::collections::HashMap;
use std::path::Path;

use crate::Error;
use crate::checkpoint::{CheckpointTensor, TensorValues};
use crate::zip::{le_u32, le_u64, to_usize};

const INDEX: &str = "variables/variables.index";
const DATA: &str = "variables/variables.data-00000-of-00001";

/// The files of its directory that a SavedModel's weights are read from.
pub const IMAGE_MODEL_FILES: [&str; 2] = [INDEX, DATA];

/// The entry that holds what each variable is called.
const OBJECT_GRAPH: &[u8] = b"_CHECKPOINTABLE_OBJECT_GRAPH";

/// `DataType`'s `DT_FLOAT` and `DT_STRING`.
const FLOAT: u64 = 1;
const STRING: u64 = 7;

/// The `float32` variables of the model in directory `path`, by the names of their layers
/// (`conv2d_1/kernel`).
///
/// # Errors
///
/// If the directory does not hold such a model, or a checksum does not match.
pub(crate) fn read_variables(path: &Path) -> Result<Vec<(String, CheckpointTensor)>, Error> {
    let read = |name: &str| {
        let path = path.join(name);
        std::fs::read(&path).map_err(|e| Error::Checkpoint { path, what: e.to_string() })
    };
    let (index, data) = (read(INDEX)?, read(DATA)?);
    variables(&index, &data).map_err(|what| Error::Checkpoint { path: path.to_owned(), what })
}

fn variables(index: &[u8], data: &[u8]) -> Result<Vec<(String, CheckpointTensor)>, String> {
    let entries: HashMap<_, _> = table(index)?.into_iter().collect();
    // The first entry, without a key, says how many files there are and their byte order.
    let header = entries.get(&[][..]).ok_or("no header in the index")?;
    if number(header, 1)? != 1 || number(header, 2)? != 0 {
        return Err("not one little-endian data file".into());
    }
    let graph = Entry::parse(entries.get(OBJECT_GRAPH).ok_or("no object graph")?)?.string(data)?;
    let mut variables = Vec::new();
    // Its nodes (1) hold attributes (2): a variable's name (2) and its key in the index (3).
    for node in messages(graph, 1)? {
        for attribute in messages(node, 2)? {
            let text = |number| Ok::<_, String>(messages(attribute, number)?.first().copied().unwrap_or_default());
            let (name, key) = (String::from_utf8_lossy(text(2)?).into_owned(), text(3)?);
            let Some(entry) = entries.get(key) else { continue };
            let entry = Entry::parse(entry)?;
            if entry.kind != FLOAT || name.is_empty() {
                continue;
            }
            let values = entry.floats(data).map_err(|what| format!("{name}: {what}"))?;
            variables.push((name, CheckpointTensor { shape: entry.shape, values: TensorValues::F32(values) }));
        }
    }
    Ok(variables)
}

/// Where a tensor is (`BundleEntryProto`).
struct Entry {
    kind: u64,
    shape: Vec<usize>,
    start: usize,
    len: usize,
    checksum: u32,
}

impl Entry {
    fn parse(message: &[u8]) -> Result<Self, String> {
        let mut shape = Vec::new();
        for dimensions in messages(message, 2)? {
            for dimension in messages(dimensions, 2)? {
                shape.push(to_usize(number(dimension, 1)?)?);
            }
        }
        Ok(Self {
            kind: number(message, 1)?,
            shape,
            start: to_usize(number(message, 4)?)?,
            len: to_usize(number(message, 5)?)?,
            checksum: number(message, 6)? as u32,
        })
    }

    /// Its bytes in the data file.
    fn bytes<'a>(&self, data: &'a [u8]) -> Result<&'a [u8], String> {
        let bytes = self.start.checked_add(self.len).and_then(|end| data.get(self.start..end));
        bytes.ok_or_else(|| "the data file is too short".into())
    }

    fn check(&self, parts: &[&[u8]]) -> Result<(), String> {
        if masked_crc32c(parts) == self.checksum { Ok(()) } else { Err("the checksum does not match".into()) }
    }

    /// The values of a `float32` tensor.
    fn floats(&self, data: &[u8]) -> Result<Vec<f32>, String> {
        let bytes = self.bytes(data)?;
        self.check(&[bytes])?;
        if bytes.len() != 4 * self.shape.iter().product::<usize>() {
            return Err(format!("{} bytes for shape {:?}", bytes.len(), self.shape));
        }
        Ok(bytes.as_chunks().0.iter().map(|&bytes| f32::from_le_bytes(bytes)).collect())
    }

    /// The value of a tensor that is one string: its bytes follow its length and a checksum of that.
    fn string<'a>(&self, data: &'a [u8]) -> Result<&'a [u8], String> {
        let mut rest = self.bytes(data)?;
        let len = varint(&mut rest)?;
        let text = rest.get(4..).filter(|text| self.kind == STRING && text.len() as u64 == len);
        let text = text.ok_or("the object graph is not one string")?;
        // The checksum takes the length as a number of fixed size.
        self.check(&[&(len as u32).to_le_bytes(), rest])?;
        Ok(text)
    }
}

/// Keys and values of a table, in the order of the keys.
type Entries = Vec<(Vec<u8>, Vec<u8>)>;

/// The entries of a table, a file of sorted blocks (LevelDB's format).
fn table(data: &[u8]) -> Result<Entries, String> {
    const FOOTER: usize = 48;
    const MAGIC: u64 = 0xdb47_7524_8b80_fb57;
    let footer = data.len().checked_sub(FOOTER).ok_or("the index is too short")?;
    if le_u64(data, footer + FOOTER - 8)? != MAGIC {
        return Err("the index is not a table".into());
    }
    // It says where the block about the table is, then the block that lists the others.
    let mut handles = &data[footer..];
    let _about = (varint(&mut handles)?, varint(&mut handles)?);
    let mut entries = Vec::new();
    for (_, handle) in block(data, &mut handles)? {
        entries.extend(block(data, &mut handle.as_slice())?);
    }
    Ok(entries)
}

/// The entries of the block at `handle`: its offset and length.
fn block(data: &[u8], handle: &mut &[u8]) -> Result<Entries, String> {
    const TRUNCATED: &str = "the index is truncated";
    let (start, len) = (to_usize(varint(handle)?)?, to_usize(varint(handle)?)?);
    let stored = start.checked_add(len).and_then(|end| data.get(start..end)).ok_or(TRUNCATED)?;
    // Its compression and a checksum follow.
    let compression = *data.get(start + len).ok_or(TRUNCATED)?;
    if u64::from(masked_crc32c(&[stored, &[compression]])) != le_u32(data, start + len + 1)? {
        return Err("the checksum of the index does not match".into());
    }
    let block = match compression {
        0 => stored.to_vec(),
        1 => snappy(stored).ok_or("the index is not compressed as Snappy does")?,
        _ => return Err(format!("the index is compressed in an unknown way ({compression})")),
    };
    // At its end, places where keys are whole, and how many of those there are.
    let count = to_usize(le_u32(&block, block.len().checked_sub(4).ok_or(TRUNCATED)?)?)?;
    let end = block.len().checked_sub(4 * (count + 1)).ok_or(TRUNCATED)?;
    let mut rest = &block[..end];
    let (mut entries, mut key) = (Vec::new(), Vec::new());
    while !rest.is_empty() {
        let mut len = || to_usize(varint(&mut rest)?);
        let (shared, own, value) = (len()?, len()?, len()?);
        let (suffix, after) = rest.split_at_checked(own).ok_or(TRUNCATED)?;
        let (value, after) = after.split_at_checked(value).ok_or(TRUNCATED)?;
        key.truncate(shared);
        key.extend_from_slice(suffix);
        entries.push((key.clone(), value.to_vec()));
        rest = after;
    }
    Ok(entries)
}

/// What `data`, a block that Snappy compressed, holds; `None` if it is no such block.
fn snappy(mut data: &[u8]) -> Option<Vec<u8>> {
    let len = usize::try_from(varint(&mut data).ok()?).ok()?;
    let mut out = Vec::new();
    while let Some((&tag, rest)) = data.split_first() {
        data = rest;
        let mut number = |bytes: usize| {
            let (number, rest) = data.split_at_checked(bytes)?;
            data = rest;
            Some(number.iter().rev().fold(0, |number, &byte| number << 8 | usize::from(byte)))
        };
        let high = usize::from(tag >> 2);
        // Bytes as they are, or a copy of some that were written before.
        let (len, back) = match tag & 3 {
            0 => {
                let len = if high < 60 { high } else { number(high - 59)? };
                let (literal, rest) = data.split_at_checked(len + 1)?;
                out.extend_from_slice(literal);
                data = rest;
                continue;
            }
            1 => (4 + (high & 7), (high >> 3) << 8 | number(1)?),
            2 => (1 + high, number(2)?),
            _ => (1 + high, number(4)?),
        };
        let start = out.len().checked_sub(back).filter(|_| back > 0)?;
        // A copy may reach into itself.
        for i in start..start + len {
            out.push(out[i]);
        }
    }
    (out.len() == len).then_some(out)
}

/// Takes a number off the front of `data`: seven bits a byte, the lowest first.
fn varint(data: &mut &[u8]) -> Result<u64, String> {
    let mut number = 0;
    for shift in (0..64).step_by(7) {
        let (&byte, rest) = data.split_first().ok_or("a number is truncated")?;
        *data = rest;
        number |= u64::from(byte & 0x7f) << shift;
        if byte < 0x80 {
            return Ok(number);
        }
    }
    Err("a number is too long".into())
}

/// A value in a protocol buffer message.
#[derive(Clone, Copy)]
enum Value<'a> {
    Number(u64),
    Bytes(&'a [u8]),
}

/// The numbers of the fields in `message`, and their values.
fn fields(mut message: &[u8]) -> Result<Vec<(u64, Value<'_>)>, String> {
    let mut fields = Vec::new();
    while !message.is_empty() {
        let tag = varint(&mut message)?;
        let len = match tag & 7 {
            0 => 0,
            1 => 8,
            2 => to_usize(varint(&mut message)?)?,
            5 => 4,
            kind => return Err(format!("a field of unknown kind {kind}")),
        };
        let (bytes, rest) = message.split_at_checked(len).ok_or("a field is truncated")?;
        message = rest;
        let value = match tag & 7 {
            0 => Value::Number(varint(&mut message)?),
            2 => Value::Bytes(bytes),
            _ => Value::Number(bytes.iter().rev().fold(0, |number, &byte| number << 8 | u64::from(byte))),
        };
        fields.push((tag >> 3, value));
    }
    Ok(fields)
}

/// The last number in field `number` of `message`; 0 without one, as the format has it.
fn number(message: &[u8], number: u64) -> Result<u64, String> {
    let mut values = fields(message)?.into_iter().rev().filter_map(|field| match field {
        (n, Value::Number(value)) if n == number => Some(value),
        _ => None,
    });
    Ok(values.next().unwrap_or(0))
}

/// The messages or strings in field `number` of `message`.
fn messages(message: &[u8], number: u64) -> Result<Vec<&[u8]>, String> {
    let values = fields(message)?.into_iter().filter_map(|field| match field {
        (n, Value::Bytes(value)) if n == number => Some(value),
        _ => None,
    });
    Ok(values.collect())
}

/// The checksum of each byte followed by none to seven zero bytes.
static CRC32C: [[u32; 256]; 8] = {
    let mut tables = [[0; 256]; 8];
    let mut byte = 0;
    while byte < 256 {
        let mut crc = byte as u32;
        let mut bit = 0;
        while bit < 8 {
            crc = (crc >> 1) ^ (0x82f6_3b78 * (crc & 1));
            bit += 1;
        }
        let mut zeros = 0;
        while zeros < 8 {
            tables[zeros][byte] = crc;
            let mut bit = 0;
            while bit < 8 {
                crc = (crc >> 1) ^ (0x82f6_3b78 * (crc & 1));
                bit += 1;
            }
            zeros += 1;
        }
        byte += 1;
    }
    tables
};

/// The CRC-32C of `parts` one after another, as TensorFlow stores it: rotated, plus a constant.
fn masked_crc32c(parts: &[&[u8]]) -> u32 {
    let mut crc = !0;
    for part in parts {
        let (words, rest) = part.as_chunks::<8>();
        for word in words {
            let word = u64::from_le_bytes(*word) ^ u64::from(crc);
            crc = CRC32C
                .iter()
                .rev()
                .enumerate()
                .fold(0, |crc, (i, table)| crc ^ table[(word >> (8 * i)) as usize & 0xff]);
        }
        for &byte in rest {
            crc = (crc >> 8) ^ CRC32C[0][((crc ^ u32::from(byte)) & 0xff) as usize];
        }
    }
    (!crc).rotate_right(15).wrapping_add(0xa282_ead8)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crc32c_as_published() {
        // RFC 3720, B.4: 32 bytes of zeros, of ones, and 0 to 31.
        let masked = |crc: u32| crc.rotate_right(15).wrapping_add(0xa282_ead8);
        assert_eq!(masked_crc32c(&[&[0; 32]]), masked(0x8a91_36aa));
        assert_eq!(masked_crc32c(&[&[0xff; 32]]), masked(0x62a8_ab43));
        let counting: Vec<u8> = (0..32).collect();
        assert_eq!(masked_crc32c(&[&counting]), masked(0x46dd_794e));
        assert_eq!(masked_crc32c(&[&counting[..5], &counting[5..]]), masked(0x46dd_794e));
    }

    #[test]
    fn snappy_literals_and_copies() {
        // "abcd", four bytes from four back, then six from one back: a copy that reaches into itself.
        let block = [14, 3 << 2, b'a', b'b', b'c', b'd', 1, 4, 5 << 2 | 2, 1, 0];
        assert_eq!(snappy(&block).as_deref(), Some(&b"abcdabcddddddd"[..]));
        assert_eq!(snappy(&block[..6]), None);
        assert_eq!(snappy(&[4, 1, 9]), None);
    }

    #[test]
    fn what_is_no_model_is_an_error() {
        let error = read_variables(Path::new("tests/data")).unwrap_err().to_string();
        assert!(error.contains("variables.index"), "{error}");
        assert_eq!(table(&[0; 48]).unwrap_err(), "the index is not a table");
        assert_eq!(table(&[0; 8]).unwrap_err(), "the index is too short");
    }
}
