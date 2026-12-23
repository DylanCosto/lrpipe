//! Reader for the zip archives that models come in: PyTorch's, whose members are stored as they are,
//! and Keras's, whose members are deflated.

use std::borrow::Cow;
use std::collections::HashMap;
use std::io::Read;

use flate2::read::DeflateDecoder;

/// A zip archive, with the directory of its members.
#[derive(Debug)]
pub(crate) struct Zip<'a> {
    data: &'a [u8],
    members: HashMap<String, Member>,
}

/// A member of an archive.
#[derive(Clone, Copy, Debug)]
struct Member {
    /// The offset of its local file header.
    header: usize,
    /// The bytes it takes in the archive, and those it holds.
    stored: usize,
    size: usize,
    is_deflated: bool,
}

pub(crate) fn le_u16(b: &[u8], at: usize) -> Result<usize, String> {
    b.get(at..at + 2).map(|s| usize::from(u16::from_le_bytes([s[0], s[1]]))).ok_or_else(|| "truncated file".into())
}

pub(crate) fn le_u32(b: &[u8], at: usize) -> Result<u64, String> {
    b.get(at..at + 4)
        .map(|s| u64::from(u32::from_le_bytes(s.try_into().expect("4 bytes"))))
        .ok_or_else(|| "truncated file".into())
}

pub(crate) fn le_u64(b: &[u8], at: usize) -> Result<u64, String> {
    b.get(at..at + 8).map(|s| u64::from_le_bytes(s.try_into().expect("8 bytes"))).ok_or_else(|| "truncated file".into())
}

pub(crate) fn to_usize(v: u64) -> Result<usize, String> {
    usize::try_from(v).map_err(|e| e.to_string())
}

impl<'a> Zip<'a> {
    const EOCD: &[u8] = b"PK\x05\x06";
    const ZIP64_LOCATOR: &[u8] = b"PK\x06\x07";
    const ZIP64_EOCD: &[u8] = b"PK\x06\x06";
    const CENTRAL: &[u8] = b"PK\x01\x02";
    const LOCAL: &[u8] = b"PK\x03\x04";

    pub(crate) fn parse(data: &'a [u8]) -> Result<Self, String> {
        // The end-of-central-directory record is the last 22 bytes plus an optional comment. A
        // file shorter than that (an empty or cut-off download) is no zip, not a panic.
        if data.len() < 22 {
            return Err(format!("not a zip archive ({} bytes; is the model file complete?)", data.len()));
        }
        let eocd = (0..=data.len() - 22)
            .rev()
            .take(22 + usize::from(u16::MAX))
            .find(|&i| {
                data.get(i..i + 4) == Some(Self::EOCD)
                    && i + 22 + le_u16(data, i + 20).unwrap_or(usize::MAX) == data.len()
            })
            .ok_or("not a zip archive (is the model file complete?)")?;
        let mut count = le_u16(data, eocd + 10)? as u64;
        let mut cd_offset = le_u32(data, eocd + 16)?;
        if let Some(loc) = eocd.checked_sub(20).filter(|&l| data.get(l..l + 4) == Some(Self::ZIP64_LOCATOR)) {
            let rec = to_usize(le_u64(data, loc + 8)?)?;
            if data.get(rec..rec + 4) != Some(Self::ZIP64_EOCD) {
                return Err("bad zip64 end record".into());
            }
            count = le_u64(data, rec + 32)?;
            cd_offset = le_u64(data, rec + 48)?;
        }

        let mut members = HashMap::new();
        let mut p = to_usize(cd_offset)?;
        for _ in 0..count {
            if data.get(p..p + 4) != Some(Self::CENTRAL) {
                return Err(format!("bad central directory entry at byte {p}"));
            }
            let method = le_u16(data, p + 10)?;
            let (mut stored, mut size) = (le_u32(data, p + 20)?, le_u32(data, p + 24)?);
            let (name_len, extra_len, comment_len) =
                (le_u16(data, p + 28)?, le_u16(data, p + 30)?, le_u16(data, p + 32)?);
            let mut offset = le_u32(data, p + 42)?;
            let name = data.get(p + 46..p + 46 + name_len).ok_or("truncated file")?;
            let name = String::from_utf8(name.to_vec()).map_err(|e| e.to_string())?;
            // A zip64 extra field (id 1) holds, in order, whichever of the uncompressed size,
            // compressed size and header offset overflowed 32 bits.
            let extra = data.get(p + 46 + name_len..p + 46 + name_len + extra_len).ok_or("truncated file")?;
            let mut e = 0;
            while e + 4 <= extra.len() {
                let (id, len) = (le_u16(extra, e)?, le_u16(extra, e + 2)?);
                if id == 1 {
                    let mut f = e + 4;
                    for field in [&mut size, &mut stored, &mut offset] {
                        if *field == u64::from(u32::MAX) && f + 8 <= e + 4 + len {
                            *field = le_u64(extra, f)?;
                            f += 8;
                        }
                    }
                }
                e += 4 + len;
            }
            let is_deflated = match method {
                0 => false,
                8 => true,
                _ => return Err(format!("{name} is compressed by method {method}")),
            };
            let (header, stored, size) = (to_usize(offset)?, to_usize(stored)?, to_usize(size)?);
            members.insert(name, Member { header, stored, size, is_deflated });
            p += 46 + name_len + extra_len + comment_len;
        }
        Ok(Self { data, members })
    }

    /// The names of its members.
    pub(crate) fn names(&self) -> impl Iterator<Item = &String> {
        self.members.keys()
    }

    /// The bytes of the member `name`.
    pub(crate) fn get(&self, name: &str) -> Result<Cow<'a, [u8]>, String> {
        let &Member { header, stored, size, is_deflated } = self.members.get(name).ok_or("missing from the archive")?;
        if self.data.get(header..header + 4) != Some(Self::LOCAL) {
            return Err("bad local file header".into());
        }
        let start = header + 30 + le_u16(self.data, header + 26)? + le_u16(self.data, header + 28)?;
        let stored = self.data.get(start..start + stored).ok_or("truncated member")?;
        if !is_deflated {
            return Ok(Cow::Borrowed(stored));
        }
        let mut bytes = Vec::with_capacity(size);
        DeflateDecoder::new(stored).read_to_end(&mut bytes).map_err(|e| e.to_string())?;
        if bytes.len() != size {
            Err(format!("holds {} bytes, not {size}", bytes.len()))
        } else {
            Ok(Cow::Owned(bytes))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_stored_and_deflated_members() {
        // zipfile.ZipFile(..., "w"): writestr("a", b"abc"), then writestr("b", b"x" * 40, ZIP_DEFLATED).
        let bytes = include_bytes!("../tests/data/two_members.zip");
        let zip = Zip::parse(bytes).unwrap();
        assert_eq!(*zip.get("a").unwrap(), *b"abc");
        assert_eq!(*zip.get("b").unwrap(), [b'x'; 40]);
        assert_eq!(zip.get("c").unwrap_err(), "missing from the archive");
    }
}
