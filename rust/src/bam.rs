//! Minimal streaming BAM reader.
//!
//! ROSE only needs a handful of fields per alignment (reference id, position,
//! flag, CIGAR reference span, presence of an `N` operation and the stored
//! sequence length), so we decode the fixed-size BAM record header directly
//! instead of pulling in a full SAM/BAM model. BGZF decompression is delegated
//! to `noodles-bgzf` (multithreaded, libdeflate backend).
//!
//! Format reference: SAMv1 specification, section 4.2 ("The BAM format").

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::num::NonZero;
use std::path::Path;

use noodles_bgzf as bgzf;

/// BAM flag bit: segment unmapped.
pub const FLAG_UNMAPPED: u16 = 0x4;
/// BAM flag bit: SEQ is reverse complemented.
pub const FLAG_REVERSE: u16 = 0x10;
/// BAM flag bit: not passing quality controls.
pub const FLAG_QC_FAIL: u16 = 0x200;

/// CIGAR operation codes that consume the reference (M, D, N, =, X).
const CIGAR_CONSUMES_REF: [bool; 16] = [
    true, false, true, true, false, false, false, true, true, false, false, false, false, false,
    false, false,
];
/// CIGAR op code of `N` (skipped region / splice junction).
const CIGAR_OP_N: u32 = 3;

/// The subset of an alignment record that ROSE uses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Alignment {
    /// Reference sequence index (-1 for unplaced reads).
    pub ref_id: i32,
    /// 0-based leftmost position (-1 if unplaced).
    pub pos: i64,
    pub flag: u16,
    /// Number of reference bases consumed by the CIGAR (0 when there is no CIGAR).
    pub ref_len: i64,
    /// Length of the stored sequence (0 when SEQ is `*`).
    pub seq_len: i64,
    /// True if the CIGAR contains an `N` operation.
    pub has_skip: bool,
}

impl Alignment {
    /// End position (exclusive, 0-based) exactly as htslib's `bam_endpos()`
    /// computes it. This is what decides whether `samtools view bam region`
    /// returns the record: unmapped reads and reads whose CIGAR consumes no
    /// reference bases are treated as covering one base.
    pub fn htslib_end(&self) -> i64 {
        let rlen = if self.flag & FLAG_UNMAPPED != 0 { 0 } else { self.ref_len };
        self.pos + rlen.max(1)
    }

    pub fn is_reverse(&self) -> bool {
        self.flag & FLAG_REVERSE != 0
    }
}

/// Streaming BAM reader yielding [`Alignment`]s in file order.
pub struct BamReader {
    inner: Box<dyn Read>,
    /// Reference sequence names from the binary header, indexed by ref id.
    pub ref_names: Vec<String>,
    buf: Vec<u8>,
}

fn read_u32(r: &mut dyn Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

fn invalid(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

impl BamReader {
    /// Opens a BAM file and parses its header. `threads` is the number of
    /// BGZF decompression workers (>= 1).
    pub fn open(path: &Path, threads: usize) -> io::Result<Self> {
        let file = File::open(path)?;
        let workers = NonZero::new(threads.max(1)).unwrap();
        let reader = bgzf::io::MultithreadedReader::with_worker_count(workers, file);
        Self::from_reader(Box::new(BufReader::with_capacity(1 << 16, reader)))
    }

    /// Parses the BAM header from an already-decompressed stream.
    pub fn from_reader(mut inner: Box<dyn Read>) -> io::Result<Self> {
        let mut magic = [0u8; 4];
        inner.read_exact(&mut magic)?;
        if &magic != b"BAM\x01" {
            return Err(invalid("not a BAM file (bad magic)"));
        }
        let l_text = read_u32(&mut *inner)? as u64;
        io::copy(&mut (&mut inner).take(l_text), &mut io::sink())?;
        let n_ref = read_u32(&mut *inner)? as usize;
        let mut ref_names = Vec::with_capacity(n_ref);
        for _ in 0..n_ref {
            let l_name = read_u32(&mut *inner)? as usize;
            let mut name = vec![0u8; l_name];
            inner.read_exact(&mut name)?;
            if name.last() == Some(&0) {
                name.pop();
            }
            ref_names.push(String::from_utf8_lossy(&name).into_owned());
            read_u32(&mut *inner)?; // l_ref
        }
        Ok(Self { inner, ref_names, buf: Vec::new() })
    }

    /// Reads the next alignment, or `None` at end of file.
    pub fn next_alignment(&mut self) -> io::Result<Option<Alignment>> {
        let mut size_buf = [0u8; 4];
        // A clean EOF can only happen at a record boundary.
        let mut filled = 0;
        while filled < 4 {
            let n = self.inner.read(&mut size_buf[filled..])?;
            if n == 0 {
                if filled == 0 {
                    return Ok(None);
                }
                return Err(invalid("truncated BAM record"));
            }
            filled += n;
        }
        let block_size = u32::from_le_bytes(size_buf) as usize;
        if block_size < 32 {
            return Err(invalid("BAM record too short"));
        }
        self.buf.resize(block_size, 0);
        self.inner.read_exact(&mut self.buf)?;
        parse_record(&self.buf).map(Some)
    }
}

fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes(b[at..at + 4].try_into().unwrap())
}
fn le_u32(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes(b[at..at + 4].try_into().unwrap())
}
fn le_u16(b: &[u8], at: usize) -> u16 {
    u16::from_le_bytes(b[at..at + 2].try_into().unwrap())
}

/// Decodes the fields we need from one record body (without `block_size`).
pub fn parse_record(b: &[u8]) -> io::Result<Alignment> {
    let ref_id = le_i32(b, 0);
    let pos = le_i32(b, 4) as i64;
    let l_read_name = b[8] as usize;
    let n_cigar_op = le_u16(b, 12) as usize;
    let flag = le_u16(b, 14);
    let l_seq = le_u32(b, 16) as i64;
    let cigar_at = 32 + l_read_name;
    if b.len() < cigar_at + 4 * n_cigar_op {
        return Err(invalid("BAM record shorter than its CIGAR"));
    }
    let mut ref_len = 0i64;
    let mut has_skip = false;
    for i in 0..n_cigar_op {
        let op = le_u32(b, cigar_at + 4 * i);
        let code = op & 0xf;
        if CIGAR_CONSUMES_REF[code as usize] {
            ref_len += (op >> 4) as i64;
        }
        if code == CIGAR_OP_N {
            has_skip = true;
        }
    }
    // Note: records whose real CIGAR is stored in the CG tag (>65535 ops) are
    // not expanded; such long-read records do not occur in ChIP-seq data.
    Ok(Alignment { ref_id, pos, flag, ref_len, seq_len: l_seq, has_skip })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(ref_id: i32, pos: i32, flag: u16, cigar: &[(u32, u32)], l_seq: u32) -> Vec<u8> {
        let name = b"r1\0";
        let mut b = Vec::new();
        b.extend_from_slice(&ref_id.to_le_bytes());
        b.extend_from_slice(&pos.to_le_bytes());
        b.push(name.len() as u8);
        b.push(0); // mapq
        b.extend_from_slice(&0u16.to_le_bytes()); // bin
        b.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        b.extend_from_slice(&flag.to_le_bytes());
        b.extend_from_slice(&l_seq.to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(name);
        for (len, op) in cigar {
            b.extend_from_slice(&((len << 4) | op).to_le_bytes());
        }
        b.extend(std::iter::repeat(0u8).take(((l_seq + 1) / 2 + l_seq) as usize));
        b
    }

    #[test]
    fn parses_span_and_skip() {
        // 5S40M2D3I10M -> ref span 52, seq len 58
        let r = record(0, 99, 16, &[(5, 4), (40, 0), (2, 2), (3, 1), (10, 0)], 58);
        let a = parse_record(&r).unwrap();
        assert_eq!(a.pos, 99);
        assert_eq!(a.ref_len, 52);
        assert_eq!(a.seq_len, 58);
        assert!(a.is_reverse());
        assert!(!a.has_skip);
        assert_eq!(a.htslib_end(), 99 + 52);

        let r = record(0, 10, 0, &[(10, 0), (100, 3), (10, 0)], 20);
        let a = parse_record(&r).unwrap();
        assert!(a.has_skip);
        assert_eq!(a.ref_len, 120);
    }

    #[test]
    fn htslib_end_for_degenerate_records() {
        // unmapped but placed: one base regardless of CIGAR
        let a = parse_record(&record(0, 10, FLAG_UNMAPPED, &[(30, 0)], 30)).unwrap();
        assert_eq!(a.htslib_end(), 11);
        // mapped without CIGAR
        let a = parse_record(&record(0, 10, 0, &[], 30)).unwrap();
        assert_eq!(a.htslib_end(), 11);
    }
}
