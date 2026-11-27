//! Order-preserving parallel BGZF decompression.
//!
//! `noodles_bgzf::io::MultithreadedReader` turned out to be slower than a
//! single-threaded reader for this workload (small blocks, cheap consumer), so
//! this is a deliberately simple pipeline built on `std::thread` channels:
//!
//! ```text
//! file -> splitter thread --(batch i)--> worker i % n --(bytes i)--> Read impl
//! ```
//!
//! The splitter groups consecutive BGZF blocks into batches and hands batch i
//! to worker `i % n`; the consumer reads worker outputs round-robin, which
//! restores the original order without any reordering buffer. Bounded
//! channels cap memory at a few batches per worker.

use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};
use std::thread;

/// BGZF blocks per batch (~4 MB of decompressed data).
const BLOCKS_PER_BATCH: usize = 64;
/// Batches buffered per worker channel.
const CHANNEL_DEPTH: usize = 2;

struct Batch {
    /// Concatenated raw deflate payloads.
    cdata: Vec<u8>,
    /// (payload length, uncompressed size, crc32) per block.
    blocks: Vec<(usize, usize, u32)>,
}

fn invalid(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// Reads one BGZF block; returns `None` at a clean end of file.
fn read_block(r: &mut impl Read, batch: &mut Batch) -> io::Result<Option<()>> {
    let mut hdr = [0u8; 18];
    match r.read_exact(&mut hdr) {
        Ok(()) => {}
        Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Ok(None),
        Err(e) => return Err(e),
    }
    // gzip magic, deflate, FEXTRA; extra subfield "BC" with the block size.
    if hdr[0] != 31 || hdr[1] != 139 || hdr[2] != 8 || hdr[3] & 4 == 0 {
        return Err(invalid("not a BGZF file"));
    }
    let xlen = u16::from_le_bytes([hdr[10], hdr[11]]) as usize;
    if xlen != 6 || hdr[12] != b'B' || hdr[13] != b'C' {
        return Err(invalid("unsupported BGZF extra field layout"));
    }
    let bsize = u16::from_le_bytes([hdr[16], hdr[17]]) as usize + 1;
    if bsize < 26 {
        return Err(invalid("BGZF block too small"));
    }
    let payload = bsize - 18 - 8;
    let start = batch.cdata.len();
    batch.cdata.resize(start + payload + 8, 0);
    r.read_exact(&mut batch.cdata[start..])?;
    let trailer = &batch.cdata[start + payload..];
    let crc = u32::from_le_bytes(trailer[0..4].try_into().unwrap());
    let isize = u32::from_le_bytes(trailer[4..8].try_into().unwrap()) as usize;
    batch.cdata.truncate(start + payload);
    batch.blocks.push((payload, isize, crc));
    Ok(Some(()))
}

fn decompress(batch: Batch, d: &mut libdeflater::Decompressor) -> io::Result<Vec<u8>> {
    let total: usize = batch.blocks.iter().map(|b| b.1).sum();
    let mut out = vec![0u8; total];
    let (mut src, mut dst) = (0usize, 0usize);
    for (clen, ulen, crc) in batch.blocks {
        if ulen > 0 {
            d.deflate_decompress(&batch.cdata[src..src + clen], &mut out[dst..dst + ulen])
                .map_err(|e| invalid(format!("BGZF inflate failed: {e:?}")))?;
            if libdeflater::crc32(&out[dst..dst + ulen]) != crc {
                return Err(invalid("BGZF CRC32 mismatch (corrupt file?)"));
            }
        }
        src += clen;
        dst += ulen;
    }
    Ok(out)
}

/// A `Read` over the decompressed contents of a BGZF file.
pub struct ParallelBgzfReader {
    outputs: Vec<Receiver<io::Result<Vec<u8>>>>,
    next_worker: usize,
    current: Vec<u8>,
    pos: usize,
    done: bool,
}

impl ParallelBgzfReader {
    /// Opens `path` with `workers` decompression threads (>= 1).
    pub fn open(path: &Path, workers: usize) -> io::Result<Self> {
        let file = File::open(path)?;
        let n = workers.max(1);
        let mut inputs: Vec<SyncSender<io::Result<Batch>>> = Vec::with_capacity(n);
        let mut outputs = Vec::with_capacity(n);
        for _ in 0..n {
            let (in_tx, in_rx) = sync_channel::<io::Result<Batch>>(CHANNEL_DEPTH);
            let (out_tx, out_rx) = sync_channel::<io::Result<Vec<u8>>>(CHANNEL_DEPTH);
            thread::spawn(move || {
                let mut d = libdeflater::Decompressor::new();
                for batch in in_rx {
                    if out_tx.send(batch.and_then(|b| decompress(b, &mut d))).is_err() {
                        break; // consumer went away
                    }
                }
            });
            inputs.push(in_tx);
            outputs.push(out_rx);
        }
        thread::spawn(move || {
            let mut r = BufReader::with_capacity(1 << 20, file);
            let mut i = 0usize;
            loop {
                let mut batch = Batch { cdata: Vec::new(), blocks: Vec::new() };
                let mut eof = false;
                let mut err = None;
                while batch.blocks.len() < BLOCKS_PER_BATCH {
                    match read_block(&mut r, &mut batch) {
                        Ok(Some(())) => {}
                        Ok(None) => {
                            eof = true;
                            break;
                        }
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }
                if let Some(e) = err {
                    let _ = inputs[i % n].send(Err(e));
                    break;
                }
                if !batch.blocks.is_empty() && inputs[i % n].send(Ok(batch)).is_err() {
                    break;
                }
                i += 1;
                if eof {
                    break;
                }
            }
            // Dropping `inputs` closes the worker channels.
        });
        Ok(Self { outputs, next_worker: 0, current: Vec::new(), pos: 0, done: false })
    }

    fn refill(&mut self) -> io::Result<bool> {
        while self.pos >= self.current.len() {
            if self.done {
                return Ok(false);
            }
            let k = self.next_worker;
            self.next_worker = (k + 1) % self.outputs.len();
            match self.outputs[k].recv() {
                Ok(Ok(buf)) => {
                    self.current = buf;
                    self.pos = 0;
                }
                Ok(Err(e)) => {
                    self.done = true;
                    return Err(e);
                }
                Err(_) => {
                    // Worker k has no more batches: since batches are dealt
                    // round-robin, the stream is complete.
                    self.done = true;
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
}

impl Read for ParallelBgzfReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if !self.refill()? {
            return Ok(0);
        }
        let n = buf.len().min(self.current.len() - self.pos);
        buf[..n].copy_from_slice(&self.current[self.pos..self.pos + n]);
        self.pos += n;
        Ok(n)
    }
}
