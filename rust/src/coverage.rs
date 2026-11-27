//! Region read-density sums with the exact semantics of the original
//! `ROSE_bamToGFF.py` + `ROSE_utils.Bam.getRawReads`.
//!
//! For each region the original ran `samtools view <bam> chr:ws-we` on a
//! search window (`region ± extension`), dropped reads whose CIGAR contains
//! `N`, turned every remaining read into the inclusive interval
//! `[POS, POS + len(SEQ)]` (1-based), extended it by `extension` bp in the read
//! direction, built a per-base pileup and summed it over integer positions
//! inside each bin, ignoring positions whose depth is `<= floor`.
//!
//! Here we keep, per chromosome, a compact sorted list of reads and answer every
//! region with a binary search + difference array. The set of reads that a
//! region "sees" is still defined by the samtools fetch rule (htslib overlap of
//! the CIGAR reference span with the search window), because reads that are
//! not fetched must not contribute even if their extended interval reaches the
//! region (this happens for soft-clipped reads, where len(SEQ) > ref span).

use crate::bam::Alignment;

/// Which reads count towards a region, relative to the read strand.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StrandFilter {
    All,
    ForwardOnly,
    ReverseOnly,
}

impl StrandFilter {
    pub fn from_code(code: u8) -> Self {
        match code {
            1 => StrandFilter::ForwardOnly,
            2 => StrandFilter::ReverseOnly,
            _ => StrandFilter::All,
        }
    }
}

/// A read reduced to what the pileup needs.
#[derive(Debug, Clone, Copy)]
pub struct PileRead {
    /// 0-based start used for the samtools overlap test.
    pub fetch_start: i64,
    /// 0-based exclusive end used for the samtools overlap test (`bam_endpos`).
    pub fetch_end: i64,
    /// 1-based inclusive pileup interval after extension.
    pub cov_lo: i64,
    pub cov_hi: i64,
    pub reverse: bool,
}

impl PileRead {
    /// Converts an alignment into a pileup read, or `None` if the original
    /// would drop it (CIGAR with `N`).
    pub fn from_alignment(a: &Alignment, extension: i64) -> Option<Self> {
        if a.has_skip {
            return None;
        }
        // samtools prints `*` for an empty SEQ, and len('*') == 1.
        let length = if a.seq_len == 0 { 1 } else { a.seq_len };
        let start = a.pos + 1; // SAM POS is 1-based
        let end = start + length;
        let (cov_lo, cov_hi) = if a.is_reverse() {
            (start - extension, end)
        } else {
            (start, end + extension)
        };
        Some(PileRead {
            fetch_start: a.pos,
            fetch_end: a.htslib_end(),
            cov_lo: cov_lo.min(cov_hi),
            cov_hi: cov_lo.max(cov_hi),
            reverse: a.is_reverse(),
        })
    }
}

/// Reads of one chromosome, sorted by `fetch_start`.
#[derive(Debug, Default)]
pub struct ChromReads {
    reads: Vec<PileRead>,
    /// Largest `fetch_end - fetch_start`; bounds the binary search.
    max_fetch_len: i64,
}

impl ChromReads {
    /// Appends a read. Reads must arrive in non-decreasing `fetch_start` order.
    pub fn push(&mut self, r: PileRead) {
        debug_assert!(self.reads.last().map_or(true, |p| p.fetch_start <= r.fetch_start));
        self.max_fetch_len = self.max_fetch_len.max(r.fetch_end - r.fetch_start);
        self.reads.push(r);
    }

    pub fn len(&self) -> usize {
        self.reads.len()
    }

    pub fn is_empty(&self) -> bool {
        self.reads.is_empty()
    }

    /// Reads that `samtools view` returns for the 1-based inclusive window
    /// `[win_start, win_end]` (passed to samtools as `chr:win_start-win_end`).
    pub fn fetch(&self, win_start: i64, win_end: i64) -> impl Iterator<Item = &PileRead> {
        // htslib rejects a region whose start is negative ("Coordinates must
        // be > 0"); samtools then prints a warning and returns nothing. A start
        // of 0 is accepted and behaves like 1.
        let valid = win_start >= 0 && win_end >= win_start;
        let beg0 = (win_start - 1).max(0);
        let end0 = win_end;
        let lo_key = beg0 - self.max_fetch_len;
        let (lo, hi) = if valid {
            let lo = self.reads.partition_point(|r| r.fetch_start < lo_key);
            let hi = self.reads.partition_point(|r| r.fetch_start < end0);
            (lo, hi.max(lo))
        } else {
            (0, 0)
        };
        self.reads[lo..hi]
            .iter()
            .filter(move |r| r.fetch_end > beg0 && r.fetch_start < end0)
    }
}

/// One region to quantify.
#[derive(Debug, Clone, Copy)]
pub struct RegionQuery {
    /// 1-based inclusive search window handed to samtools.
    pub win_start: i64,
    pub win_end: i64,
    pub strand: StrandFilter,
}

/// One bin: an inclusive range of 1-based positions whose depths are summed.
#[derive(Debug, Clone, Copy)]
pub struct Bin {
    pub region: usize,
    pub lo: i64,
    pub hi: i64,
}

/// Sums, for every bin, the per-base depth over `[lo, hi]` counting only
/// positions with depth `> floor`. Depth at a position is the number of
/// fetched reads (of the region the bin belongs to) whose pileup interval
/// covers it. `bins` must be grouped by region; any order of regions is fine.
pub fn bin_sums(chrom: &ChromReads, regions: &[RegionQuery], bins: &[Bin], floor: i64) -> Vec<u64> {
    let mut out = vec![0u64; bins.len()];
    let mut depth: Vec<i32> = Vec::new();
    let mut i = 0;
    while i < bins.len() {
        let region_idx = bins[i].region;
        let mut j = i;
        while j < bins.len() && bins[j].region == region_idx {
            j += 1;
        }
        let group = &bins[i..j];
        let span_lo = group.iter().map(|b| b.lo).min().unwrap();
        let span_hi = group.iter().map(|b| b.hi).max().unwrap();
        if span_hi >= span_lo {
            let q = &regions[region_idx];
            let n = (span_hi - span_lo + 1) as usize;
            depth.clear();
            depth.resize(n + 1, 0);
            for r in chrom.fetch(q.win_start, q.win_end) {
                let keep = match q.strand {
                    StrandFilter::All => true,
                    StrandFilter::ForwardOnly => !r.reverse,
                    StrandFilter::ReverseOnly => r.reverse,
                };
                if !keep || r.cov_hi < span_lo || r.cov_lo > span_hi {
                    continue;
                }
                let a = (r.cov_lo.max(span_lo) - span_lo) as usize;
                let b = (r.cov_hi.min(span_hi) - span_lo) as usize;
                depth[a] += 1;
                depth[b + 1] -= 1;
            }
            // prefix sum turns the difference array into per-base depth
            let mut run = 0i32;
            for d in depth.iter_mut().take(n) {
                run += *d;
                *d = run;
            }
            for (k, bin) in group.iter().enumerate() {
                if bin.hi < bin.lo {
                    continue;
                }
                let a = (bin.lo - span_lo) as usize;
                let b = (bin.hi - span_lo) as usize;
                out[i + k] = depth[a..=b]
                    .iter()
                    .filter(|&&d| (d as i64) > floor)
                    .map(|&d| d as u64)
                    .sum();
            }
        }
        i = j;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn aln(pos: i64, reverse: bool, ref_len: i64, seq_len: i64) -> Alignment {
        Alignment {
            ref_id: 0,
            pos,
            flag: if reverse { 16 } else { 0 },
            ref_len,
            seq_len,
            has_skip: false,
        }
    }

    /// Brute-force re-implementation of the original Python loop.
    fn naive(reads: &[Alignment], q: RegionQuery, lo: i64, hi: i64, ext: i64, floor: i64) -> u64 {
        let mut depth = std::collections::HashMap::new();
        for a in reads {
            let beg0 = (q.win_start - 1).max(0);
            if q.win_start < 0 || !(a.htslib_end() > beg0 && a.pos < q.win_end) {
                continue;
            }
            let r = PileRead::from_alignment(a, ext).unwrap();
            for x in r.cov_lo..=r.cov_hi {
                *depth.entry(x).or_insert(0i64) += 1;
            }
        }
        (lo..=hi)
            .map(|x| *depth.get(&x).unwrap_or(&0))
            .filter(|&d| d > floor)
            .map(|d| d as u64)
            .sum()
    }

    #[test]
    fn matches_naive_pileup() {
        // deterministic pseudo-random reads, including soft-clipped ones
        let mut seed = 42u64;
        let mut rnd = |m: i64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 33) as i64) % m
        };
        let mut reads: Vec<Alignment> = (0..2000)
            .map(|_| {
                let ref_len = 20 + rnd(40);
                aln(rnd(5000), rnd(2) == 1, ref_len, ref_len + rnd(3) * rnd(30))
            })
            .collect();
        reads.sort_by_key(|a| a.pos);
        let ext = 200;
        let mut chrom = ChromReads::default();
        for a in &reads {
            chrom.push(PileRead::from_alignment(a, ext).unwrap());
        }
        let mut regions = Vec::new();
        let mut bins = Vec::new();
        for k in 0..60 {
            let s = rnd(5200) - 100;
            let e = s + rnd(800);
            regions.push(RegionQuery { win_start: s - ext, win_end: e + ext, strand: StrandFilter::All });
            bins.push(Bin { region: k, lo: s + 1, hi: e - 1 });
        }
        for floor in [0, 1, 3] {
            let got = bin_sums(&chrom, &regions, &bins, floor);
            for (k, b) in bins.iter().enumerate() {
                let want = if b.hi < b.lo { 0 } else { naive(&reads, regions[k], b.lo, b.hi, ext, floor) };
                assert_eq!(got[k], want, "bin {k} floor {floor}");
            }
        }
    }

    #[test]
    fn negative_window_fetches_nothing() {
        let mut chrom = ChromReads::default();
        chrom.push(PileRead::from_alignment(&aln(0, false, 30, 30), 200).unwrap());
        let regions = [RegionQuery { win_start: -5, win_end: 300, strand: StrandFilter::All }];
        let bins = [Bin { region: 0, lo: 1, hi: 100 }];
        assert_eq!(bin_sums(&chrom, &regions, &bins, 0), vec![0]);
        let regions = [RegionQuery { win_start: 0, win_end: 300, strand: StrandFilter::All }];
        assert_eq!(bin_sums(&chrom, &regions, &bins, 0), vec![100]);
    }
}
