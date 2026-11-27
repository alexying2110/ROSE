//! `rose._core`: the read-counting hot path of ROSE in Rust.
//!
//! The original pipeline started one `samtools view` subprocess per region and
//! built a per-base pileup in Python dictionaries. This crate does one
//! streaming pass over each BAM and answers every region from an in-memory,
//! per-chromosome read list (see [`coverage`]). The same pass also computes the
//! "mapped" count that `samtools flagstat` reports, which ROSE uses for RPM
//! normalisation.

pub mod bam;
pub mod bgzf;
pub mod coverage;

use std::collections::HashMap;
use std::io;
use std::path::Path;

use bam::{BamReader, FLAG_QC_FAIL, FLAG_UNMAPPED};
use coverage::{bin_sums, Bin, ChromReads, PileRead, RegionQuery, StrandFilter};

/// Everything one pass over a BAM produces.
#[derive(Debug)]
pub struct ScanResult {
    /// One sum per input bin.
    pub sums: Vec<u64>,
    /// QC-passed mapped records, i.e. the first number on the `mapped (`
    /// line of `samtools flagstat` (counts secondary/supplementary too).
    pub mapped: u64,
    /// Reference name of the first record (`*` if unplaced, `None` if the
    /// BAM has no records); the original sniffed `chr` prefixes from it.
    pub first_ref: Option<String>,
}

/// A region: the chromosome name to look up in the BAM header plus the query.
pub struct RegionSpec {
    pub chrom: String,
    pub query: RegionQuery,
}

/// Streams `path` once and returns the bin sums for all regions.
///
/// `bins[i].region` indexes into `regions`. Regions on chromosomes that are
/// missing from the BAM header get zero for every bin, as `samtools view`
/// returns no reads for an unknown reference.
pub fn scan_bam(
    path: &Path,
    regions: &[RegionSpec],
    bins: &[Bin],
    extension: i64,
    floor: i64,
    threads: usize,
) -> io::Result<ScanResult> {
    let mut reader = BamReader::open(path, threads)?;
    let tid_of: HashMap<&str, usize> =
        reader.ref_names.iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();

    // Group bin indices by the BAM reference id of their region.
    let mut bins_by_tid: Vec<Vec<usize>> = vec![Vec::new(); reader.ref_names.len()];
    for (bi, b) in bins.iter().enumerate() {
        if let Some(&tid) = tid_of.get(regions[b.region].chrom.as_str()) {
            bins_by_tid[tid].push(bi);
        }
    }

    let mut sums = vec![0u64; bins.len()];
    let mut mapped = 0u64;
    let mut first_ref: Option<String> = None;
    let mut current: Option<(i32, ChromReads)> = None;
    let mut seen_tids = vec![false; reader.ref_names.len()];
    let mut last_pos = i64::MIN;

    let finish = |tid: i32, reads: &ChromReads, sums: &mut Vec<u64>| {
        let idx = &bins_by_tid[tid as usize];
        if idx.is_empty() {
            return;
        }
        // Re-index the regions of this chromosome locally, keeping bins of a
        // region contiguous (the caller passes them grouped by region).
        let mut local_regions: Vec<RegionQuery> = Vec::new();
        let mut local_of: HashMap<usize, usize> = HashMap::new();
        let mut local_bins: Vec<Bin> = Vec::with_capacity(idx.len());
        for &bi in idx {
            let b = bins[bi];
            let li = *local_of.entry(b.region).or_insert_with(|| {
                local_regions.push(regions[b.region].query);
                local_regions.len() - 1
            });
            local_bins.push(Bin { region: li, lo: b.lo, hi: b.hi });
        }
        let out = bin_sums(reads, &local_regions, &local_bins, floor);
        for (k, &bi) in idx.iter().enumerate() {
            sums[bi] = out[k];
        }
    };

    while let Some(a) = reader.next_alignment()? {
        if first_ref.is_none() {
            first_ref = Some(if a.ref_id < 0 {
                "*".to_string()
            } else {
                reader.ref_names[a.ref_id as usize].clone()
            });
        }
        if a.flag & FLAG_UNMAPPED == 0 && a.flag & FLAG_QC_FAIL == 0 {
            mapped += 1;
        }
        if a.ref_id < 0 {
            continue; // unplaced reads are never returned by a region query
        }
        let tid = a.ref_id as usize;
        if tid >= seen_tids.len() {
            return Err(io::Error::new(io::ErrorKind::InvalidData, "reference id out of range"));
        }
        match &current {
            Some((t, _)) if *t == a.ref_id => {
                if a.pos < last_pos {
                    return Err(not_sorted(path));
                }
            }
            _ => {
                if seen_tids[tid] {
                    return Err(not_sorted(path));
                }
                seen_tids[tid] = true;
                if let Some((t, reads)) = current.take() {
                    finish(t, &reads, &mut sums);
                }
                current = Some((a.ref_id, ChromReads::default()));
            }
        }
        last_pos = a.pos;
        if bins_by_tid[tid].is_empty() {
            continue; // only flagstat needs this chromosome
        }
        if let Some(r) = PileRead::from_alignment(&a, extension) {
            current.as_mut().unwrap().1.push(r);
        }
    }
    if let Some((t, reads)) = current.take() {
        finish(t, &reads, &mut sums);
    }
    Ok(ScanResult { sums, mapped, first_ref })
}

/// Reference name of the first record (`*` if unplaced), `None` if empty.
/// Mirrors the original's `samtools view bam | head -n 1` chr-prefix sniffing.
pub fn first_reference(path: &Path) -> io::Result<Option<String>> {
    let mut reader = BamReader::open(path, 1)?;
    Ok(reader.next_alignment()?.map(|a| {
        if a.ref_id < 0 {
            "*".to_string()
        } else {
            reader.ref_names[a.ref_id as usize].clone()
        }
    }))
}

fn not_sorted(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("{} is not coordinate-sorted (samtools sort it first)", path.display()),
    )
}

#[cfg(feature = "python")]
mod python {
    use super::{Bin, RegionQuery, RegionSpec, StrandFilter};
    use std::path::Path;
    use pyo3::exceptions::{PyIOError, PyValueError};
    use pyo3::prelude::*;

    /// scan_bam(path, chroms, win_starts, win_ends, strands, bin_region, bin_lo, bin_hi,
    ///          extension, floor, threads) -> (sums, mapped, first_ref)
    ///
    /// Region i is `chroms[i]:win_starts[i]-win_ends[i]` (1-based, inclusive,
    /// as passed to samtools) with strand filter `strands[i]` (0 all,
    /// 1 forward reads only, 2 reverse reads only). Bin j sums depth over the
    /// 1-based inclusive positions `[bin_lo[j], bin_hi[j]]` of region
    /// `bin_region[j]`; bins must be grouped by region.
    #[pyfunction]
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (path, chroms, win_starts, win_ends, strands, bin_region, bin_lo, bin_hi, extension, floor, threads=2))]
    fn scan_bam(
        py: Python<'_>,
        path: String,
        chroms: Vec<String>,
        win_starts: Vec<i64>,
        win_ends: Vec<i64>,
        strands: Vec<u8>,
        bin_region: Vec<usize>,
        bin_lo: Vec<i64>,
        bin_hi: Vec<i64>,
        extension: i64,
        floor: i64,
        threads: usize,
    ) -> PyResult<(Vec<u64>, u64, Option<String>)> {
        let n = chroms.len();
        if win_starts.len() != n || win_ends.len() != n || strands.len() != n {
            return Err(PyValueError::new_err("region arrays must have equal length"));
        }
        if bin_lo.len() != bin_region.len() || bin_hi.len() != bin_region.len() {
            return Err(PyValueError::new_err("bin arrays must have equal length"));
        }
        if bin_region.iter().any(|&r| r >= n) {
            return Err(PyValueError::new_err("bin_region out of range"));
        }
        let regions: Vec<RegionSpec> = (0..n)
            .map(|i| RegionSpec {
                chrom: chroms[i].clone(),
                query: RegionQuery {
                    win_start: win_starts[i],
                    win_end: win_ends[i],
                    strand: StrandFilter::from_code(strands[i]),
                },
            })
            .collect();
        let bins: Vec<Bin> = (0..bin_region.len())
            .map(|j| Bin { region: bin_region[j], lo: bin_lo[j], hi: bin_hi[j] })
            .collect();
        let res = py
            .detach(|| super::scan_bam(Path::new(&path), &regions, &bins, extension, floor, threads))
            .map_err(|e| PyIOError::new_err(format!("{path}: {e}")))?;
        Ok((res.sums, res.mapped, res.first_ref))
    }

    /// bam_first_ref(path) -> Optional[str]: reference name of the first record.
    #[pyfunction]
    fn bam_first_ref(py: Python<'_>, path: String) -> PyResult<Option<String>> {
        py.detach(|| super::first_reference(Path::new(&path)))
            .map_err(|e| PyIOError::new_err(format!("{path}: {e}")))
    }

    #[pymodule]
    fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
        m.add_function(wrap_pyfunction!(self::scan_bam, m)?)?;
        m.add_function(wrap_pyfunction!(self::bam_first_ref, m)?)?;
        m.add("__version__", env!("CARGO_PKG_VERSION"))?;
        Ok(())
    }
}
