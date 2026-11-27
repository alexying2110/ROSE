"""Read density of BAM files in GFF regions (``ROSE_bamToGFF.py``).

One streaming pass per BAM (in Rust, :mod:`rose._core`) replaces one
``samtools view`` subprocess per region plus a per-base Python pileup.
Bin boundaries, rounding and output formatting stay in Python so that the
floating-point results are bit-identical to the original.
"""

from __future__ import annotations

import math
import re
import sys
from dataclasses import dataclass, field
from typing import List, Sequence, Tuple

from . import _core
from .locus import Locus
from .tables import Table

SENSES = ("+", "-", ".", "both")


@dataclass
class _Region:
    line: List[str]
    locus: Locus  # chromosome name as queried in the BAM
    label: str  # locus string written to the output
    bins: List[Tuple[int, int]] = field(default_factory=list)  # inclusive integer ranges
    bin_size: float = 0.0


def _strand_code(sense: str, region_sense: str) -> int:
    """Strand filter for the Rust core (0 all, 1 forward reads, 2 reverse reads).

    The original splits reads into "sense" and "anti" lists; for a region on
    ``+`` sense reads are forward reads, for any other region strand (the
    original's ``gffLocus.sense == '.'`` compares a method to a string, so
    ``.`` falls into this branch too) sense reads are reverse reads.
    """
    if sense in ("both", "."):
        return 0
    forward_is_sense = region_sense == "+"
    if sense == "+":
        return 1 if forward_is_sense else 2
    return 2 if forward_is_sense else 1


def _bins(locus: Locus, n_bins: int) -> Tuple[float, List[Tuple[int, int]]]:
    """Integer positions of each bin, replicating the original float stepping.

    Bin k contains the integers x with ``i < x < i + bin_size`` (or
    ``i - bin_size < x < i`` on ``-``), intersected with
    ``start < x < end``; ``i`` advances by ``bin_size`` in floating point.
    """
    bin_size = (locus.length() - 1) / n_bins
    if bin_size == 0:
        return bin_size, []
    out = []
    lo_lim, hi_lim = locus.start + 1, locus.end - 1
    if locus.sense in ("+", ".", "both"):
        i = locus.start
        for _ in range(n_bins):
            lo, hi = i, i + bin_size
            out.append((max(math.floor(lo) + 1, lo_lim), min(math.ceil(hi) - 1, hi_lim)))
            i = i + bin_size
    else:
        i = locus.end
        for _ in range(n_bins):
            lo, hi = i - bin_size, i
            out.append((max(math.floor(lo) + 1, lo_lim), min(math.ceil(hi) - 1, hi_lim)))
            i = i - bin_size
    return bin_size, out


def first_reference(bam: str) -> str | None:
    return _core.bam_first_ref(bam)


def map_bam_to_gffs(
    bam: str,
    gffs: Sequence[Table],
    sense: str = "both",
    extension: int = 200,
    floor: int = 0,
    rpm: bool = False,
    n_bins: int = 1,
    threads: int = 2,
) -> List[Table]:
    """Return one mapped table per GFF (``mapBamToGFF`` with a fixed bin count).

    Each table has the header ``GENE_ID, locusLine, bin_1_<bam>, ...`` and one
    row per GFF line with ``round(density / MMR, 4)`` per bin, or ``NA`` for
    single-base regions.
    """
    if sense not in SENSES:
        raise ValueError("sense must be one of +, -, ., both")
    first = first_reference(bam)
    has_chr = first is not None and "chr" in first
    bam_name = bam.split("/")[-1]

    regions: List[List[_Region]] = []
    chroms, win_s, win_e, strands = [], [], [], []
    bin_region, bin_lo, bin_hi = [], [], []
    for gff in gffs:
        rs = []
        for line in gff:
            line = line[0:9]
            chrom = line[0] if has_chr else re.sub(r"chr", r"", line[0])
            locus = Locus.make(chrom, int(line[3]), int(line[4]), line[6], line[1])
            label = str(locus) if has_chr else "chr" + str(locus)
            r = _Region(line, locus, label)
            r.bin_size, r.bins = _bins(locus, n_bins)
            ri = len(chroms)
            chroms.append(chrom)
            win_s.append(locus.start - extension)
            win_e.append(locus.end + extension)
            strands.append(_strand_code(sense, locus.sense))
            for lo, hi in r.bins:
                bin_region.append(ri)
                bin_lo.append(lo)
                bin_hi.append(hi)
            rs.append(r)
        regions.append(rs)

    sums, mapped, _ = _core.scan_bam(
        bam, chroms, win_s, win_e, strands, bin_region, bin_lo, bin_hi, extension, floor, threads
    )
    mmr = round(float(mapped) / 1000000, 4) if rpm else 1
    print("using a MMR value of %s" % mmr, file=sys.stderr)

    out: List[Table] = []
    k = 0
    header = ["GENE_ID", "locusLine"] + ["bin_%d_%s" % (n, bam_name) for n in range(1, n_bins + 1)]
    for rs in regions:
        table: Table = [header]
        for r in rs:
            row = [r.locus.id, r.label]
            if not r.bins:
                row += ["NA"] * n_bins
            else:
                for _ in r.bins:
                    bin_den = float(sums[k]) / r.bin_size
                    row.append(round(bin_den / mmr, 4))
                    k += 1
            table.append(row)
        out.append(table)
    return out
