"""Per-enhancer signal table (``ROSE_main.mapCollection``)."""

from __future__ import annotations

import sys
from collections import defaultdict
from typing import Dict, List, Sequence

from .locus import Locus, LocusIndex
from .tables import Table, stable_order

MAPPED_WINDOW = 500


def _stitch_count(locus_id: str) -> int:
    try:
        return int(locus_id.split("_")[0])
    except ValueError:
        return 1


def region_map_table(
    stitched: Sequence[Locus],
    reference: LocusIndex,
    bam_names: Sequence[str],
    mapped_tables: Sequence[Table],
) -> Table:
    """Build the ``*_REGION_MAP.txt`` table.

    Rows are the stitched loci (chrY dropped) sorted by length, longest first
    (ties keep stitched order). ``CONSTITUENT_SIZE`` is the summed length of
    the input regions overlapping each row; then one column per BAM holding
    the total signal (density x length) of the mapped regions overlapping the
    row, accumulated in ``LocusCollection`` order so float sums match.
    """
    loci = [lcs for lcs in stitched if lcs.chrom != "chrY"]
    order = stable_order([lcs.length() for lcs in loci], decreasing=True)
    table: Table = [["REGION_ID", "CHROM", "START", "STOP", "NUM_LOCI", "CONSTITUENT_SIZE"]]
    for i in order:
        lcs = loci[i]
        size = sum(r.length() for r in reference.overlapping(lcs))
        table.append([lcs.id, lcs.chrom, lcs.start, lcs.end, _stitch_count(lcs.id), size])

    for bam_name, mapped in zip(bam_names, mapped_tables):
        signal: Dict[str, float] = defaultdict(float)
        mapped_loci: List[Locus] = []
        for line in mapped[1:]:
            line = [str(x) for x in line]
            chrom = line[1].split("(")[0]
            coords = line[1].split(":")[-1].split("-")
            start, end = int(coords[0]), int(coords[1])
            mapped_loci.append(Locus.make(chrom, start, end, ".", line[0]))
            try:
                signal[line[0]] = float(line[2]) * abs(end - start)
            except ValueError:
                print("WARNING NO SIGNAL FOR LINE:\n%s" % line, file=sys.stderr)
        index = LocusIndex(mapped_loci, MAPPED_WINDOW)
        table[0].append(bam_name)
        for row in table[1:]:
            total = 0.0
            for region in index.overlapping(Locus.make(row[1], row[2], row[3], ".")):
                total += signal[region.id]
            row.append(total)
    return table
