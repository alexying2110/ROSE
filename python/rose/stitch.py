"""Region stitching (``ROSE_main.regionStitching``)."""

from __future__ import annotations

import sys
from bisect import bisect_left, bisect_right
from typing import Dict, List, Tuple

from .annotation import Annotation
from .locus import Locus, LocusIndex
from .tables import Table, read_table

#: Bucket sizes of the original LocusCollections; they only affect output order.
GFF_WINDOW = 500
TSS_WINDOW = 50


def gff_to_loci(gff: Table) -> List[Locus]:
    """``gffToLocusCollection``: name from column 3, else 9, else coordinates."""
    loci = []
    for line in gff:
        if len(line[2]) > 0:
            name = line[2]
        elif len(line[8]) > 0:
            name = line[8]
        else:
            name = "%s:%s:%s-%s" % (line[0], line[6], line[3], line[4])
        loci.append(Locus.make(line[0], line[3], line[4], line[6], name))
    return loci


def stitch_loci(loci: List[Locus], window: int) -> List[Locus]:
    """``LocusCollection.stitchCollection(window, 'both')``.

    The original grows a bounding box from each not-yet-used locus (in
    insertion order) and keeps absorbing loci within ``window`` bp of the box,
    regardless of strand. That is exactly single-linkage clustering of the
    intervals sorted by start with gap <= ``window``, so we cluster with one
    sweep. Each cluster is named after its earliest (insertion order) member,
    ``<n>_<ID>_lociStitched``, and clusters are returned in that order. A
    singleton keeps its own strand; merged loci get strand ``.``.
    """
    by_chrom: Dict[str, List[int]] = {}
    for i, lcs in enumerate(loci):
        by_chrom.setdefault(lcs.chrom, []).append(i)
    clusters: List[Tuple[int, Locus]] = []  # (seed insertion index, stitched locus)
    for members in by_chrom.values():
        members.sort(key=lambda i: loci[i].start)
        group: List[int] = []
        group_end = 0
        for i in members + [-1]:
            if i >= 0 and group and loci[i].start <= group_end + window:
                group.append(i)
                group_end = max(group_end, loci[i].end)
                continue
            if group:
                seed = min(group)
                first = loci[seed]
                name = "%s_%s_lociStitched" % (len(group), first.id)
                if len(group) == 1:
                    clusters.append((seed, first.with_id(name)))
                else:
                    start = min(loci[k].start for k in group)
                    end = max(loci[k].end for k in group)
                    clusters.append((seed, Locus(first.chrom, start, end, ".", name)))
            if i >= 0:
                group = [i]
                group_end = loci[i].end
    clusters.sort(key=lambda c: c[0])
    return [c[1] for c in clusters]


def _apply_singleton_names(bound: List[Locus], stitched: List[Locus]) -> List[Locus]:
    """Give every un-merged region its stitched name ``1_<ID>_lociStitched``."""
    by_key = {lcs.key: lcs for lcs in stitched}
    out = []
    for lcs in bound:
        s = by_key.get(lcs.key)
        out.append(s if s is not None and s.id == "1_%s_lociStitched" % lcs.id else lcs)
    return out


def _sorted_tss_by_chrom(annot: Annotation) -> Dict[str, List[int]]:
    out: Dict[str, List[int]] = {}
    for g in annot.genes.values():
        out.setdefault(g.chrom, []).append(g.tss)
    for v in out.values():
        v.sort()
    return out


def stitch_regions(
    input_gff: Table, stitch_window: int, tss_window: int, annot: Annotation, remove_tss: bool = True
) -> List[Locus]:
    """Stitch constituent regions into enhancers (``regionStitching``).

    With ``remove_tss``: drop regions fully contained in a +/- ``tss_window``
    TSS window, stitch the rest, then un-stitch any stitched region that
    overlaps the +/-50 bp TSS of more than two distinct gene names (its
    original constituents are reported instead). Returns the loci in the
    order of the original's final ``LocusCollection.getLoci()``.
    """
    print("PERFORMING REGION STITCHING", file=sys.stderr)
    bound = LocusIndex(gff_to_loci(input_gff), GFF_WINDOW).loci()

    if remove_tss:
        # A TSS window [p - w, p + w] contains [s, e] iff e - w <= p <= s + w.
        tss_by_chrom = _sorted_tss_by_chrom(annot)
        kept = []
        removed = 0
        for lcs in bound:
            tss = tss_by_chrom.get(lcs.chrom, [])
            lo, hi = lcs.end - tss_window, lcs.start + tss_window
            if bisect_right(tss, hi) > bisect_left(tss, lo):
                removed += 1
            else:
                kept.append(lcs)
        bound = kept
        print("REMOVED %s LOCI BECAUSE THEY WERE CONTAINED BY A TSS" % removed, file=sys.stderr)

    stitched = stitch_loci(bound, stitch_window)
    if not remove_tss:
        return stitched

    # The original renames a singleton by mutating the very Locus object that
    # is also stored in the bound-region collection, so if such a region is
    # later "added back" below it carries its stitched name. Mirror that.
    bound = _apply_singleton_names(bound, stitched)

    # Un-stitch regions spanning the TSSs of > 2 distinct genes.
    tss_index = LocusIndex(annot.tss_loci(50, 50), TSS_WINDOW)
    bound_index = LocusIndex(bound, GFF_WINDOW)
    fixed: List[Locus] = []
    removed = original = 0
    for lcs in stitched:
        names = {annot.genes[t.id].name for t in tss_index.overlapping(lcs)}
        if len(names) > 2:
            originals = bound_index.overlapping(lcs)
            original += len(originals)
            fixed += originals
            removed += 1
        else:
            fixed.append(lcs)
    print("REMOVED %s STITCHED LOCI BECAUSE THEY OVERLAPPED MULTIPLE TSSs" % removed, file=sys.stderr)
    print("ADDED BACK %s ORIGINAL LOCI" % original, file=sys.stderr)
    return LocusIndex(fixed, TSS_WINDOW).loci()


def read_gff(path: str) -> Table:
    return read_table(path)
