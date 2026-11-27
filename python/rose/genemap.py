"""Assign enhancers to genes (``ROSE_geneMapper.py``)."""

from __future__ import annotations

from collections import defaultdict
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .annotation import Annotation
from .locus import Locus, LocusIndex
from .tables import Table, read_table, stable_order, uniquify

TRANSCRIPT_WINDOW = 500
TSS_WINDOW = 50
PROXIMAL_BP = 50_000
DISTAL_BP = 50_000_000
#: The enhancer tables written by ROSE_callSuper.R have 5 comment lines.
HEADER_ROW = 5


class NoGeneError(RuntimeError):
    """An enhancer has no TSS within 50 Mb (the original crashes here)."""


class _TssPositions:
    """TSS loci (point loci, deduplicated like LocusCollection) per chromosome."""

    def __init__(self, tss_loci: List[Locus]):
        index = LocusIndex(tss_loci, TSS_WINDOW)
        by_chrom: Dict[str, List[Tuple[int, Locus]]] = defaultdict(list)
        for i, lcs in enumerate(index.loci()):
            by_chrom[lcs.chrom].append((i, lcs))
        self.index = index
        self.arrays = {}
        for chrom, members in by_chrom.items():
            members.sort(key=lambda m: m[1].start)
            self.arrays[chrom] = (
                np.array([m[1].start for m in members], dtype=np.int64),
                np.array([m[1].sense == "-" for m in members], dtype=bool),
                np.array([m[0] for m in members], dtype=np.int64),
                [m[1].id for m in members],
            )


def _closest_gene(
    center: float,
    overlapping: List[str],
    proximal: List[str],
    tss: _TssPositions,
    enhancer: Locus,
    annot: Annotation,
) -> Optional[str]:
    """First gene at minimal |center - TSS| in ``overlapping + proximal + distal``.

    ``distal`` is every (deduplicated) TSS within 50 Mb, listed in
    ``LocusCollection.getOverlap`` order. Instead of materialising that list
    (up to thousands of genes per enhancer) we find the minimal distance and
    only order the tied candidates.
    """
    arr = tss.arrays.get(enhancer.chrom)
    qs, qe = enhancer.start - DISTAL_BP, enhancer.end + DISTAL_BP
    distal_ids: List[str] = []
    distal_dist = np.empty(0)
    if arr is not None:
        starts, minus, ins, ids = arr
        lo = int(np.searchsorted(starts, qs, side="left"))
        hi = int(np.searchsorted(starts, qe, side="right"))
        sel = np.arange(lo, hi)
        # a TSS locus starts at its gene's (first-occurrence) TSS
        distal_dist = np.abs(center - starts[sel].astype(np.float64))
    candidates = [(abs(center - annot.genes[g].tss), g) for g in overlapping + proximal]
    best = min([d for d, _ in candidates] + ([float(distal_dist.min())] if distal_dist.size else []), default=None)
    if best is None:
        return None
    for d, g in candidates:
        if d == best:
            return g
    starts, minus, ins, ids = arr  # type: ignore[misc]
    tied = sel[distal_dist == best]
    bucket = np.maximum(starts[tied] // TSS_WINDOW, qs // TSS_WINDOW)
    perm = np.lexsort((ins[tied], bucket, minus[tied]))
    return ids[int(tied[perm[0]])]


class GeneIndex:
    """Transcript and TSS indexes of the (optionally restricted) gene set."""

    def __init__(self, annot: Annotation, transcribed: Optional[Sequence[str]] = None):
        genes = annot.genes
        refs = list(transcribed) if transcribed is not None else list(genes.keys())
        wanted = set(refs)
        self.transcripts = LocusIndex(
            [t for t in annot.transcript_loci() if t.id in wanted], TRANSCRIPT_WINDOW
        )
        tss_loci = []
        for ref in refs:
            g = genes[ref]
            tss_loci.append(Locus.make(g.chrom, g.tss, g.tss, "-" if g.sense == "-" else "+", ref))
        self.tss = _TssPositions(tss_loci)


#: Last built index: (annotation object, gene list, index). Holding the
#: annotation reference makes the identity check safe.
_last_index: List[tuple] = []


def gene_index(annot: Annotation, transcribed: Optional[Sequence[str]] = None) -> GeneIndex:
    """Build (once per annotation and gene list) the indexes used for gene mapping."""
    genes = tuple(transcribed) if transcribed is not None else None
    if not (_last_index and _last_index[0] is annot and _last_index[1] == genes):
        _last_index[:] = [annot, genes, GeneIndex(annot, transcribed)]
    return _last_index[2]


def map_enhancers_to_genes(
    annot: Annotation,
    enhancer_table: Table,
    transcribed: Optional[Sequence[str]] = None,
    unique_genes: bool = True,
    by_refseq: bool = False,
    subtract_input: bool = False,
    allow_geneless: bool = False,
    fix_names_table: bool = False,
) -> Tuple[Table, Table, Table]:
    """Return (REGION_TO_GENE, GENE_TO_REGION, table_withGENES) tables.

    * overlapping genes: transcripts overlapping the enhancer;
    * proximal genes: TSS within 50 kb of the enhancer (minus overlapping);
    * closest gene: smallest distance from the enhancer centre to a TSS.

    If an enhancer has no TSS within 50 Mb the original crashes; we raise
    :class:`NoGeneError` unless ``allow_geneless`` (then the gene fields are
    left empty and the enhancer is skipped in table_withGENES).

    With ``by_refseq=False`` the original crashes building table_withGENES
    (it looks a gene *name* up in a RefSeq-keyed dict); that KeyError is kept
    unless ``fix_names_table``, which writes the closest gene's name and ID.
    """
    genes = annot.genes
    gi = gene_index(annot, transcribed)
    transcripts, tss = gi.transcripts, gi.tss

    head = enhancer_table[HEADER_ROW]
    region_to_gene: Table = [head[0:6] + ["OVERLAP_GENES", "PROXIMAL_GENES", "CLOSEST_GENE"] + head[-2:]]
    gene_to_region: Table = [["GENE_NAME", "REFSEQ_ID", "PROXIMAL_STITCHED_PEAKS"]]
    with_genes: Table = [["GENE_NAME", "REFSEQ_ID", "PROXIMAL_STITCHED_PEAKS", "SIGNAL"]]
    overlapping_by_gene: Dict[str, List[str]] = defaultdict(list)
    proximal_by_gene: Dict[str, List[str]] = defaultdict(list)
    overall: List[str] = []

    for line in enhancer_table[HEADER_ROW + 1 :]:
        enhancer_string = "%s:%s-%s" % (line[1], line[2], line[3])
        signal = int(float(line[6]))
        if subtract_input:
            signal = int(float(line[6]) - float(line[7]))
        enhancer = Locus.make(line[1], line[2], line[3], ".", line[0])

        overlapping = uniquify(t.id for t in transcripts.overlapping(enhancer))
        search = Locus.make(enhancer.chrom, enhancer.start - PROXIMAL_BP, enhancer.end + PROXIMAL_BP, ".")
        proximal = uniquify(t.id for t in tss.index.overlapping(search))
        center = (int(line[2]) + int(line[3])) / 2
        closest = _closest_gene(center, overlapping, proximal, tss, enhancer, annot)
        proximal = [g for g in proximal if g not in set(overlapping)]

        if closest is None and not allow_geneless:
            raise NoGeneError(
                "no TSS within 50 Mb of %s (%s); the original ROSE crashes here. "
                "Use --allow-geneless to report it with empty gene fields." % (line[0], enhancer_string)
            )

        row = line[0:6]
        if by_refseq:
            row.append(",".join(uniquify(overlapping)))
            row.append(",".join(uniquify(proximal)))
            row.append(closest or "")
        else:
            row.append(",".join(uniquify(genes[g].name for g in overlapping)))
            row.append(",".join(uniquify(genes[g].name for g in proximal)))
            row.append(genes[closest].name if closest else "")
        if closest is not None:
            # The original looks up startDict[closestGene] here, which only
            # works in RefSeq mode; in name mode it raises KeyError (see BUGS.md).
            closest_key = closest if (by_refseq or fix_names_table) else genes[closest].name
            with_genes.append([genes[closest_key].name, closest_key, enhancer_string, signal])
        row += line[-2:]
        region_to_gene.append(row)

        overall += overlapping
        for g in overlapping:
            overlapping_by_gene[g].append(enhancer_string)
        overall += proximal
        for g in proximal:
            proximal_by_gene[g].append(enhancer_string)

    overall = uniquify(overall)
    used = set()
    for i in stable_order([genes[g].name for g in overall]):
        ref = overall[i]
        name = genes[ref].name
        if name in used and unique_genes:
            continue
        used.add(name)
        gene_to_region.append([name, ref, ",".join(proximal_by_gene[ref] + overlapping_by_gene[ref])])

    order = stable_order([int(r[-2]) for r in region_to_gene[1:]])
    region_to_gene = [region_to_gene[0]] + [region_to_gene[i + 1] for i in order]
    return region_to_gene, gene_to_region, with_genes


def read_enhancer_table(path: str) -> Table:
    return read_table(path)
