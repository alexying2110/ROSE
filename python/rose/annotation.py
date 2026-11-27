"""RefSeq (UCSC table format) gene annotation, as ROSE reads it."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List

from .locus import Locus
from .tables import Table, read_table


@dataclass(frozen=True)
class Gene:
    """First occurrence of a RefSeq ID in the annotation (``startDict`` entry)."""

    refseq: str
    chrom: str
    sense: str
    tss: int
    name: str


class Annotation:
    """Parsed ``<genome>_refseq.ucsc`` file.

    Columns used: 1 name (RefSeq ID), 2 chrom, 3 strand, 4 txStart, 5 txEnd,
    12 name2 (gene symbol). The first line is a header. When an ID occurs on
    several lines, gene-level attributes come from its first line, while
    transcript-level queries use every line (as in the original).
    """

    def __init__(self, path: str):
        self.path = path
        self.table: Table = read_table(path)
        self.genes: Dict[str, Gene] = {}
        for line in self.table[1:]:
            ref = line[1]
            if ref in self.genes:
                continue
            sense = line[3]
            # getTSSs(): txStart for +, txEnd for -, nothing for other strands
            # (which would crash later in the original, as here).
            tss = int(line[4]) if sense == "+" else int(line[5]) if sense == "-" else None
            self.genes[ref] = Gene(ref, line[2], sense, tss, line[12])  # type: ignore[arg-type]

    def tss_loci(self, upstream: int, downstream: int) -> List[Locus]:
        """``makeTSSLocus`` for every gene, in first-occurrence order."""
        loci = []
        for g in self.genes.values():
            if g.sense == "-":
                loci.append(Locus.make(g.chrom, g.tss - downstream, g.tss + upstream, "-", g.refseq))
            else:
                loci.append(Locus.make(g.chrom, g.tss - upstream, g.tss + downstream, "+", g.refseq))
        return loci

    def transcript_loci(self) -> List[Locus]:
        """``makeTranscriptCollection(annot, 0, 0)``: one locus per table line."""
        return [
            Locus.make(line[2], int(line[4]), int(line[5]), line[3], line[1])
            for line in self.table[1:]
            if line[1] in self.genes
        ]
