"""Genome name aliases and annotation file lookup."""

from __future__ import annotations

import os
from pathlib import Path
from typing import List, Optional

#: alias (lower case) -> canonical name
GENOME_ALIASES = {
    "hg38": "hg38", "grch38": "hg38",
    "hg19": "hg19", "grch37": "hg19",
    "hg18": "hg18", "ncbi36": "hg18",
    "mm10": "mm10", "grcm38": "mm10",
    "mm9": "mm9", "ncbim37": "mm9",
    "mm8": "mm8", "ncbim36": "mm8",
    "mm39": "mm39", "grcm39": "mm39",
    "chm13": "chm13v2", "chm13v2": "chm13v2", "chm13v2.0": "chm13v2", "t2t": "chm13v2",
    "dm6": "dm6", "bdgp6": "dm6",
}

#: Directory shipped with the repository.
PACKAGED_ANNOTATION_DIR = Path(__file__).resolve().parents[2] / "annotation"


def annotation_dirs(prefer_cwd: bool = False) -> List[Path]:
    """Directories searched for ``<genome>_refseq.ucsc``, in order.

    ``$ROSE_ANNOTATION_DIR`` always wins. The original resolved
    ``./annotation`` relative to the working directory; the compat entry
    points keep that precedence (``prefer_cwd``), the new CLI prefers the
    annotation shipped with the package.
    """
    dirs = []
    env = os.environ.get("ROSE_ANNOTATION_DIR")
    if env:
        dirs.append(Path(env))
    cwd = Path.cwd() / "annotation"
    dirs += [cwd, PACKAGED_ANNOTATION_DIR] if prefer_cwd else [PACKAGED_ANNOTATION_DIR, cwd]
    return dirs


def available_genomes(prefer_cwd: bool = False) -> List[str]:
    found = set()
    for d in annotation_dirs(prefer_cwd):
        if d.is_dir():
            found.update(p.name[: -len("_refseq.ucsc")] for p in d.glob("*_refseq.ucsc"))
    return sorted(found)


def normalize_genome(name: str) -> str:
    """Map an alias like ``GRCh38`` to its canonical name (``hg38``)."""
    key = name.lower()
    if key not in GENOME_ALIASES:
        raise ValueError(
            "unknown genome %r; valid options: %s"
            % (name, ", ".join(sorted(set(GENOME_ALIASES.values()))))
        )
    return GENOME_ALIASES[key]


def annotation_path(genome: str, prefer_cwd: bool = False) -> str:
    """Path of the RefSeq annotation for ``genome`` (an alias is fine)."""
    canon = normalize_genome(genome)
    for d in annotation_dirs(prefer_cwd):
        p = d / ("%s_refseq.ucsc" % canon)
        if p.is_file():
            return str(p)
    raise FileNotFoundError(
        "no annotation file %s_refseq.ucsc for genome %r (searched %s); genomes with "
        "annotation: %s. Use --annotation to pass a UCSC refGene-format file."
        % (canon, genome, ", ".join(map(str, annotation_dirs(prefer_cwd))),
           ", ".join(available_genomes(prefer_cwd)))
    )
