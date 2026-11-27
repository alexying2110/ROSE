"""Genomic loci and an overlap index that reproduces ``LocusCollection`` order.

The original ``LocusCollection`` (by Graham Ruby) hashes every locus into
fixed-size coordinate buckets per chromosome+strand and answers overlap
queries by walking all buckets of the query. Output order of several ROSE
tables (and floating-point summation order, and tie-breaking of the "closest
gene") depends on the order in which that walk returns loci, so
:class:`LocusIndex` reproduces it exactly while using sorted arrays instead of
buckets (the original walk over 2,000,000 buckets per 50 Mb gene query was the
main cost of the gene mapper).

Order of ``LocusCollection.getOverlap(query, 'both')``:

1. loci whose strand is compatible with the query strand (either is ``.`` or
   they are equal) come before the others (the second "antisense" pass);
2. then loci on ``+``/``.`` before loci on ``-`` (the ``+`` bucket chain is
   walked first, and ``.`` loci live on both chains);
3. then by the first bucket shared with the query, i.e.
   ``max(locus.start // window, query.start // window)``;
4. then by insertion order (bucket lists are append-only lists).

Like ``LocusCollection``, the index silently drops loci that are equal to an
earlier one (same chromosome, start, end and strand; the ID is ignored).
"""

from __future__ import annotations

from bisect import bisect_left, bisect_right
from typing import Dict, Iterable, List, NamedTuple, Sequence, Tuple

import numpy as np

_SENSES = ("+", "-", ".")


class Locus(NamedTuple):
    """A 1-based, closed interval on one strand (``.`` = both strands)."""

    chrom: str
    start: int
    end: int
    sense: str
    id: str = ""

    @classmethod
    def make(cls, chrom: str, a, b, sense: str, locus_id: str = "") -> "Locus":
        """Build a locus like ``ROSE_utils.Locus``: coordinates are sorted."""
        if sense not in _SENSES:
            raise KeyError(sense)
        a, b = int(a), int(b)
        if a > b:
            a, b = b, a
        return cls(chrom, a, b, sense, locus_id)

    @property
    def key(self) -> Tuple[str, int, int, str]:
        """Identity used by ``LocusCollection`` (the ID does not count)."""
        return (self.chrom, self.start, self.end, self.sense)

    def length(self) -> int:
        return self.end - self.start + 1

    def with_id(self, locus_id: str) -> "Locus":
        return self._replace(id=locus_id)

    def __str__(self) -> str:  # chr1(.):100-200
        return f"{self.chrom}({self.sense}):{self.start}-{self.end}"


def strand_compatible(a: str, b: str) -> bool:
    return a == "." or b == "." or a == b


class _ChromArrays:
    """Loci of one chromosome sorted by start, as numpy arrays."""

    def __init__(self, members: List[Tuple[int, Locus]]):
        members.sort(key=lambda m: m[1].start)
        self.order = np.array([m[0] for m in members], dtype=np.int64)
        self.starts = np.array([m[1].start for m in members], dtype=np.int64)
        self.ends = np.array([m[1].end for m in members], dtype=np.int64)
        self.minus = np.array([m[1].sense == "-" for m in members], dtype=bool)
        self.senses = [m[1].sense for m in members]
        self.max_len = int((self.ends - self.starts).max()) if members else 0

    def candidates(self, qs: int, qe: int) -> np.ndarray:
        """Positions (into the sorted arrays) of loci overlapping [qs, qe]."""
        lo = int(np.searchsorted(self.starts, qs - self.max_len, side="left"))
        hi = int(np.searchsorted(self.starts, qe, side="right"))
        if hi <= lo:
            return np.empty(0, dtype=np.int64)
        sel = np.arange(lo, hi)
        return sel[self.ends[lo:hi] >= qs]


class LocusIndex:
    """Read-only replacement for ``LocusCollection`` with identical semantics."""

    def __init__(self, loci: Iterable[Locus], window: int):
        self.window = window
        seen = set()
        self._loci: List[Locus] = []
        for lcs in loci:
            if lcs.key not in seen:
                seen.add(lcs.key)
                self._loci.append(lcs)
        by_chrom: Dict[str, List[Tuple[int, Locus]]] = {}
        for i, lcs in enumerate(self._loci):
            by_chrom.setdefault(lcs.chrom, []).append((i, lcs))
        self._chroms = {c: _ChromArrays(m) for c, m in by_chrom.items()}

    def __len__(self) -> int:
        return len(self._loci)

    def loci(self) -> List[Locus]:
        """All loci in insertion order (``getLoci``)."""
        return list(self._loci)

    def overlapping(self, query: Locus) -> List[Locus]:
        """``LocusCollection.getOverlap(query, 'both')``, same order."""
        arr = self._chroms.get(query.chrom)
        if arr is None:
            return []
        sel = arr.candidates(query.start, query.end)
        if sel.size == 0:
            return []
        w = self.window
        bucket = np.maximum(arr.starts[sel] // w, query.start // w)
        minus = arr.minus[sel]
        if query.sense == ".":
            second_pass = np.zeros(sel.size, dtype=bool)
        else:
            second_pass = np.array(
                [not strand_compatible(arr.senses[k], query.sense) for k in sel], dtype=bool
            )
        ins = arr.order[sel]
        perm = np.lexsort((ins, bucket, minus, second_pass))
        return [self._loci[i] for i in ins[perm]]

    def has_container(self, query: Locus) -> bool:
        """True if some locus (either strand) contains ``query``
        (``len(getContainers(query, 'both')) > 0``)."""
        arr = self._chroms.get(query.chrom)
        if arr is None:
            return False
        sel = arr.candidates(query.start, query.end)
        return bool(np.any((arr.starts[sel] <= query.start) & (arr.ends[sel] >= query.end)))


def any_in_range(sorted_vals: Sequence[int], lo: int, hi: int) -> bool:
    """True if a value v with lo <= v <= hi exists in ``sorted_vals``."""
    return bisect_right(sorted_vals, hi) > bisect_left(sorted_vals, lo)
