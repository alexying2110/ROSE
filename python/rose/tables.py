"""Plain tab-separated table I/O with the exact quirks of the original ROSE.

The original ``parseTable`` strips the last character of every line (assumed to
be ``\\n``) and splits on the separator; ``unParseTable`` writes ``str()`` of
every cell. Output byte-identity depends on both, so they are reproduced here.
"""

from __future__ import annotations

from typing import Iterable, List, Sequence

Table = List[List[str]]


def read_table(path: str, sep: str = "\t") -> Table:
    """Read a delimited file the way ``ROSE_utils.parseTable`` does.

    Every line loses its final character (normally the newline; if the file
    does not end in a newline, the last real character of the last line is
    dropped, as in the original). Old Mac ``\\r`` line endings are honoured.
    """
    with open(path) as fh:
        lines = fh.readlines()
    if lines and lines[0].count("\r") > 0:
        lines = lines[0].split("\r")
    return [line[:-1].split(sep) for line in lines]


def format_row(row: Sequence[object], sep: str = "\t") -> str:
    return sep.join(str(x) for x in row)


def write_table(rows: Iterable[Sequence[object]], path: str, sep: str = "\t") -> None:
    """Write rows with ``str()`` formatting, one per line (``unParseTable``)."""
    with open(path, "w") as fh:
        for row in rows:
            fh.write(format_row(row, sep))
            fh.write("\n")


def uniquify(seq: Iterable) -> list:
    """Order-preserving de-duplication."""
    seen = set()
    out = []
    for item in seq:
        if item not in seen:
            seen.add(item)
            out.append(item)
    return out


def stable_order(values: Sequence, decreasing: bool = False) -> List[int]:
    """Indices that sort ``values`` stably (``ROSE_utils.order`` without None).

    Python's ``sort(reverse=True)`` keeps equal elements in their original
    order, which is what the original relied on for ties.
    """
    ix = list(range(len(values)))
    ix.sort(reverse=decreasing, key=lambda j: values[j])
    return ix
