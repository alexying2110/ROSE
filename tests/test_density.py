"""Density mapping edge cases against a brute-force model of the original."""

import math

from rose.density import _bins, _strand_code
from rose.locus import Locus


def test_bins_single_bin_is_open_interval():
    _, bins = _bins(Locus.make("chr1", 100, 200, "."), 1)
    assert bins == [(101, 199)]


def test_bins_zero_size_region_is_na():
    size, bins = _bins(Locus.make("chr1", 100, 100, "."), 1)
    assert size == 0 and bins == []


def test_bins_follow_float_stepping():
    loc = Locus.make("chr1", 1000, 1100, "+")
    size, bins = _bins(loc, 3)
    i = 1000
    for lo, hi in bins:
        xs = [x for x in range(1000, 1101) if i < x < i + size and 1000 < x < 1100]
        assert (lo, hi) == (min(xs), max(xs))
        i += size
    _, rev = _bins(Locus.make("chr1", 1000, 1100, "-"), 3)
    assert rev[0][1] == 1099 and math.isclose(rev[-1][0], 1001)


def test_strand_codes():
    assert _strand_code("both", "+") == 0
    assert _strand_code("+", "+") == 1 and _strand_code("+", ".") == 2
    assert _strand_code("-", "+") == 2 and _strand_code("-", "-") == 1
