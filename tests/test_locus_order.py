"""Property tests: LocusIndex / stitch_loci against the original LocusCollection."""

import os
import random
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "reference"))
import ROSE_utils_orig as orig  # noqa: E402

from rose.locus import Locus, LocusIndex  # noqa: E402
from rose.stitch import stitch_loci  # noqa: E402


def random_loci(rng, n, span=20000, max_len=800, senses="+-."):
    out = []
    for i in range(n):
        s = rng.randrange(0, span)
        out.append(Locus.make(rng.choice(["chr1", "chr2"]), s, s + rng.randrange(0, max_len),
                              rng.choice(senses), "L%d" % i))
    # a few exact duplicates (different IDs) exercise LocusCollection de-duplication
    out += [l.with_id(l.id + "dup") for l in rng.sample(out, min(5, len(out)))]
    rng.shuffle(out)
    return out


def to_orig(l):
    return orig.Locus(l.chrom, l.start, l.end, l.sense, l.id)


@pytest.mark.parametrize("seed", range(20))
@pytest.mark.parametrize("window", [50, 500])
def test_overlap_order_matches_locuscollection(seed, window):
    rng = random.Random(seed)
    loci = random_loci(rng, 300)
    ref = orig.LocusCollection([to_orig(l) for l in loci], window)
    new = LocusIndex(loci, window)
    assert [l.id for l in new.loci()] == [l.ID() for l in ref.getLoci()]
    for _ in range(100):
        s = rng.randrange(-1000, 21000)
        q = Locus.make(rng.choice(["chr1", "chr2", "chr3"]), s, s + rng.randrange(0, 5000),
                       rng.choice("+-."))
        want = [l.ID() for l in ref.getOverlap(to_orig(q), "both")]
        assert [l.id for l in new.overlapping(q)] == want
        assert new.has_container(q) == (len(ref.getContainers(to_orig(q), "both")) > 0)


@pytest.mark.parametrize("seed", range(20))
@pytest.mark.parametrize("window", [0, 1, 500, 12500])
def test_stitching_matches_stitchcollection(seed, window):
    rng = random.Random(seed)
    loci = LocusIndex(random_loci(rng, 200, span=200000, max_len=3000), 500).loci()
    ref = orig.LocusCollection([to_orig(l) for l in loci], 500).stitchCollection(window, "both")
    want = [(l.chr(), l.start(), l.end(), l.sense(), l.ID()) for l in ref.getLoci()]
    got = [(l.chrom, l.start, l.end, l.sense, l.id) for l in stitch_loci(loci, window)]
    assert got == want
