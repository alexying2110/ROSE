"""End-to-end gate on the bundled smoke data (chr22:20-26 Mb, ENCODE GM12878 H3K27ac).

Golden files in tests/data/golden_smoke were produced by the unmodified
original ROSE (stjude/ROSE d845b98). The only masked difference is the date in
"Created on <date>" written by ROSE_callSuper.R.
"""

import os
import re
import shutil
import subprocess
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
GOLDEN = os.path.join(DATA, "golden_smoke")
DATE = re.compile(rb"Created on [A-Z][a-z]{2} [0-9]{2} [0-9]{4}")


def _mask(path):
    with open(path, "rb") as fh:
        return DATE.sub(b"Created on DATE", fh.read())


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="needs R")
def test_rose_call_matches_original(tmp_path):
    shutil.copy(os.path.join(DATA, "smoke_peaks.bed"), tmp_path)
    cmd = [sys.executable, "-m", "rose.cli", "call", os.path.join(DATA, "smoke_chip.bam"),
           "-r", "smoke_peaks.bed", "-c", os.path.join(DATA, "smoke_input.bam"),
           "-g", "hg38", "-s", "12500", "-t", "2500", "-o", "out"]
    subprocess.run(cmd, cwd=tmp_path, check=True, capture_output=True)
    out = tmp_path / "out"
    golden = []
    for root, _, files in os.walk(GOLDEN):
        for f in files:
            golden.append(os.path.relpath(os.path.join(root, f), GOLDEN))
    assert len(golden) == 16
    for rel in sorted(golden):
        assert _mask(os.path.join(GOLDEN, rel)) == _mask(out / rel), rel
    assert (out / "smoke_peaks_Plot_points.png").stat().st_size > 0
    assert (out / "ROSE_METADATA.txt").exists()
