# ROSE bench results (GM12878 H3K27ac chr1, 4,841 peaks, full BAMs)

## Original (stjude/ROSE d845b98), stages run sequentially; 5 runs

| stage | median s | runs | max RSS |
|---|---|---|---|
| stitch | 3.9 | 5, 4, 3, 13, 3 | 537 MB |
| bamToGFF_stitched_GM12878_H3K27ac_rep1.bam | 114.7 | 117, 118, 94, 115, 112 | 53 MB |
| bamToGFF_peaks_GM12878_H3K27ac_rep1.bam | 372.5 | 373, 379, 293, 386, 258 | 24 MB |
| bamToGFF_stitched_GM12878_input_rep1.bam | 85.4 | 99, 95, 57, 85, 56 | 39 MB |
| bamToGFF_peaks_GM12878_input_rep1.bam | 287.9 | 327, 319, 167, 288, 200 | 17 MB |
| mapCollection | 3.3 | 7, 4, 2, 3, 2 | 538 MB |
| callSuper | 0.6 | 1, 1, 0, 1, 0 | 92 MB |
| geneMapper_super | 127.0 | 203, 110, 55, 127, 130 | 598 MB |
| geneMapper_all | 336.2 | 602, 336, 197, 508, 318 | 600 MB |
| **total** | **1365** | 1734, 1365, 869, 1527, 1082 | |

## New (`rose call`, end to end incl. R), 3 runs right after original r4 and 3 after r5

wall: 8.33, 6.59, 5.61, 4.24, 4.66, 4.05 s; median **5.13 s**; peak RSS 248-277 MB

Speedup (median vs median): **266x** compute. Original `ROSE_main.py` end-to-end wall (4 parallel bamToGFF jobs + fixed sleeps): 1,175 s.

All original runs reproduced the golden outputs (15/15 'same'). Machine shared with other agents; load varied strongly (r1-r2 load avg 100-170).
