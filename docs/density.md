# density

Read density of BAMs in regions; replaces `ROSE_bamToGFF.py` (same numbers, one pass per BAM).

## Example Usage

```bash
rose density chip.bam input.bam -r peaks.gff -o dens/
rose density bams/ -r regions.bed -m 50 --raw
```

## Arguments

| Flag | Meaning | Default |
|------|---------|---------|
| `BAM...` | BAMs (files, globs, directories); sorted + indexed. | required |
| `-r`, `--regions` | GFF or BED regions. | required |
| `-o`, `--out` | Output directory. | `./<DATETIME>_rose` |
| `-e`, `--extension` | Extend reads 3' by this many bp. | `200` |
| `-f`, `--floor` | Ignore bases with depth ≤ floor. | `1` (as `ROSE_main.py`; legacy `ROSE_bamToGFF.py` default is 0) |
| `-m`, `--bins` | Equal-width bins per region. | `1` |
| `-S`, `--sense` | Reads to count relative to region strand: `both`, `+`, `-`, `.`. | `both` |
| `--raw` | Don't normalise to reads per million. | off |
| `-@`, `--threads` | BGZF decompression threads. | `2` |
| `-h`, `--help` | Show help. | |

## Output

```
<out>/
  ROSE_METADATA.txt
  <regions>_<bam>_MAPPED.gff   # GENE_ID, locusLine, bin_1_<bam> ... (density per bp, RPM)
```

## Notes

- Regions of a single base get `NA`.
- Exact semantics (read length = len(SEQ), samtools fetch window ±extension) in BUGS.md #7–8.

## TODOs

- bigWig output.
