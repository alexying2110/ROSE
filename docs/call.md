# call

Run the full ROSE pipeline: stitch constituent enhancer regions, measure read density in
the ChIP (and control) BAMs, rank stitched enhancers, call super-enhancers at the
hockey-stick inflection point (R), and assign genes. Outputs are byte-identical to
`ROSE_main.py` (stjude/ROSE) apart from the run date.

## Example Usage

```bash
rose call H3K27ac.bam -r peaks.bed -c input.bam -g hg38
rose call H3K27ac.bam MED1.bam -r peaks.gff -c input.bam -g GRCh37 -s 12500 -t 2500 -o se_out
rose call bams/ -r peaks.bed -g mm10 -t 0          # first BAM (sorted) ranks, the rest are quantified
```

## Arguments

BAMs are positional (files, globs or directories). They must be coordinate-sorted and have a
`.bai` index; invalid inputs are dropped with a one-line message. The **first** BAM ranks
enhancers; additional BAMs only get a signal column.

| Flag | Meaning | Default |
|------|---------|---------|
| `-r`, `--regions` | Constituent regions: GFF (col 1 chrom, 2 ID, 4 start, 5 end, 7 strand, 9 ID) or BED (unique names in col 4). | required |
| `-c`, `--control` | Control/input BAM; its signal is subtracted before ranking. | none |
| `-g`, `--genome` | Genome of the bundled RefSeq annotation. Aliases: hg38/grch38, hg19/grch37, hg18, mm10/grcm38, mm9, mm8. | `hg38` |
| `-a`, `--annotation` | Custom UCSC refGene-format annotation (overrides `-g`). | none |
| `-s`, `--stitch` | Max gap (bp) between regions that are stitched. | `12500` |
| `-t`, `--tss` | Drop regions contained in ±t bp of a TSS and un-stitch enhancers spanning >2 TSSs; `0` disables. | `2500` (legacy `ROSE_main.py`: `0`) |
| `-o`, `--out` | Output directory. | `./<YYYYmmddTHHMMSS>_rose` |
| `-@`, `--threads` | BGZF decompression threads per BAM. | `2` |
| `--allow-geneless` | Don't abort when an enhancer has no TSS within 50 Mb (the original crashes; BUGS.md #1). | off |
| `-h`, `--help` | Show help. | |

## Output

```
<out>/
  ROSE_METADATA.txt                               # date, version, inputs, resolved parameters
  gff/
    <input>.gff                                   # input (BED converted to GFF)
    <input>_12.5KB_STITCHED[_TSS_DISTAL].gff      # stitched enhancers
  mappedGFF/
    <stitched>_<bam>_MAPPED.gff                   # density per stitched enhancer, per BAM
    <input>_<bam>_MAPPED.gff                      # density per input region, per BAM
  <stitched>_REGION_MAP.txt                       # enhancer x BAM signal table
  <input>_AllStitched.table.txt                   # all enhancers, ranked, isSuper column
  <input>_SuperStitched.table.txt                 # super-enhancers only
  <input>_Stitched_withSuper.bed                  # UCSC tracks (all / super)
  <input>_Plot_points.png                         # hockey-stick plot
  <input>_{All,Super}Stitched_REGION_TO_GENE.txt  # enhancer -> overlap/proximal/closest genes (RefSeq IDs)
  <input>_{All,Super}Stitched_GENE_TO_REGION.txt  # gene -> enhancers
  <input>_{All,Super}Stitched.table_withGENES.txt # closest gene + signal per enhancer
```

## Notes

- Signal = reads extended to 200 bp, depth summed over bases with depth ≥ 2 inside the region,
  normalised to reads per million mapped reads (`samtools flagstat` "mapped"). See BUGS.md #7
  for the exact (quirky) read model, which is kept for compatibility.
- One streaming pass per BAM (Rust core) replaces one `samtools view` per region.
- The super-enhancer cutoff still runs in R (`ROSE_callSuper.R`, unchanged): `Rscript` must be on PATH.
- chrY enhancers are dropped from the ranking, as in the original.
- On Ctrl+C the output directory is removed if this run created it.

## TODOs

- Port the R cutoff (`optimize()`-based tangent search) to Python once it can be proven identical.
- Accept CRAM.
- Optional `--fix` switches for the read-model quirks in BUGS.md.
