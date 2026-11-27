# map-genes

Assign genes to an enhancer table written by `rose call` (`*_AllStitched.table.txt` or
`*_SuperStitched.table.txt`). Replaces `ROSE_geneMapper.py`.

## Example Usage

```bash
rose map-genes out/sample_SuperStitched.table.txt -g hg38 -c
rose map-genes out/ -g hg19 --names -o genes/
rose map-genes out/sample_AllStitched.table.txt -a my_refGene.ucsc -l expressed.txt
```

## Arguments

Tables are positional (files, globs or directories; `.txt`).

| Flag | Meaning | Default |
|------|---------|---------|
| `-g`, `--genome` | Bundled annotation (aliases accepted). | `hg38` |
| `-a`, `--annotation` | Custom UCSC refGene-format annotation. | none |
| `-o`, `--out` | Output directory. | next to each table |
| `-l`, `--gene-list` | Only consider these RefSeq IDs (column 2 of a TSV). | all genes |
| `-c`, `--control` | Signal = ChIP − control (columns 7 − 8). | off |
| `-n`, `--names` | Report gene symbols instead of RefSeq IDs (the original's name mode crashes, BUGS.md #2). | off (RefSeq IDs, as `ROSE_main.py`) |
| `--allow-geneless` | Don't abort on enhancers without a TSS within 50 Mb. | off |
| `-h`, `--help` | Show help. | |

## Output

```
<out>/
  ROSE_METADATA.txt                 # only when -o is given
  <table>_REGION_TO_GENE.txt        # per enhancer: OVERLAP_GENES, PROXIMAL_GENES (TSS ≤ 50 kb), CLOSEST_GENE
  <table>_GENE_TO_REGION.txt        # per gene: enhancers it is near/overlaps
  <table>.table_withGENES.txt       # per enhancer: closest gene, region, signal
```

## Notes

- Closest gene = smallest distance from the enhancer centre to a TSS among overlapping
  transcripts and all TSSs within 50 Mb; ties are broken exactly as the original did.
- Genes sharing an identical TSS locus are collapsed to the first one in the annotation
  (original `LocusCollection` behaviour).

## TODOs

- GTF input for custom annotations.
