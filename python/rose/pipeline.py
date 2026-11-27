"""The full ROSE run (``ROSE_main.py``): stitch, map, rank, map genes."""

from __future__ import annotations

import os
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

from .annotation import Annotation
from .density import map_bam_to_gffs
from .genemap import map_enhancers_to_genes
from .locus import Locus, LocusIndex
from .regionmap import region_map_table
from .stitch import GFF_WINDOW, gff_to_loci, stitch_regions
from .tables import Table, read_table, write_table

R_SCRIPT = Path(__file__).with_name("ROSE_callSuper.R")

#: Parameters the original hard-codes for its bamToGFF calls.
EXTENSION = 200
FLOOR = 1
N_BINS = 1


@dataclass
class CallConfig:
    regions: str
    rankby: str
    out: str
    annotation: str
    control: Optional[str] = None
    extra_bams: List[str] = field(default_factory=list)
    stitch: int = 12500
    tss: int = 0
    threads: int = 2
    allow_geneless: bool = False
    rscript: str = "Rscript"


def _log(msg: str) -> None:
    print("[rose %s] %s" % (time.strftime("%H:%M:%S"), msg), file=sys.stderr, flush=True)


def _folder(path: str) -> str:
    """``formatFolder``: ensure a trailing slash and that the folder exists."""
    if not path.endswith("/"):
        path += "/"
    os.makedirs(path, exist_ok=True)
    return path


def bed_to_gff(bed: Table) -> Table:
    """``bedToGFF``: name from column 4, score from column 5, strand '.'."""
    return [[l[0], l[3], "", l[1], l[2], l[4], ".", "", l[3]] for l in bed]


def loci_to_gff(loci: List[Locus]) -> Table:
    """``locusCollectionToGFF``."""
    return [[l.chrom, l.id, "", l.start, l.end, "", l.sense, "", l.id] for l in loci]


def run_call(cfg: CallConfig) -> Dict[str, str]:
    """Run the whole pipeline; returns a dict of the main output paths.

    Output names and layout are identical to the original ``ROSE_main.py``.
    """
    t0 = time.time()
    out = _folder(cfg.out)
    gff_folder = _folder(out + "gff/")
    mapped_folder = _folder(out + "mappedGFF/")

    # --- input regions -----------------------------------------------------
    ext = cfg.regions.split(".")[-1]
    if ext == "bed":
        name = cfg.regions.split("/")[-1][0:-4]
        input_gff_file = "%s%s.gff" % (gff_folder, name)
        write_table(bed_to_gff(read_table(cfg.regions)), input_gff_file)
    else:
        if ext != "gff":
            _log("WARNING: INPUT FILE DOES NOT END IN .gff or .bed. ASSUMING .gff FILE FORMAT")
        input_gff_file = cfg.regions
        shutil.copy(cfg.regions, gff_folder)
    input_gff = read_table(input_gff_file)
    input_name = input_gff_file.split("/")[-1].split(".")[0]

    bams = [cfg.rankby] + ([cfg.control] if cfg.control else []) + list(cfg.extra_bams)
    remove_tss = cfg.tss != 0

    # --- stitching -----------------------------------------------------------
    _log("loading annotation %s" % cfg.annotation)
    annot = Annotation(cfg.annotation)
    _log("stitching %d regions (stitch=%d, tss=%d)" % (len(input_gff), cfg.stitch, cfg.tss))
    stitched = stitch_regions(input_gff, cfg.stitch, cfg.tss, annot, remove_tss)
    suffix = "_TSS_DISTAL" if remove_tss else ""
    stitched_name = "%s_%sKB_STITCHED%s" % (input_name, cfg.stitch / 1000, suffix)
    stitched_gff_file = "%s%s.gff" % (gff_folder, stitched_name)
    write_table(loci_to_gff(stitched), stitched_gff_file)
    _log("%d stitched regions -> %s" % (len(stitched), stitched_gff_file))

    # --- read density ----------------------------------------------------------
    stitched_gff = read_table(stitched_gff_file)
    mapped: Dict[str, Table] = {}
    for bam in bams:
        if bam in mapped:
            continue  # the original maps duplicate BAMs twice into the same file
        bam_name = bam.split("/")[-1]
        _log("mapping reads from %s" % bam)
        tables = map_bam_to_gffs(
            bam, [stitched_gff, input_gff], extension=EXTENSION, floor=FLOOR, rpm=True,
            n_bins=N_BINS, threads=cfg.threads,
        )
        write_table(tables[0], "%s%s_%s_MAPPED.gff" % (mapped_folder, stitched_name, bam_name))
        write_table(tables[1], "%s%s_%s_MAPPED.gff" % (mapped_folder, input_name, bam_name))
        # mapCollection re-reads the stitched table from disk: keep string cells
        mapped[bam] = [[str(x) for x in row] for row in tables[0]]

    # --- region map --------------------------------------------------------------
    region_map_file = out + stitched_name + "_REGION_MAP.txt"
    reference = LocusIndex(gff_to_loci(input_gff), GFF_WINDOW)
    table = region_map_table(
        stitched, reference, [b.split("/")[-1] for b in bams], [mapped[b] for b in bams]
    )
    write_table(table, region_map_file)
    _log("region map -> %s" % region_map_file)

    # --- super-enhancer cutoff (R) ---------------------------------------------
    control_name = cfg.control.split("/")[-1] if cfg.control else "NONE"
    cmd = [cfg.rscript, str(R_SCRIPT), out, region_map_file, input_name, control_name]
    _log("calling super-enhancers: %s" % " ".join(cmd))
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        sys.stderr.write(res.stdout)
        raise RuntimeError("ROSE_callSuper.R failed with exit code %d" % res.returncode)

    # --- gene mapping ----------------------------------------------------------------
    outputs = {"region_map": region_map_file, "stitched_gff": stitched_gff_file}
    for kind in ("SuperStitched", "AllStitched"):
        table_file = "%s/%s_%s.table.txt" % (out, input_name, kind)
        outputs[kind] = table_file
        write_gene_maps(
            annot, table_file, by_refseq=True, subtract_input=bool(cfg.control),
            allow_geneless=cfg.allow_geneless,
        )
    _log("done in %.1f s; results in %s" % (time.time() - t0, out))
    return outputs


def write_gene_maps(
    annot: Annotation,
    table_file: str,
    out_folder: Optional[str] = None,
    transcribed: Optional[List[str]] = None,
    by_refseq: bool = False,
    subtract_input: bool = False,
    allow_geneless: bool = False,
    fix_names_table: bool = False,
) -> List[str]:
    """``ROSE_geneMapper.py`` for one enhancer table; returns the written paths."""
    if out_folder is None:
        out_folder = "/".join(table_file.split("/")[0:-1]) + "/"
    else:
        out_folder = _folder(out_folder)
    region_to_gene, gene_to_region, with_genes = map_enhancers_to_genes(
        annot, read_table(table_file), transcribed=transcribed, unique_genes=True,
        by_refseq=by_refseq, subtract_input=subtract_input, allow_geneless=allow_geneless,
        fix_names_table=fix_names_table,
    )
    base = table_file.split("/")[-1].split(".")[0]
    paths = [
        "%s%s_REGION_TO_GENE.txt" % (out_folder, base),
        "%s%s_GENE_TO_REGION.txt" % (out_folder, base),
        "%s%s.table_withGENES.txt" % (out_folder, base),
    ]
    for t, p in zip((region_to_gene, gene_to_region, with_genes), paths):
        write_table(t, p)
    return paths
