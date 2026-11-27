"""Command line interface: ``rose <subcommand> [args]``.

Subcommands:
    call        full pipeline: stitch regions, map reads, rank, call super-enhancers, map genes
    map-genes   assign genes to an enhancer table written by ``rose call``
    density     read density of BAMs in GFF/BED regions (the old ROSE_bamToGFF.py)
"""

from __future__ import annotations

import argparse
import glob
import os
import shutil
import signal
import sys
import time
from pathlib import Path
from typing import Callable, Iterable, List, Optional

from . import __version__
from .genome import annotation_path, normalize_genome

TOOL = "rose"


# --------------------------------------------------------------------------
# input handling
# --------------------------------------------------------------------------
def _warn(msg: str) -> None:
    print("%s: %s" % (TOOL, msg), file=sys.stderr)


def expand_inputs(items: Iterable[str], extensions: tuple) -> List[str]:
    """Expand files, globs and directories to files with a valid extension.

    Order is kept (directories and globs expand in sorted order); duplicates
    are dropped. Paths with the wrong extension are reported and skipped.
    """
    out: List[str] = []
    for item in items:
        if os.path.isdir(item):
            found = sorted(
                str(p) for p in Path(item).iterdir() if p.is_file() and p.name.endswith(extensions)
            )
            if not found:
                _warn("skipping %s: no %s files in directory" % (item, "/".join(extensions)))
            out += found
            continue
        matches = sorted(glob.glob(item)) if glob.has_magic(item) else [item]
        if not matches:
            _warn("skipping %s: no match" % item)
        for m in matches:
            if not m.endswith(extensions):
                _warn("skipping %s: expected %s" % (m, "/".join(extensions)))
            elif not os.path.isfile(m):
                _warn("skipping %s: file not found" % m)
            else:
                out.append(m)
    seen = set()
    return [p for p in out if not (p in seen or seen.add(p))]


def bam_problem(path: str) -> Optional[str]:
    """Return why ``path`` is not a usable BAM, or None if it is fine."""
    if not os.path.isfile(path):
        return "file not found"
    if not (os.path.isfile(path + ".bai") or os.path.isfile(path[:-4] + ".bai")):
        return "no .bai index (run samtools index)"
    try:
        from . import _core

        _core.bam_first_ref(path)
    except Exception as e:  # noqa: BLE001 - any failure means unusable
        return "unreadable BAM (%s)" % e
    return None


def valid_bams(items: Iterable[str]) -> List[str]:
    out = []
    for p in expand_inputs(items, (".bam",)):
        why = bam_problem(p)
        if why:
            _warn("skipping %s: %s" % (p, why))
        else:
            out.append(p)
    return out


def resolve_annotation(args: argparse.Namespace) -> str:
    if args.annotation:
        if not os.path.isfile(args.annotation):
            raise SystemExit("%s: annotation file not found: %s" % (TOOL, args.annotation))
        return args.annotation
    try:
        return annotation_path(args.genome)
    except (ValueError, FileNotFoundError) as e:
        raise SystemExit("%s: %s" % (TOOL, e))


# --------------------------------------------------------------------------
# output directory, metadata, Ctrl+C
# --------------------------------------------------------------------------
def default_out() -> str:
    return os.path.join(os.getcwd(), "%s_%s" % (time.strftime("%Y%m%dT%H%M%S"), TOOL))


def write_metadata(out: str, command: str, params: dict) -> None:
    lines = [
        "date\t%s" % time.strftime("%Y-%m-%dT%H:%M:%S"),
        "version\t%s %s" % (TOOL, __version__),
        "command\t%s" % command,
        "argv\t%s" % " ".join(sys.argv),
    ] + ["%s\t%s" % (k, v) for k, v in params.items()]
    text = "\n".join(lines) + "\n"
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "%s_METADATA.txt" % TOOL.upper()), "w") as fh:
        fh.write(text)
    sys.stderr.write(text)


def run_with_cleanup(out: str, fn: Callable[[], None]) -> int:
    """Run ``fn``; on Ctrl+C remove ``out`` if this run created it."""
    created = not os.path.exists(out)
    try:
        fn()
    except KeyboardInterrupt:
        if created and os.path.isdir(out):
            shutil.rmtree(out, ignore_errors=True)
            _warn("interrupted; removed partial output %s" % out)
        else:
            _warn("interrupted; output in %s may be incomplete" % out)
        return 130
    return 0


# --------------------------------------------------------------------------
# subcommands
# --------------------------------------------------------------------------
def cmd_call(args: argparse.Namespace) -> int:
    from .pipeline import CallConfig, run_call

    bams = valid_bams(args.bams)
    if not bams:
        _warn("no valid BAM files given")
        return 1
    if args.control:
        why = bam_problem(args.control)
        if why:
            _warn("control %s: %s" % (args.control, why))
            return 1
    if not os.path.isfile(args.regions):
        _warn("regions file not found: %s" % args.regions)
        return 1
    annot = resolve_annotation(args)
    out = args.out or default_out()
    cfg = CallConfig(
        regions=args.regions, rankby=bams[0], extra_bams=bams[1:], control=args.control,
        out=out, annotation=annot, stitch=args.stitch, tss=args.tss, threads=args.threads,
        allow_geneless=args.allow_geneless,
    )
    params = {
        "rank_by_bam": cfg.rankby, "extra_bams": ",".join(cfg.extra_bams) or "none",
        "control": cfg.control or "none", "regions": cfg.regions, "genome": args.genome,
        "annotation": annot, "stitch": cfg.stitch, "tss_exclusion": cfg.tss, "threads": cfg.threads,
        "allow_geneless": cfg.allow_geneless, "out": out,
    }
    return run_with_cleanup(out, lambda: (write_metadata(out, "call", params), run_call(cfg)))


def cmd_map_genes(args: argparse.Namespace) -> int:
    from .annotation import Annotation
    from .pipeline import write_gene_maps
    from .tables import read_table

    tables = expand_inputs(args.tables, (".txt",))
    if not tables:
        _warn("no enhancer tables given")
        return 1
    annot_path = resolve_annotation(args)
    transcribed = [l[1] for l in read_table(args.gene_list)] if args.gene_list else None
    out = args.out
    params = {
        "tables": ",".join(tables), "genome": args.genome, "annotation": annot_path,
        "gene_list": args.gene_list or "none", "names": args.names,
        "subtract_control": args.control, "allow_geneless": args.allow_geneless,
        "out": out or "next to each table",
    }

    def work() -> None:
        if out:
            write_metadata(out, "map-genes", params)
        annot = Annotation(annot_path)
        for t in tables:
            for p in write_gene_maps(
                annot, t, out_folder=out, transcribed=transcribed, by_refseq=not args.names,
                subtract_input=args.control, allow_geneless=args.allow_geneless,
                fix_names_table=args.names,
            ):
                _warn("wrote %s" % p)

    return run_with_cleanup(out, work) if out else (work() or 0)


def cmd_density(args: argparse.Namespace) -> int:
    from .density import map_bam_to_gffs
    from .pipeline import bed_to_gff
    from .tables import read_table, write_table

    bams = valid_bams(args.bams)
    if not bams:
        _warn("no valid BAM files given")
        return 1
    table = read_table(args.regions)
    if args.regions.endswith(".bed"):
        table = bed_to_gff(table)
    out = args.out or default_out()
    name = os.path.basename(args.regions).rsplit(".", 1)[0]
    params = {
        "bams": ",".join(bams), "regions": args.regions, "extension": args.extension,
        "floor": args.floor, "bins": args.bins, "sense": args.sense, "rpm": not args.raw,
        "threads": args.threads, "out": out,
    }

    def work() -> None:
        write_metadata(out, "density", params)
        for bam in bams:
            (res,) = map_bam_to_gffs(
                bam, [table], sense=args.sense, extension=args.extension, floor=args.floor,
                rpm=not args.raw, n_bins=args.bins, threads=args.threads,
            )
            path = os.path.join(out, "%s_%s_MAPPED.gff" % (name, os.path.basename(bam)))
            write_table(res, path)
            _warn("wrote %s" % path)

    return run_with_cleanup(out, work)


# --------------------------------------------------------------------------
# parser
# --------------------------------------------------------------------------
def _genome_arg(p: argparse.ArgumentParser) -> None:
    g = p.add_mutually_exclusive_group()
    g.add_argument("-g", "--genome", default="hg38", type=_genome_type,
                   help="genome build for the bundled RefSeq annotation; aliases like GRCh38 "
                        "are accepted (default: hg38)")
    g.add_argument("-a", "--annotation", metavar="FILE",
                   help="custom UCSC refGene-format annotation (overrides --genome)")


def _genome_type(value: str) -> str:
    try:
        return normalize_genome(value)
    except ValueError as e:
        raise argparse.ArgumentTypeError(str(e))


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog=TOOL, description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-V", "--version", action="version", version="%s %s" % (TOOL, __version__))
    sub = p.add_subparsers(dest="command", metavar="<subcommand>")

    c = sub.add_parser("call", help="call super-enhancers (full pipeline)",
                       description="Stitch regions, map reads, rank enhancers, call "
                                   "super-enhancers and map them to genes.")
    c.add_argument("bams", nargs="+", metavar="BAM",
                   help="BAM files, globs or directories; the first ranks enhancers, the rest "
                        "are additionally quantified")
    c.add_argument("-r", "--regions", required=True,
                   help="constituent enhancer regions (.gff, or .bed with unique names in col 4)")
    c.add_argument("-c", "--control", help="control/input BAM subtracted before ranking")
    _genome_arg(c)
    c.add_argument("-s", "--stitch", type=int, default=12500,
                   help="max distance between regions to stitch (default: 12500)")
    c.add_argument("-t", "--tss", type=int, default=2500,
                   help="exclude regions contained within +/- this many bp of a TSS; 0 disables "
                        "(default: 2500; the legacy ROSE_main.py default is 0)")
    c.add_argument("-o", "--out", help="output directory (default: ./<DATETIME>_rose)")
    c.add_argument("-@", "--threads", type=int, default=2,
                   help="BAM decompression threads (default: 2)")
    c.add_argument("--allow-geneless", action="store_true",
                   help="do not abort when an enhancer has no TSS within 50 Mb (the original "
                        "crashes; see BUGS.md)")
    c.set_defaults(func=cmd_call)

    m = sub.add_parser("map-genes", help="assign genes to enhancer tables",
                       description="Map enhancers from *_AllStitched/SuperStitched.table.txt to "
                                   "overlapping, proximal (50 kb) and closest genes.")
    m.add_argument("tables", nargs="+", metavar="TABLE",
                   help="enhancer tables (.txt) from rose call, globs or directories")
    _genome_arg(m)
    m.add_argument("-o", "--out", help="output directory (default: next to each table)")
    m.add_argument("-l", "--gene-list", metavar="FILE",
                   help="restrict to these RefSeq IDs (column 2 of a tab-separated file)")
    m.add_argument("-c", "--control", action="store_true",
                   help="subtract the control column from the signal")
    m.add_argument("-n", "--names", action="store_true",
                   help="report gene symbols instead of RefSeq IDs (fixed version of the "
                        "original's crashing default, see BUGS.md)")
    m.add_argument("--allow-geneless", action="store_true",
                   help="do not abort when an enhancer has no TSS within 50 Mb")
    m.set_defaults(func=cmd_map_genes)

    d = sub.add_parser("density", help="read density of BAMs in regions",
                       description="Per-region (or per-bin) read density, as ROSE_bamToGFF.py.")
    d.add_argument("bams", nargs="+", metavar="BAM", help="BAM files, globs or directories")
    d.add_argument("-r", "--regions", required=True, help="regions (.gff or .bed)")
    d.add_argument("-o", "--out", help="output directory (default: ./<DATETIME>_rose)")
    d.add_argument("-e", "--extension", type=int, default=200,
                   help="extend reads 3' by this many bp (default: 200)")
    d.add_argument("-f", "--floor", type=int, default=1,
                   help="ignore positions with depth <= floor (default: 1, as ROSE uses)")
    d.add_argument("-m", "--bins", type=int, default=1, help="bins per region (default: 1)")
    d.add_argument("-S", "--sense", default="both", choices=["both", "+", "-", "."],
                   help="strand of reads to count relative to the region (default: both)")
    d.add_argument("--raw", action="store_true", help="do not normalise to reads per million")
    d.add_argument("-@", "--threads", type=int, default=2,
                   help="BAM decompression threads (default: 2)")
    d.set_defaults(func=cmd_density)
    return p


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    if argv is None:
        argv = sys.argv[1:]
    if not argv:
        parser.print_usage(sys.stderr)
        sys.stderr.write(__doc__.split("\n", 2)[2])
        return 1
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help(sys.stderr)
        return 1
    signal.signal(signal.SIGINT, signal.default_int_handler)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
