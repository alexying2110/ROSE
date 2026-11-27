"""Legacy entry points: ``ROSE_main.py``, ``ROSE_geneMapper.py``, ``ROSE_bamToGFF.py``.

Same flags as the original scripts, implemented on top of the new package.
They print a one-line deprecation note pointing at the ``rose`` CLI.
Behavioural differences from the original (all documented in BUGS.md):
no fixed sleeps/polling, BAMs are mapped in-process, and the annotation falls
back to the copy shipped with the package if ``./annotation`` is missing.
"""

from __future__ import annotations

import sys
from optparse import OptionParser

from .genome import annotation_path


def _deprecated(old: str, new: str) -> None:
    print("NOTE: %s is deprecated; use `%s` (see docs/)." % (old, new), file=sys.stderr)


def _legacy_annotation(genome, custom):
    if custom:
        print("USING CUSTOM GENOME %s AS THE GENOME FILE" % custom)
        return custom
    print("USING %s AS THE GENOME" % genome)
    # the original only knew these builds (KeyError otherwise)
    if genome.upper() not in ("HG18", "MM9", "HG19", "HG38", "MM8", "MM10"):
        raise KeyError(genome.upper())
    return annotation_path(genome.lower(), prefer_cwd=True)


def rose_main(argv=None) -> int:
    _deprecated("ROSE_main.py", "rose call")
    from .pipeline import CallConfig, run_call

    usage = ("usage: %prog [options] -g [GENOME] -i [INPUT_REGION_GFF] -r [RANKBY_BAM_FILE] "
             "-o [OUTPUT_FOLDER] [OPTIONAL_FLAGS]")
    p = OptionParser(usage=usage)
    p.add_option("-i", "--i", dest="input", nargs=1, default=None,
                 help="Enter a .gff or .bed file of binding sites used to make enhancers")
    p.add_option("-r", "--rankby", dest="rankby", nargs=1, default=None,
                 help="bamfile to rank enhancer by")
    p.add_option("-o", "--out", dest="out", nargs=1, default=None, help="Enter an output folder")
    p.add_option("-g", "--genome", dest="genome", default=None,
                 help="Enter the genome build (MM9,MM8,HG18,HG19,HG38)")
    p.add_option("--custom", dest="custom_genome", default=None,
                 help="Enter the custom genome annotation refseq.ucsc")
    p.add_option("-b", "--bams", dest="bams", nargs=1, default=None,
                 help="Enter a comma separated list of additional bam files to map to")
    p.add_option("-c", "--control", dest="control", nargs=1, default=None,
                 help="bamfile to rank enhancer by")
    p.add_option("-s", "--stitch", dest="stitch", nargs=1, default=12500,
                 help="Enter a max linking distance for stitching")
    p.add_option("-t", "--tss", dest="tss", nargs=1, default=0,
                 help="Enter a distance from TSS to exclude. 0 = no TSS exclusion")
    p.add_option("-@", "--threads", dest="threads", nargs=1, default=2,
                 help="BAM decompression threads (new; default 2)")
    opts, _ = p.parse_args(argv)
    if not opts.input or not opts.rankby or not opts.out or not (opts.genome or opts.custom_genome):
        print("hi there")
        p.print_help()
        return 0
    annot = _legacy_annotation(opts.genome, opts.custom_genome)
    run_call(CallConfig(
        regions=opts.input, rankby=opts.rankby, control=opts.control,
        extra_bams=opts.bams.split(",") if opts.bams else [], out=opts.out, annotation=annot,
        stitch=int(opts.stitch), tss=int(opts.tss), threads=int(opts.threads),
    ))
    return 0


def gene_mapper(argv=None) -> int:
    _deprecated("ROSE_geneMapper.py", "rose map-genes")
    from .annotation import Annotation
    from .pipeline import write_gene_maps
    from .tables import read_table

    p = OptionParser(usage="usage: %prog [options] -g [GENOME] -i [INPUT_ENHANCER_FILE]")
    p.add_option("-i", "--i", dest="input", nargs=1, default=None,
                 help="Enter a ROSE ranked enhancer or super-enhancer file")
    p.add_option("-g", "--genome", dest="genome", nargs=1, default=None,
                 help="Enter the genome build (MM9,MM8,HG18,HG19,HG38)")
    p.add_option("--custom", dest="custom_genome", default=None,
                 help="Enter the custom genome annotation .ucsc")
    p.add_option("-l", "--list", dest="geneList", nargs=1, default=None,
                 help="Enter a gene list to filter through")
    p.add_option("-o", "--out", dest="out", nargs=1, default=None,
                 help="Enter an output folder. Default will be same folder as input file")
    p.add_option("-r", "--refseq", dest="refseq", action="store_true", default=False,
                 help="If flagged will write output by refseq ID and not common name")
    p.add_option("-c", "--control", dest="control", action="store_true", default=False,
                 help="If flagged will subtract input from sample signal")
    opts, _ = p.parse_args(argv)
    if not opts.input or not (opts.genome or opts.custom_genome):
        p.print_help()
        return 0
    annot = _legacy_annotation(opts.genome, opts.custom_genome)
    transcribed = [l[1] for l in read_table(opts.geneList)] if opts.geneList else None
    write_gene_maps(Annotation(annot), opts.input, out_folder=opts.out, transcribed=transcribed,
                    by_refseq=opts.refseq, subtract_input=opts.control)
    return 0


def bam_to_gff(argv=None) -> int:
    _deprecated("ROSE_bamToGFF.py", "rose density")
    from .density import map_bam_to_gffs
    from .tables import read_table, write_table

    p = OptionParser(usage="usage: %prog [options] -b [SORTED BAMFILE] -i [INPUTFILE] -o [OUTPUTFILE]")
    p.add_option("-b", "--bam", dest="bam", nargs=1, default=None, help="Enter .bam file to be processed.")
    p.add_option("-i", "--input", dest="input", nargs=1, default=None,
                 help="Enter .gff or ENRICHED REGION file to be processed.")
    p.add_option("-o", "--output", dest="output", nargs=1, default=None, help="Enter the output filename.")
    p.add_option("-s", "--sense", dest="sense", nargs=1, default="both",
                 help="Map to '+','-' or 'both' strands. Default maps to both.")
    p.add_option("-f", "--floor", dest="floor", nargs=1, default=0,
                 help="Sets a read floor threshold necessary to count towards density")
    p.add_option("-e", "--extension", dest="extension", nargs=1, default=200,
                 help="Extends reads by n bp. Default value is 200bp")
    p.add_option("-r", "--rpm", dest="rpm", action="store_true", default=False,
                 help="Normalizes density to reads per million (rpm)")
    p.add_option("-m", "--matrix", dest="matrix", nargs=1, default=None,
                 help="Outputs a variable bin sized matrix. User must specify number of bins.")
    opts, _ = p.parse_args(argv)
    if opts.sense not in ("+", "-", ".", "both"):
        print("ERROR: sense flag must be followed by +,-,.,both")
        p.print_help()
        return 0
    if not (opts.input and opts.bam):
        p.print_help()
        return 0
    if not opts.matrix:
        # the original then crashes writing an undefined table (BUGS.md)
        print("ERROR: -m/--matrix is required")
        return 1
    (table,) = map_bam_to_gffs(opts.bam, [read_table(opts.input)], sense=opts.sense,
                               extension=int(opts.extension), floor=int(opts.floor),
                               rpm=opts.rpm, n_bins=int(opts.matrix))
    write_table(table, opts.output or (opts.input.split("/")[-1] + ".mapped"))
    return 0
