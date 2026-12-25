from __future__ import annotations

import argparse
import logging
import shlex
import sys

from deamtools.align.align import run_align
from deamtools.align.index import run_index
from deamtools.footprint import run_footprint
from deamtools.motif.match import run_motif_matching
from deamtools.preprocessing.bam2bw import run_bam2bw
from deamtools.preprocessing.bam2fragment import run_bam2fragment
from deamtools.qc import run_qc
from deamtools.seq2edit import run_train
from deamtools.utils import get_version

logger = logging.getLogger(__name__)

# Argparse-internal attributes we don't want to print as user parameters.
_INTERNAL_ARG_KEYS = frozenset({"func", "command", "_invocation"})


def _log_invocation(args: argparse.Namespace) -> None:
    """Echo the invocation and resolved argument values, MACS2-style."""
    logger.info("# Command line: %s", " ".join(shlex.quote(a) for a in sys.argv))
    logger.info("# ARGUMENTS LIST:")
    for key, value in vars(args).items():
        if key in _INTERNAL_ARG_KEYS:
            continue
        logger.info("# %s = %s", key, value)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="deamtools",
        description=(
            "DeamTools: a command-line toolkit for deamination-based chromatin\n"
            "accessibility analysis.\n"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"%(prog)s {get_version()}",
    )
    parser.add_argument(
        "--log_level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR"],
        metavar="LEVEL",
        help="Logging verbosity (DEBUG/INFO/WARNING/ERROR). Default: INFO.",
    )

    subparsers = parser.add_subparsers(
        dest="command",
        metavar="<command>",
        help="Available subcommands (see 'deamtools <command> --help')",
    )

    _add_index_parser(subparsers)
    _add_align_parser(subparsers)
    _add_bam2bw_parser(subparsers)
    _add_bam2fragment_parser(subparsers)
    _add_qc_parser(subparsers)
    _add_qc_summary_parser(subparsers)
    _add_match_parser(subparsers)
    _add_footprint_parser(subparsers)
    _add_seq2edit_parser(subparsers)

    return parser


def _add_index_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "index",
        help="Build a deamination-aware BWA index for a reference FASTA.",
        description=(
            "Build a doubly-converted BWA index for deamination-aware alignment.\n"
            "\n"
            "The index contains two copies of every chromosome: one C-to-T converted\n"
            "(prefixed 'f') and one G-to-A converted (prefixed 'r'). This lets BWA-MEM\n"
            "map both top-strand-derived (C->T pattern) and bottom-strand-derived\n"
            "(G->A pattern in read orientation) deaminated reads against a single index.\n"
            "\n"
            "Outputs:\n"
            "  <fasta>.fai                            (always next to the FASTA;\n"
            "                                          required by the other commands)\n"
            "  <out_dir>/<out_name>.deamtools.c2t     (converted reference)\n"
            "  <out_dir>/<out_name>.deamtools.c2t.*   (BWA-MEM index files)\n"
            "\n"
            "--out_dir/--out_name default to the FASTA's directory and file name,\n"
            "so by default the index is written right next to the FASTA (the\n"
            "location 'deamtools align' looks in)."
        ),
        epilog=(
            "examples:\n"
            "  deamtools index --fasta hg38.fa\n"
            "  deamtools index --fasta hg38.fa --out_dir idx --out_name hg38\n"
            "  deamtools index --fasta hg38.fa --force\n"
            "\n"
            "notes:\n"
            "  * Requires 'bwa' and 'samtools' on PATH.\n"
            "  * Existing outputs are kept unless --force is given.\n"
            "  * The .fai is always written next to the FASTA."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--fasta",
        required=True,
        metavar="FILE",
        help="Reference FASTA file to index.",
    )
    parser.add_argument(
        "--out_dir",
        metavar="DIR",
        help=(
            "Directory for the converted reference + BWA index. "
            "Default: the FASTA's directory."
        ),
    )
    parser.add_argument(
        "--out_name",
        metavar="NAME",
        help=(
            "Base name for the converted reference + BWA index. "
            "Default: the FASTA file name."
        ),
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Rebuild even if existing index files are present.",
    )
    parser.set_defaults(func=_run_index)


def _add_align_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "align",
        help=(
            "Align deaminated reads (single- or paired-end) to a reference indexed "
            "with 'deamtools index'."
        ),
        description=(
            "Align deaminated sequencing reads to a deamtools-indexed reference.\n"
            "\n"
            "Reads are converted on the fly (read 1: C->T, read 2: G->A for paired-end)\n"
            "and aligned with BWA-MEM to the doubly-converted reference produced by\n"
            "'deamtools index'. Original read sequences are restored in the output BAM,\n"
            "which is sorted and indexed."
        ),
        epilog=(
            "examples:\n"
            "  # Paired-end\n"
            "  deamtools align --fasta hg38.fa --read1 r1.fq.gz --read2 r2.fq.gz \\\n"
            "      --out_dir results --out_name sample --threads 8\n"
            "\n"
            "  # Single-end with a read group\n"
            "  deamtools align --fasta hg38.fa --read1 reads.fq.gz \\\n"
            "      --read_group '@RG\\tID:s1\\tSM:sample1\\tLB:lib1\\tPL:ILLUMINA' \\\n"
            "      --out_dir results --out_name sample\n"
            "\n"
            "notes:\n"
            "  * Run 'deamtools index --fasta <ref>' once before aligning.\n"
            "  * Requires 'bwa' and 'samtools' on PATH."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--fasta",
        required=True,
        metavar="FILE",
        help="Reference FASTA. Must have been indexed with 'deamtools index'.",
    )
    parser.add_argument(
        "--index",
        metavar="FILE",
        help=(
            "Path to the converted reference built by 'deamtools index' "
            "(<out_dir>/<out_name>.deamtools.c2t). Use this when the index was "
            "built with a custom --out_dir/--out_name. Default: next to the FASTA."
        ),
    )
    parser.add_argument(
        "--read1",
        required=True,
        metavar="FILE",
        help="FASTQ for read 1 (or for single-end reads). Plain or gzipped.",
    )
    parser.add_argument(
        "--read2",
        metavar="FILE",
        help="FASTQ for read 2 (paired-end). Omit for single-end alignment.",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help=(
            "Base name (without extension) for the output; writes a sorted, "
            "indexed <out_dir>/<out_name>.bam."
        ),
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        metavar="INT",
        help="Total threads, split between bwa mem and samtools sort. Default: %(default)s.",
    )
    parser.add_argument(
        "--read_group",
        metavar="STR",
        help=(
            "Read group line passed to 'bwa mem -R', e.g. "
            "'@RG\\tID:s1\\tSM:sample1\\tLB:lib1\\tPL:ILLUMINA'."
        ),
    )
    parser.set_defaults(func=_run_align)


def _add_bam2bw_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "bam2bw",
        help="Write matched edit count, ratio and coverage tracks or Tn5 cuts.",
        description=(
            "Write three BigWigs at covered reference C/G positions in one pass.\n"
            "Count C->T and G->A per merged fragment, regardless of read orientation.\n"
            "Ratio is count / coverage at every positive depth, including depth 1.\n"
            "Both events accept all MAPQ values and exclude unmapped, duplicate,\n"
            "QC-failed, secondary and supplementary records."
        ),
        epilog=(
            "examples:\n"
            "  deamtools bam2bw --bam sample.bam --fasta hg38.fa --out_dir results --out_name sample\n"
            "  deamtools bam2bw --bam sample.bam --event tn5 --out_dir results --out_name cuts"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # Required inputs
    parser.add_argument(
        "--bam",
        required=True,
        metavar="FILE",
        help="Path to the coordinate-sorted, indexed BAM file (.bai required).",
    )
    parser.add_argument(
        "--fasta",
        metavar="FILE",
        help=(
            "Reference FASTA indexed with 'samtools faidx' (.fai required). "
            "Required with --event edit; not needed with --event tn5, since a "
            "cut site depends only on where a read aligns."
        ),
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help=(
            "Output prefix. Edit writes NAME.count.bw, NAME.ratio.bw and "
            "NAME.coverage.bw. Tn5 writes NAME.bw."
        ),
    )

    # Optional inputs
    parser.add_argument(
        "--chrom_sizes",
        metavar="FILE",
        help=(
            "Tab-delimited chromosome sizes file (chrom\\tsize). "
            "If omitted, sizes are inferred from the BAM header."
        ),
    )
    parser.add_argument(
        "--regions",
        metavar="FILE",
        help=(
            "BED file of genomic regions to restrict analysis to. "
            "When omitted, the entire genome is processed."
        ),
    )

    # Signal options
    parser.add_argument(
        "--event",
        default="edit",
        choices=["edit", "tn5"],
        help=(
            "edit (default): raw edits, edit fraction and effective fragment coverage at "
            "C/G sites. tn5: shifted 5-prime end counts per passing read, without mate merging."
        ),
    )
    parser.add_argument(
        "--forward_shift",
        type=int,
        default=None,
        metavar="INT",
        help=(
            "Tn5 only: shift added to a forward read's start to give its cut "
            "site. Default: +4."
        ),
    )
    parser.add_argument(
        "--reverse_shift",
        type=int,
        default=None,
        metavar="INT",
        help=(
            "Tn5 only: shift added to a reverse read's alignment end (exclusive) "
            "to give its cut site. Default: -5. With the defaults both reads of "
            "one insertion land on the centre of the 9-bp duplication. Use "
            "--forward_shift 0 --reverse_shift -1 for raw 5' ends, or 0 and 0 "
            "for a BAM already shifted +4/-5."
        ),
    )
    parser.add_argument(
        "--extend_size",
        type=int,
        default=0,
        metavar="INT",
        help="Tn5 only: extend each shifted cut this many bp on each side. Default: 0.",
    )
    parser.add_argument(
        "--min_baseq",
        type=int,
        default=20,
        metavar="INT",
        help=(
            "Minimum base quality for both edits and editable fragment coverage. "
            "Ignored for Tn5. Default: %(default)s."
        ),
    )

    # Performance
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        metavar="INT",
        help=(
            "Number of worker processes; regions are processed in parallel. "
            "Default: %(default)s."
        ),
    )

    parser.set_defaults(func=_run_bam2bw)


def _add_bam2fragment_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "bam2fragment",
        help=(
            "Convert a coordinate-sorted BAM file to a per-fragment editing-signal "
            "table."
        ),
        description=(
            "Convert aligned reads in BAM format to a tab-delimited fragment table.\n"
            "\n"
            "Each row reports a unique fragment defined by (chrom, start, end,\n"
            "C->T positions, G->A positions [, barcode]). The 'count' column gives\n"
            "the number of reads/pairs producing that exact signature. The last\n"
            "two columns are '|'-separated lists of 0-based reference positions,\n"
            "'.' when empty:\n"
            "\n"
            "  C->T  a reference C read as T -- the TOP strand was deaminated\n"
            "  G->A  a reference G read as A -- the BOTTOM strand was deaminated\n"
            "\n"
            "Both are called regardless of read orientation. Which strand carries\n"
            "an edit is a property of the molecule, not of the record observing\n"
            "it: the BAM stores every read in reference orientation, and library\n"
            "prep fixes the deaminated U into a real T:A pair, so both patterns\n"
            "are visible on reads of either orientation. A dsDNA deaminase edits\n"
            "both strands, so one fragment routinely carries both.\n"
            "\n"
            "Fragments are formed by pairing properly-paired reads (start = min of\n"
            "the two read starts, end = max of the two read ends); for unpaired\n"
            "BAMs each read is treated as a single-end fragment. Where the mates\n"
            "overlap a position is reported once, the higher base quality winning\n"
            "a disagreement."
        ),
        epilog=(
            "examples:\n"
            "  # Bulk fragment table (no barcode)\n"
            "  deamtools bam2fragment --bam sample.bam --fasta hg38.fa \\\n"
            "      --out_dir results --out_name sample\n"
            "\n"
            "  # Single-cell, gzip-compressed, with 10x-style barcode tag\n"
            "  deamtools bam2fragment --bam sample.bam --fasta hg38.fa \\\n"
            "      --barcode --barcode_tag CB --gzip \\\n"
            "      --out_dir results --out_name sample\n"
            "\n"
            "notes:\n"
            "  * The BAM must be coordinate-sorted and indexed (.bai).\n"
            "  * The FASTA must be indexed with 'samtools faidx' (.fai).\n"
            "  * Writes <out_dir>/<out_name>.tsv (or .tsv.gz with --gzip)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--bam",
        required=True,
        metavar="FILE",
        help="Coordinate-sorted, indexed BAM file (.bai required).",
    )
    parser.add_argument(
        "--fasta",
        required=True,
        metavar="FILE",
        help="Reference FASTA file indexed with 'samtools faidx' (.fai required).",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help=(
            "Base name (without extension) for the output; writes "
            "<out_dir>/<out_name>.tsv (or .tsv.gz with --gzip)."
        ),
    )
    parser.add_argument(
        "--gzip",
        action="store_true",
        help="Write the fragment table gzip-compressed (<out_name>.tsv.gz).",
    )

    parser.add_argument(
        "--min_mapq",
        type=int,
        default=20,
        metavar="INT",
        help="Minimum read mapping quality. Default: %(default)s.",
    )
    parser.add_argument(
        "--min_baseq",
        type=int,
        default=20,
        metavar="INT",
        help="Minimum base quality at a position to count an editing event. Default: %(default)s.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        metavar="INT",
        help=(
            "Number of worker processes; chromosomes are processed in parallel. "
            "Default: %(default)s."
        ),
    )

    parser.add_argument(
        "--barcode",
        action="store_true",
        help=(
            "Include a barcode column in the output. With this flag the output "
            "format becomes 'chrom\\tstart\\tend\\tbarcode\\tcount\\tedits' "
            "(10x fragments-style). Fragments without the barcode tag are written "
            "with '.' as the barcode."
        ),
    )
    parser.add_argument(
        "--barcode_tag",
        default="CB",
        metavar="TAG",
        help="BAM tag carrying the cell barcode. Default: %(default)s (10x convention).",
    )

    parser.set_defaults(func=_run_bam2fragment)


def _add_qc_summary_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "qc-summary", help="Compare QC JSON reports in CSV and HTML."
    )
    parser.add_argument(
        "--reports", nargs="+", required=True, help="QC JSON files to compare."
    )
    parser.add_argument("--out_dir", required=True)
    parser.add_argument("--out_name", default="qc_summary")
    parser.set_defaults(func=_run_qc_summary)


def _run_qc_summary(args: argparse.Namespace) -> int:
    from deamtools.qc.summary import run_qc_summary

    run_qc_summary(args.reports, args.out_dir, args.out_name)
    return 0


def _add_qc_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "qc",
        help=(
            "Compute quality-control metrics (editing rate, enzyme context "
            "bias, fragment sizes, TSS enrichment) for a deaminase BAM."
        ),
        description=(
            "Summarise a coordinate-sorted BAM and its reference FASTA into the\n"
            "quality-control metrics most useful for a deaminase footprinting\n"
            "experiment:\n"
            "\n"
            "  * Read statistics: totals plus duplicate, properly-paired,\n"
            "    secondary and supplementary fractions.\n"
            "  * Editing statistics: genome-wide deamination rate (edits over\n"
            "    editable C/G opportunities) and edits-per-fragment\n"
            "    distribution. Mates are merged first, so a position both\n"
            "    mates cover counts once.\n"
            "  * Trinucleotide context bias: edit fraction per cytosine-centred\n"
            "    trinucleotide (G->A events reverse-complemented to the C->T\n"
            "    orientation) -- the enzyme's sequence-preference fingerprint.\n"
            "  * Fragment-length distribution from properly-paired reads\n"
            "    (paired-end only; the layout is detected from the BAM, and a\n"
            "    single-end library gets no pair metrics rather than zeros).\n"
            "  * TSS enrichment, ENCODE ATAC-seq pipeline style (optional, when\n"
            "    --tss is supplied).\n"
            "\n"
            "A machine-readable JSON and a self-contained, MultiQC-style HTML\n"
            "report that embeds the summary figure and documents the meaning of\n"
            "every metric inline are written to <out_dir>/<out_name>.json and\n"
            ".html. With --tss, the aggregate TSS profile behind the report's plot\n"
            "also goes to <out_name>.tss_enrichment.csv, and the two plotted\n"
            "editing distributions always go to <out_name>.edits_per_fragment.csv\n"
            "and <out_name>.edit_rate_per_fragment.csv, for re-plotting."
        ),
        epilog=(
            "examples:\n"
            "  # Core metrics from BAM + FASTA\n"
            "  deamtools qc --bam sample.bam --fasta hg38.fa \\\n"
            "      --out_dir results --out_name sample\n"
            "\n"
            "  # Add TSS enrichment and run on 4 worker processes\n"
            "  deamtools qc --bam sample.bam --fasta hg38.fa --tss tss.bed \\\n"
            "      --threads 4 --out_dir results --out_name sample\n"
            "\n"
            "notes:\n"
            "  * The BAM must be coordinate-sorted and indexed (.bai).\n"
            "  * The FASTA must be indexed with 'samtools faidx' (.fai).\n"
            "  * The TSS BED is read as (chrom, start, end[, name, score, strand]);\n"
            "    the TSS is the interval midpoint, and column 6 is used as the\n"
            "    strand when present so minus-strand TSS are flipped."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    parser.add_argument(
        "--bam",
        required=True,
        metavar="FILE",
        help="Coordinate-sorted, indexed BAM file (.bai required).",
    )
    parser.add_argument(
        "--fasta",
        required=True,
        metavar="FILE",
        help="Reference FASTA file indexed with 'samtools faidx' (.fai required).",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help=(
            "Base name (without extension) for the outputs; writes "
            "<out_dir>/<out_name>.json and <out_dir>/<out_name>.html (plus "
            "the edits-per-fragment and edit-rate CSVs, and "
            "<out_name>.tss_enrichment.csv with --tss)."
        ),
    )
    parser.add_argument(
        "--tss",
        metavar="FILE",
        help=(
            "BED file of transcription start sites. When supplied, a TSS "
            "enrichment score and aggregate profile are computed the way the "
            "ENCODE ATAC-seq pipeline defines them: insertion 5' ends binned at "
            "10 bp over the window, minus-strand TSS flipped, normalised to the "
            "outermost 100 bp on each side, score = peak of that profile."
        ),
    )
    parser.add_argument(
        "--n_reads",
        type=int,
        default=None,
        metavar="INT",
        help=(
            "Subsample to approximately this many reads instead of using all "
            "of them, for a faster pass over a large BAM. Every read gets the "
            "same chance, whatever it contains -- no filtering on editing "
            "events, mapping quality or anything else enters the draw -- and "
            "it is uniform across the genome and seeded, so a rerun samples "
            "the same reads. Rates and distributions stay unbiased; the "
            "absolute counts reported are counts of the sample. Default: use "
            "every read."
        ),
    )
    parser.add_argument(
        "--tss_flank",
        type=int,
        default=2000,
        metavar="INT",
        help=(
            "Half-width in bp of the window around each TSS, rounded down to a "
            "whole number of 10-bp bins. Default: %(default)s (the ENCODE value)."
        ),
    )
    parser.add_argument(
        "--min_mapq",
        type=int,
        default=20,
        metavar="INT",
        help="Minimum read mapping quality. Default: %(default)s.",
    )
    parser.add_argument(
        "--min_baseq",
        type=int,
        default=20,
        metavar="INT",
        help=(
            "Minimum base quality for a position to count as an editing "
            "opportunity. Default: %(default)s."
        ),
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        metavar="INT",
        help=(
            "Number of worker processes; chromosomes are processed in parallel. "
            "Default: %(default)s."
        ),
    )
    parser.add_argument(
        "--logo_scale",
        choices=["frequency", "bits"],
        default="frequency",
        help=(
            "Y axis of the deaminase motif logo: 'frequency' (per-base "
            "frequency on a 0-1 axis, target C drawn at position 0) or 'bits' "
            "(information content, edited base left out). The counts behind "
            "the logo go to <out_name>.motif_pfm.csv either way. "
            "Default: %(default)s."
        ),
    )
    parser.add_argument(
        "--no_plot",
        action="store_true",
        help="Skip rendering/embedding the summary figure in the HTML report.",
    )

    parser.add_argument(
        "--report-dir",
        dest="report_dir",
        metavar="DIR",
        help="Write report.html, external assets and CSVs to a portable directory.",
    )
    parser.add_argument(
        "--redact-paths",
        action="store_true",
        help="Remove directory components from HTML/report-directory provenance and recorded command paths. Local QC JSON retains full provenance.",
    )
    parser.set_defaults(func=_run_qc)


def _add_match_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "match",
        help=(
            "Scan genomic regions for transcription-factor motif matches and "
            "write a BED of binding sites."
        ),
        description=(
            "Scan the reference sequence of a set of regions (e.g. peaks) for\n"
            "transcription-factor motif occurrences using motifmatchpy, and write the\n"
            "hits as a BED of motif-predicted binding sites.\n"
            "\n"
            "Each motif's count matrix is converted to a log-odds matrix against\n"
            "a flat background; a per-motif score threshold is derived from\n"
            "--p_value and both strands are scanned. Motifs are fetched from\n"
            "JASPAR (requires the optional 'pyjaspar' package)."
        ),
        epilog=(
            "examples:\n"
            "  deamtools match --fasta hg38.fa --regions peaks.bed \\\n"
            "      --out_dir results --out_name mpbs\n"
            "\n"
            "  deamtools match --fasta hg38.fa --regions peaks.bed \\\n"
            "      --collection CORE --tax_group vertebrates --p_value 1e-4 \\\n"
            "      --out_dir results --out_name mpbs\n"
            "\n"
            "notes:\n"
            "  * The FASTA must be indexed with 'samtools faidx' (.fai).\n"
            "  * Motif fetching needs 'pyjaspar' (pip install pyjaspar).\n"
            "  * Output is 6-column BED: chrom, start, end, motif, score, strand."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--fasta",
        required=True,
        metavar="FILE",
        help="Reference FASTA indexed with 'samtools faidx' (.fai required).",
    )
    parser.add_argument(
        "--regions",
        required=True,
        metavar="FILE",
        help="BED file of regions to scan (overlapping intervals are merged).",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help=(
            "Base name (without extension) for the output; writes "
            "<out_dir>/<out_name>.bed."
        ),
    )
    parser.add_argument(
        "--motif_files",
        nargs="+",
        metavar="FILE",
        help=(
            "Motif files to scan with (.pfm position frequency matrices, .adm "
            "adjacent dinucleotide models). Each motif is named after its file "
            "stem. Takes precedence over the JASPAR options below, and avoids "
            "needing pyjaspar."
        ),
    )
    parser.add_argument(
        "--jaspar_release",
        default="JASPAR2024",
        metavar="STR",
        help="JASPAR release to fetch motifs from. Default: %(default)s.",
    )
    parser.add_argument(
        "--collection",
        default="CORE",
        metavar="STR",
        help="JASPAR motif collection. Default: %(default)s.",
    )
    parser.add_argument(
        "--tax_group",
        nargs="*",
        metavar="GROUP",
        help="JASPAR taxonomic group(s). Default: vertebrates.",
    )
    parser.add_argument(
        "--p_value",
        type=float,
        default=1e-4,
        metavar="FLOAT",
        help="Significance threshold for motif hits. Default: %(default)s.",
    )
    parser.set_defaults(func=_run_match)


def _add_footprint_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "footprint",
        help=(
            "Score transcription-factor footprints at motif sites from a "
            "per-base editing BigWig."
        ),
        description=(
            "Compute a footprint score for each motif site in a BED using a\n"
            "per-base editing BigWig (e.g. from 'deamtools bam2bw').\n"
            "\n"
            "For a site of width L the signal over the 3*L window [start-L,\n"
            "end+L) is split into left flank / motif centre / right flank, and\n"
            "scored as mean(left) + mean(right) - mean(centre): a bound factor\n"
            "shields its motif from editing, giving a positive score. A p-value\n"
            "is estimated by permuting the window signal --n_shuffles times."
        ),
        epilog=(
            "examples:\n"
            "  deamtools footprint --bigwig sample.count.bw --regions mpbs.bed \\\n"
            "      --out_dir results --out_name footprints\n"
            "\n"
            "notes:\n"
            "  * The BigWig is typically produced by 'deamtools bam2bw'.\n"
            "  * --regions is a BED of motif sites (e.g. from 'deamtools match');\n"
            "    column 4 is carried through as the site name.\n"
            "  * Output is BED-like: chrom, start, end, name, fp_score, p_value."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--bigwig",
        required=True,
        metavar="FILE",
        help="Per-base editing BigWig (e.g. from 'deamtools bam2bw').",
    )
    parser.add_argument(
        "--regions",
        required=True,
        metavar="FILE",
        help="BED of motif sites to score (e.g. from 'deamtools match').",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help=(
            "Base name (without extension) for the output; writes "
            "<out_dir>/<out_name>.bed."
        ),
    )
    parser.add_argument(
        "--n_shuffles",
        type=int,
        default=1000,
        metavar="INT",
        help="Permutations for the footprint p-value null. Default: %(default)s.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        metavar="INT",
        help=(
            "Number of worker processes; chromosomes are scored in parallel. "
            "Default: %(default)s."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        metavar="INT",
        help="RNG seed for reproducible p-values. Default: unseeded.",
    )
    parser.set_defaults(func=_run_footprint)


def _add_seq2edit_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "seq2edit",
        help=(
            "Sequence-to-edit CNN bias model: learn a DNA-sequence -> per-base "
            "editing map for bias correction."
        ),
        description=(
            "Model the deaminase sequence bias by learning a map from one-hot\n"
            "DNA to per-base editing signal (after ACCESS-ATAC's cnn_bias_model).\n"
            "\n"
            "Trained on an editing-signal BigWig from a naked/deproteinised-DNA\n"
            "control, the model predicts the editing a sequence would receive on\n"
            "the basis of enzyme preference alone -- the 'expected' track that\n"
            "downstream footprint/occupancy analyses divide out.\n"
            "\n"
            "Sub-commands:\n"
            "  train       Fit the CNN bias model on DNA windows + a BigWig.\n"
            "  predict     (planned) Score new sequences to an expected track.\n"
            "  interpret   (planned) Attribute predictions back to sequence."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    seq2edit_subparsers = parser.add_subparsers(
        dest="seq2edit_command",
        metavar="<subcommand>",
        required=True,
        help="seq2edit subcommand (see 'deamtools seq2edit <subcommand> --help')",
    )
    _add_seq2edit_train_parser(seq2edit_subparsers)


def _add_seq2edit_train_parser(subparsers: argparse._SubParsersAction) -> None:
    parser = subparsers.add_parser(
        "train",
        help="Train the seq2edit CNN bias model on DNA windows and a BigWig.",
        description=(
            "Train a CNN to predict per-base editing signal from one-hot DNA.\n"
            "\n"
            "Regions in --train_regions are tiled into fixed --seq_len windows;\n"
            "each window's reference sequence is the input and the per-base\n"
            "--bigwig signal over the same coordinates is the target. The model\n"
            "(EditNet) predicts a per-base Poisson rate and is fit with a Poisson\n"
            "NLL loss and Adam (ACCESS-ATAC defaults); the best validation\n"
            "checkpoint is written to <out_dir>/<out_name>.pth.\n"
            "\n"
            "Requires the optional 'torch' dependency:\n"
            "pip install 'deamtools[seq2edit]'."
        ),
        epilog=(
            "examples:\n"
            "  # Train on naked-DNA editing signal over a set of regions\n"
            "  deamtools seq2edit train --fasta hg38.fa --bigwig naked.count.bw \\\n"
            "      --train_regions regions.bed --out_dir models --out_name bias\n"
            "\n"
            "  # Explicit validation regions, larger windows, fewer epochs\n"
            "  deamtools seq2edit train --fasta hg38.fa --bigwig naked.count.bw \\\n"
            "      --train_regions train.bed --valid_regions valid.bed \\\n"
            "      --seq_len 128 --epochs 50 --out_dir models --out_name bias\n"
            "\n"
            "notes:\n"
            "  * The FASTA must be indexed with 'samtools faidx' (.fai required).\n"
            "  * The BigWig should come from a naked/deproteinised-DNA control so\n"
            "    the model captures enzyme sequence bias, not chromatin state.\n"
            "  * Writes <out_dir>/<out_name>.pth (best-validation checkpoint)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # Required inputs
    parser.add_argument(
        "--fasta",
        required=True,
        metavar="FILE",
        help="Reference FASTA indexed with 'samtools faidx' (.fai required).",
    )
    parser.add_argument(
        "--bigwig",
        required=True,
        metavar="FILE",
        help="Per-base editing-signal BigWig (target); ideally a naked-DNA control.",
    )
    parser.add_argument(
        "--train_regions",
        required=True,
        metavar="FILE",
        help="BED file of regions to tile into training windows.",
    )
    parser.add_argument(
        "--out_dir",
        required=True,
        metavar="DIR",
        help="Output directory. Created if it does not exist.",
    )
    parser.add_argument(
        "--out_name",
        required=True,
        metavar="NAME",
        help="Base name for the checkpoint; writes <out_dir>/<out_name>.pth.",
    )

    # Optional data
    parser.add_argument(
        "--valid_regions",
        metavar="FILE",
        help=(
            "BED file of validation regions. If omitted, a --valid_fraction "
            "random hold-out of the training windows is used."
        ),
    )
    parser.add_argument(
        "--valid_fraction",
        type=float,
        default=0.1,
        metavar="FLOAT",
        help=(
            "Fraction of training windows held out for validation when "
            "--valid_regions is not given. Default: %(default)s."
        ),
    )
    parser.add_argument(
        "--seq_len",
        type=int,
        default=128,
        metavar="INT",
        help="Window width in bp (model input/output length). Default: %(default)s.",
    )
    parser.add_argument(
        "--step",
        type=int,
        default=None,
        metavar="INT",
        help=(
            "Spacing between window starts. Default: --seq_len (non-overlapping). "
            "Smaller values oversample with overlapping windows."
        ),
    )

    # Architecture
    parser.add_argument(
        "--n_filters",
        type=int,
        default=32,
        metavar="INT",
        help="Convolutional filters per conv block. Default: %(default)s.",
    )
    parser.add_argument(
        "--kernel_size",
        type=int,
        default=5,
        metavar="INT",
        help="Convolution kernel width. Default: %(default)s.",
    )

    # Optimisation
    parser.add_argument(
        "--epochs",
        type=int,
        default=200,
        metavar="INT",
        help="Number of training epochs. Default: %(default)s.",
    )
    parser.add_argument(
        "--batch_size",
        type=int,
        default=512,
        metavar="INT",
        help="Mini-batch size. Default: %(default)s.",
    )
    parser.add_argument(
        "--lr",
        type=float,
        default=3e-4,
        metavar="FLOAT",
        help="Adam learning rate. Default: %(default)s.",
    )
    parser.add_argument(
        "--weight_decay",
        type=float,
        default=1e-4,
        metavar="FLOAT",
        help="Adam weight decay (L2). Default: %(default)s.",
    )
    parser.add_argument(
        "--num_workers",
        type=int,
        default=0,
        metavar="INT",
        help="DataLoader worker processes. Default: %(default)s.",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        metavar="INT",
        help="Random seed for reproducibility. Default: %(default)s.",
    )
    parser.add_argument(
        "--device",
        metavar="STR",
        help=(
            "Compute device ('cpu', 'cuda', 'mps'). Default: auto-detect "
            "(CUDA, then Apple MPS, then CPU)."
        ),
    )

    parser.set_defaults(func=_run_seq2edit_train)


def _run_index(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_index(
        fasta_path=args.fasta,
        out_dir=args.out_dir,
        out_name=args.out_name,
        force=args.force,
    )
    return 0


def _run_align(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_align(
        fasta_path=args.fasta,
        read1=args.read1,
        read2=args.read2,
        out_dir=args.out_dir,
        out_name=args.out_name,
        threads=args.threads,
        read_group=args.read_group,
        index_path=args.index,
    )
    return 0


def _run_bam2bw(args: argparse.Namespace) -> int:
    if args.event == "edit" and args.fasta is None:
        print(
            "deamtools bam2bw: error: --fasta is required with --event edit "
            "(it is optional only with --event tn5)",
            file=sys.stderr,
        )
        return 2
    if args.extend_size < 0 or (args.event == "edit" and args.extend_size):
        print(
            "deamtools bam2bw: error: --extend_size must be non-negative and is only available for --event tn5",
            file=sys.stderr,
        )
        return 2
    _log_invocation(args)
    run_bam2bw(
        bam_path=args.bam,
        fasta_path=args.fasta,
        out_dir=args.out_dir,
        out_name=args.out_name,
        chrom_sizes_path=args.chrom_sizes,
        bed_path=args.regions,
        min_baseq=args.min_baseq,
        extend_size=args.extend_size,
        threads=args.threads,
        event=args.event,
        forward_shift=args.forward_shift,
        reverse_shift=args.reverse_shift,
    )
    return 0


def _run_bam2fragment(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_bam2fragment(
        bam_path=args.bam,
        fasta_path=args.fasta,
        out_dir=args.out_dir,
        out_name=args.out_name,
        min_mapq=args.min_mapq,
        min_baseq=args.min_baseq,
        threads=args.threads,
        barcode=args.barcode,
        barcode_tag=args.barcode_tag,
        gzip=args.gzip,
    )
    return 0


def _run_qc(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_qc(
        bam_path=args.bam,
        fasta_path=args.fasta,
        out_dir=args.out_dir,
        out_name=args.out_name,
        tss_path=args.tss,
        min_mapq=args.min_mapq,
        min_baseq=args.min_baseq,
        threads=args.threads,
        tss_flank=args.tss_flank,
        plot=not args.no_plot,
        n_reads=args.n_reads,
        logo_scale=args.logo_scale,
        report_dir=args.report_dir,
        command=getattr(args, "_invocation", None),
        redact_paths=args.redact_paths,
    )
    return 0


def _run_match(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_motif_matching(
        fasta_path=args.fasta,
        bed_path=args.regions,
        out_dir=args.out_dir,
        out_name=args.out_name,
        motif_files=args.motif_files,
        release=args.jaspar_release,
        collection=args.collection,
        tax_group=args.tax_group,
        p_value=args.p_value,
    )
    return 0


def _run_seq2edit_train(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_train(
        fasta_path=args.fasta,
        bigwig_path=args.bigwig,
        train_regions=args.train_regions,
        out_dir=args.out_dir,
        out_name=args.out_name,
        valid_regions=args.valid_regions,
        valid_fraction=args.valid_fraction,
        seq_len=args.seq_len,
        step=args.step,
        n_filters=args.n_filters,
        kernel_size=args.kernel_size,
        epochs=args.epochs,
        batch_size=args.batch_size,
        lr=args.lr,
        weight_decay=args.weight_decay,
        num_workers=args.num_workers,
        seed=args.seed,
        device=args.device,
    )
    return 0


def _run_footprint(args: argparse.Namespace) -> int:
    _log_invocation(args)
    run_footprint(
        bigwig_path=args.bigwig,
        regions_path=args.regions,
        out_dir=args.out_dir,
        out_name=args.out_name,
        n_shuffles=args.n_shuffles,
        threads=args.threads,
        seed=args.seed,
    )
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    # Do not infer an invocation for programmatic main(argv) calls.
    args._invocation = shlex.join(sys.argv) if argv is None else None

    logging.basicConfig(
        format="%(asctime)s %(levelname)-8s %(message)s",
        level=getattr(logging, args.log_level),
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    if not hasattr(args, "func"):
        parser.print_help()
        return 1

    return int(args.func(args))
