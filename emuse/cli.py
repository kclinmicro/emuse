import argparse
import logging
from importlib.metadata import version
from pathlib import Path
import sys

from emuse import alignment, make_report, split_reads

TOP_LEVEL_FLAGS = {"-h", "--help", "-v", "--version"}


def probability(value):
    value = float(value)
    if not 0 <= value <= 1:
        raise argparse.ArgumentTypeError("must be between 0 and 1")
    return value


def build_parser():
    argp = argparse.ArgumentParser(prog="emuse")
    argp.add_argument("-v", "--version", action="version", version=f"%(prog)s {version('emuse')}")
    subcommands = argp.add_subparsers(dest="command", required=True)

    report = subcommands.add_parser("report", help="Generate the HTML report for a sample (default)")
    report.add_argument("-i", "--input-dir", type=str, required=True, help="Path to the input directory containing results")
    report.add_argument("-o", "--output-file", type=str, required=True, help="Path to the output report file")
    report.add_argument("-s", "--sample-name", type=str, required=True, help="Name of the sample")
    report.add_argument("-n", "--neg-control", type=str, nargs="+", default=[], dest="neg_controls", help="Name of one or more negative controls")
    report.add_argument("-c", "--config", type=Path, default=make_report.DEFAULT_CONFIG, help="Path to config file. Default is the bundled config.toml")
    report.add_argument("-p", "--prob-score", action="store_true", help="Include probability score in the report")
    report.add_argument("-m", "--alignment-metrics", action="store_true", help="Include metrics based on the raw alignment of reads to the database (percent identity and percent coverage)")
    report.add_argument("-a", "--analysis-type", type=str.lower, choices=["16s", "its"], default="16s", help="Type of analysis: 16s or its. Default is 16s")
    report.add_argument("-b", "--blast", type=Path, nargs="+", default=[],
                        help="BLAST results of the split reads (blastn -outfmt \"6 qseqid staxids bitscore\") for the BLAST agreement column")
    report.set_defaults(func=make_report.run)

    metrics = subcommands.add_parser("alignment-metrics", help="Write the median aligned identity and coverage per taxon to a TSV")
    metrics.add_argument("-a", "--alignments", type=Path, required=True, help="Emu emu_alignments.sam (Emu --keep-files)")
    metrics.add_argument("-r", "--read-assignments", type=Path, required=True,
                         help="Emu read-assignment-distributions.tsv (Emu --keep-read-assignments). Only its taxa are kept")
    metrics.add_argument("-o", "--output-file", type=Path, required=True, help="Path to the output TSV")
    metrics.set_defaults(func=alignment.run)

    split = subcommands.add_parser("split-reads", help="Sort reads into one file per species using Emu's read assignments")
    split.add_argument("-r", "--read-assignments", type=Path, required=True,
                       help="Emu read-assignment-distributions.tsv (Emu --keep-read-assignments)")
    split.add_argument("-q", "--reads", type=Path, required=True, help="The FASTQ or FASTA file Emu classified, optionally gzipped")
    split.add_argument("-o", "--out-dir", type=Path, required=True, help="Directory for the split reads")
    split.add_argument("-p", "--min-probability", type=probability, default=split_reads.DEFAULT_MIN_PROBABILITY,
                       help=f"Reads whose most likely species has a lower probability go to {split_reads.AMBIGUOUS}. "
                            f"Default is {split_reads.DEFAULT_MIN_PROBABILITY}")
    split.set_defaults(func=split_reads.run)

    return argp, set(subcommands.choices)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    argp, commands = build_parser()
    if argv and argv[0] not in commands and argv[0] not in TOP_LEVEL_FLAGS:
        argv = ["report", *argv]
    args = argp.parse_args(argv)
    logging.basicConfig(format="%(levelname)s: %(message)s")
    args.func(args)
