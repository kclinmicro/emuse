import argparse
from datetime import date
from importlib import resources
from importlib.metadata import version
import sys
from jinja2 import Environment, FileSystemLoader
from pathlib import Path
import re
import tomllib

from emuse.abundance import read_rel_abundance
from emuse import alignment
from emuse.alignment import get_alignment_metrics
from emuse.negative_control import compare_to_negative_controls, is_low_abundance, is_spike
from emuse.qc import summary_stats, trana_version
from emuse.read_assignment import read_assignment_summary
from emuse.find_files import find_emu_file

# Bundled package data (templates, CSS, taxonomy mapping, default config)
DATA_DIR = resources.files("emuse") / "data"
DEFAULT_CONFIG = DATA_DIR / "configs" / "config.toml"

REPORT_COLUMNS = ["abundance", "species", "genus", "family", "tax_id", "estimated_counts"]
DISPLAY_COLUMNS = {
    "tax_id": "tax id",
    "estimated_counts": "estimated read counts",
    "median_probability": "median probability*",
    "mean_probability": "mean probability*",
    "median_identity": "median aligned identity",
    "median_coverage": "median aligned coverage",
}
HIGHLIGHT_COLOURS = {"spike": "#ddd6fe", "not_in_control": "#dcfce7"}

SUBCOMMANDS = {"alignment-metrics": alignment.main}


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv and argv[0] in SUBCOMMANDS:
        return SUBCOMMANDS[argv[0]](argv[1:])
    report_main(argv)


def report_main(argv):
    argp = argparse.ArgumentParser(prog="emuse")
    argp.add_argument("-v", "--version", action="version", version=f"%(prog)s {version('emuse')}")
    argp.add_argument("-i", "--input-dir", type=str, required=True, help="Path to the input directory containing results")
    argp.add_argument("-o", "--output-file", type=str, required=True, help="Path to the output report file")
    argp.add_argument("-s", "--sample-name", type=str, required=True, help="Name of the sample")
    argp.add_argument("-n", "--neg-control", type=str, nargs="+", default=[], dest="neg_controls", help="Name of one or more negative controls")
    argp.add_argument("-c", "--config", type=Path, default=DEFAULT_CONFIG, help="Path to config file. Default is the bundled config.toml")
    argp.add_argument("-p", "--prob-score", action="store_true", help="Include probability score in the report")
    argp.add_argument("-m", "--alignment-metrics", action="store_true", help="Include metrics based on the raw alignment of reads to the database (percent identity and percent coverage)")
    argp.add_argument("-a", "--analysis-type", type=str.lower, choices=["16s", "its"], default="16s", help="Type of analysis: 16s or its. Default is 16s")

    args = argp.parse_args(argv)

    if not args.neg_controls:
        print("WARNING: No negative controls specified. Negative control comparisons will not be performed.", file=sys.stderr)

    # Read CSS file content
    with open(DATA_DIR / "static" / "style.css", "r") as f:
        css_content = f.read()

    env = Environment(loader=FileSystemLoader(str(DATA_DIR / "templates")))
    template = env.get_template("report.html.j2")

    # Load sample read assignment table
    assignment_file = find_emu_file(Path(args.input_dir, "results"), args.sample_name, "read-assignment-distributions.tsv")
    assignment_summary = read_assignment_summary(assignment_file)

    # Load neg control abundance tables
    neg_controls = {}
    for neg_control in args.neg_controls:
        neg_control_file = find_emu_file(Path(args.input_dir, "results"), neg_control, "rel-abundance.tsv")
        neg_control_ordered = read_rel_abundance(neg_control_file)[REPORT_COLUMNS]
        # Create fake index column for styling purposes (need it to start from 1 instead of 0)
        neg_control_ordered.insert(0, "row", range(1, len(neg_control_ordered) + 1))
        if args.alignment_metrics:
            neg_control_alignment_metrics = get_alignment_metrics(neg_control, args.input_dir)
            neg_control_ordered = neg_control_ordered.merge(neg_control_alignment_metrics, on="tax_id", how="left")
        neg_controls[neg_control] = neg_control_ordered

    # Load sample abundance table
    abundance_file = find_emu_file(Path(args.input_dir, "results"), args.sample_name, "rel-abundance.tsv")
    abundance_ordered = read_rel_abundance(abundance_file)[REPORT_COLUMNS]

    # Merge abundance and assignment if prob_score is given
    if args.prob_score:
        abundance_assignment = abundance_ordered.merge(assignment_summary, on="tax_id", how="left")
    else:
        abundance_assignment = abundance_ordered

    # Create fake index column for styling purposes (need it to start from 1 instead of 0)
    abundance_assignment.insert(0, "row", range(1, len(abundance_ordered) + 1))

    # Merge abundance and alignment based metrics
    if args.alignment_metrics:
        alignment_metrics = get_alignment_metrics(args.sample_name, args.input_dir)
        abundance_assignment = abundance_assignment.merge(alignment_metrics, on="tax_id", how="left")

    # Spike species and cutoff values
    with open(args.config, "rb") as f:
        config = tomllib.load(f)

    highlight = set(config.get("spike_species", []))
    normalising_spike_species = config.get("normalising_spike_species")
    ENRICHMENT_FOLD_CUTOFF = config.get("enrichment_fold_cutoff", 25)
    LOW_ABUNDANCE_CUTOFF = config.get("low_abundance_cutoff", 0.005)

    flags = compare_to_negative_controls(
        abundance_assignment,
        list(neg_controls.values()),
        highlight,
        normalising_spike_species,
        fold=ENRICHMENT_FOLD_CUTOFF,
        low_abundance_cutoff=LOW_ABUNDANCE_CUTOFF,
    )

    def highlight_row(row):
        colour = HIGHLIGHT_COLOURS.get(flags.loc[row.name, "highlight"])
        return [f"background-color: {colour}" if colour else ""] * len(row)

    # Define function for spike species
    def highlight_species(row):
        if is_spike(row, highlight):
            return [f"background-color: {HIGHLIGHT_COLOURS['spike']}"] * len(row)
        return [""] * len(row)

    def low_abundance(row):
        if is_low_abundance(row, LOW_ABUNDANCE_CUTOFF):
            return ["color: #9ca3af"] * len(row)
        return [""] * len(row)

    # Apply functions for negative control comparisons, spike species and low abundance
    styled_abundance = (abundance_assignment.rename(columns=DISPLAY_COLUMNS).style
        .apply(highlight_row, axis=1)
        .apply(low_abundance, axis=1)
        .format({
            "estimated read counts": "{:.0f}",
            "abundance": "{:.2%}",
            "median aligned identity": "{:.2%}",
            "median aligned coverage": "{:.2%}",
            })
        .set_properties(subset=["row"], **{
            "background-color": "#f2f2f2",
            "font-weight": "bold"
        })
        .hide(axis="index")
    )

    # Convert to html table
    html_table = styled_abundance.to_html(index=False, border=0, escape=False)

    # Apply functions for spike species and low abundance
    neg_control_tables = {}
    for neg_control, neg_control_ordered in neg_controls.items():
        styled_neg_control = (neg_control_ordered.rename(columns=DISPLAY_COLUMNS).style
            .apply(highlight_species, axis=1)
            .apply(low_abundance, axis=1)
            .format({
                "estimated read counts": "{:.0f}",
                "abundance": "{:.2%}",
                "median aligned identity": "{:.2%}",
                "median aligned coverage": "{:.2%}",
                })
            .set_properties(subset=["row"], **{
                "background-color": "#f2f2f2",
                "font-weight": "bold"
            })
            .hide(axis="index")
        )
        # Convert to html table
        neg_control_tables[neg_control] = styled_neg_control.to_html(index=False, border=0, escape=False)

    # Create legend lines for the abundance tables
    legend_lines = []
    legend_lines_neg = []

    # Optional line for spike species
    if highlight:
        legend_lines.append(
            '<span class="inline-block w-4 h-4 bg-purple-200 mr-2 border"></span> Purple rows indicate spike species<br>'
        )
        legend_lines_neg.append(
            '<span class="inline-block w-4 h-4 bg-purple-200 mr-2 border"></span> Purple rows indicate spike species<br>'
        )

    # Optional lines for negative control comparisons
    if args.neg_controls:
        if len(args.neg_controls) > 1:
            legend_lines.append(
                '<span class="inline-block w-4 h-4 bg-green-100 mr-2 border"></span> Green rows indicate species not found in any negative control or with a normalised abundance ratio &ge; '
                + str(ENRICHMENT_FOLD_CUTOFF)
                + ' against all negative controls in which the species is present.<br>'
            )
        else:
            legend_lines.append(
                '<span class="inline-block w-4 h-4 bg-green-100 mr-2 border"></span> Green rows indicate species not found in negative control or with a normalised abundance ratio &ge; '
                + str(ENRICHMENT_FOLD_CUTOFF)
                + '.<br>'
            )

    # Optional line for probability score
    if args.prob_score:
        legend_lines.append(
            '<span class="not-italic text-sm"><span class="font-bold text-black">median/mean probability*</span>: Median/Mean probability of the assigned taxon across reads</span>'
        )

    legend_html = '<p class="text-gray-700 italic mt-2">'+ "".join(legend_lines) + '</p>'
    legend_neg_html = '<p class="text-gray-700 italic mt-2">'+ "".join(legend_lines_neg) + '</p>'

    # Save date
    today = date.today().strftime("%Y-%m-%d")

    stats = summary_stats(f"{args.input_dir}/multiqc/multiqc_data/multiqc_data.json", args.sample_name)

    pipeline_version = trana_version(f"{args.input_dir}/pipeline_info/software_versions.yml")

    html = template.render(
        css = css_content,
        table = html_table,
        neg_control_tables = neg_control_tables,
        legend = legend_html,
        legend_neg = legend_neg_html,
        today = today,
        pipeline_version = pipeline_version,
        stats = stats,
        input_dir = Path(args.input_dir).name,
        sample_name = args.sample_name,
        neg_controls = args.neg_controls,
        analysis_type = args.analysis_type,
        low_abundance_cutoff = LOW_ABUNDANCE_CUTOFF
    )

    with open(args.output_file, "w") as f:
        f.write(html)


if __name__ == "__main__":
    main()
