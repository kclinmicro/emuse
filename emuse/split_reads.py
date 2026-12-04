import gzip
import logging
import re
from pathlib import Path

import pandas as pd
import pysam

from emuse.taxonomy import TaxTranslator

log = logging.getLogger(__name__)

DEFAULT_MIN_PROBABILITY = 0.5
AMBIGUOUS = "ambiguous"
UNCLASSIFIED = "unclassified"


def read_assignment_probabilities(path):
    probabilities = pd.read_csv(path, sep="\t", index_col=0).fillna(0)
    probabilities.index = probabilities.index.astype(str)
    probabilities.columns = probabilities.columns.astype(str)
    return probabilities


def best_assignments(probabilities):
    """Most likely and runner-up taxon per read from an Emu read-assignment table."""
    values = probabilities.to_numpy()
    tax_ids = probabilities.columns.to_numpy()
    order = values.argsort(axis=1, kind="stable")[:, ::-1]
    rows = range(len(values))
    best = pd.DataFrame({
        "read_id": probabilities.index,
        "tax_id": tax_ids[order[:, 0]],
        "probability": values[rows, order[:, 0]],
        "runner_up_tax_id": None,
        "runner_up_probability": 0.0,
    })
    if values.shape[1] > 1:
        runner_up_probability = values[rows, order[:, 1]]
        best["runner_up_tax_id"] = tax_ids[order[:, 1]]
        best.loc[runner_up_probability == 0, "runner_up_tax_id"] = None
        best["runner_up_probability"] = runner_up_probability
    return best


def file_label(tax_id, species):
    slug = re.sub(r"[^a-z0-9]+", "_", species.lower()).strip("_")
    return f"{tax_id}_{slug}" if slug and slug != tax_id else tax_id


def assign_reads(probabilities, min_probability=DEFAULT_MIN_PROBABILITY, taxonomy=None):
    taxonomy = taxonomy or TaxTranslator()
    assignments = best_assignments(probabilities)
    assignments["species"] = assignments["tax_id"].map(taxonomy.taxid_to_label)
    assignments["runner_up_species"] = assignments["runner_up_tax_id"].map(taxonomy.taxid_to_label)
    assignments["file"] = [
        file_label(tax_id, species) if probability >= min_probability else AMBIGUOUS
        for tax_id, species, probability in zip(assignments["tax_id"], assignments["species"], assignments["probability"])
    ]
    return assignments[["read_id", "tax_id", "species", "probability",
                        "runner_up_tax_id", "runner_up_species", "runner_up_probability", "file"]]


def write_split_reads(reads_path, assignments, out_dir):
    """Write each read to its file from assignments, and reads Emu didn't classify to unclassified."""
    file_by_read = dict(zip(assignments["read_id"], assignments["file"]))
    handles = {}
    counts = {}
    try:
        with pysam.FastxFile(str(reads_path)) as reads:
            for read in reads:
                label = file_by_read.get(read.name, UNCLASSIFIED)
                if label not in handles:
                    extension = "fastq" if read.quality else "fasta"
                    handles[label] = gzip.open(Path(out_dir, f"{label}.{extension}.gz"), "wt")
                handles[label].write(f"{read}\n")
                counts[label] = counts.get(label, 0) + 1
    finally:
        for handle in handles.values():
            handle.close()
    return counts


def summarise(assignments, counts):
    names = assignments.drop_duplicates("file").set_index("file")
    order = {AMBIGUOUS: 1, UNCLASSIFIED: 2}
    rows = [
        {
            "file": label,
            "tax_id": names["tax_id"].get(label) if label not in order else None,
            "species": names["species"].get(label) if label not in order else None,
            "reads": n,
        }
        for label, n in counts.items()
    ]
    rows.sort(key=lambda row: (order.get(row["file"], 0), -row["reads"], row["file"]))
    return pd.DataFrame(rows, columns=["file", "tax_id", "species", "reads"])


def split_reads(assignment_path, reads_path, out_dir, min_probability=DEFAULT_MIN_PROBABILITY, taxonomy=None):
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    assignments = assign_reads(read_assignment_probabilities(assignment_path), min_probability, taxonomy)
    counts = write_split_reads(reads_path, assignments, out_dir)
    missing = len(assignments) - sum(n for label, n in counts.items() if label != UNCLASSIFIED)
    if missing:
        log.warning(f"{missing} reads in {assignment_path} were not found in {reads_path}")
    assignments.to_csv(Path(out_dir, "read_assignments.tsv"), sep="\t", index=False)
    summary = summarise(assignments, counts)
    summary.to_csv(Path(out_dir, "summary.tsv"), sep="\t", index=False)
    return summary


def run(args):
    summary = split_reads(args.read_assignments, args.reads, args.out_dir, args.min_probability)
    print(summary.to_string(index=False))
