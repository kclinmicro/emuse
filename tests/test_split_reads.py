import gzip

import pandas as pd
import pysam
from pytest import approx

from emuse.blast import blast_agreement
from emuse.cli import main
from emuse.split_reads import assign_reads, read_assignment_probabilities

SEQ = "ACGT" * 10


class FakeTaxonomy:
    names = {"1280": "Staphylococcus aureus", "562": "Escherichia coli", "623": "Shigella flexneri",
             "1313": "Streptococcus pneumoniae"}

    def taxid_to_label(self, tax_id):
        return self.names.get(tax_id, tax_id)


def write_assignments(path):
    path.write_text(
        "\t562\t1280\t1313\n"
        "read1\t1.0\t\t\n"
        "read2\t\t0.97\t0.03\n"
        "read3\t\t0.45\t0.55\n"
        "read4\t0.34\t0.33\t0.33\n"
    )
    return path


def test_assign_reads(tmp_path):
    probabilities = read_assignment_probabilities(write_assignments(tmp_path / "assignments.tsv"))

    assignments = assign_reads(probabilities, 0.5, FakeTaxonomy()).set_index("read_id")

    assert assignments["file"].tolist() == ["562_escherichia_coli", "1280_staphylococcus_aureus",
                                            "1313_streptococcus_pneumoniae", "ambiguous"]
    assert pd.isna(assignments.loc["read1", "runner_up_tax_id"])
    assert assignments.loc["read3", ["runner_up_species", "runner_up_probability"]].tolist() == ["Staphylococcus aureus", approx(0.45)]


def test_split_reads_subcommand(tmp_path):
    reads = tmp_path / "reads.fastq.gz"
    with gzip.open(reads, "wt") as f:
        for name in ["read1", "read2", "read3", "read4", "read5"]:
            f.write(f"@{name} runid=abc\n{SEQ}\n+\n{'I' * len(SEQ)}\n")
    out_dir = tmp_path / "split"

    main(["split-reads", "-r", str(write_assignments(tmp_path / "assignments.tsv")), "-q", str(reads), "-o", str(out_dir)])

    summary = pd.read_csv(out_dir / "summary.tsv", sep="\t")
    assert summary.set_index("file")["reads"].to_dict() == {
        "562_escherichia_coli": 1, "1280_staphylococcus_aureus": 1, "1313_streptococcus_pneumoniae": 1,
        "ambiguous": 1, "unclassified": 1,
    }
    with pysam.FastxFile(str(out_dir / "unclassified.fastq.gz")) as unclassified:
        assert [read.name for read in unclassified] == ["read5"]
    assert (out_dir / "read_assignments.tsv").exists()


def test_blast_agreement():
    emu_tax_ids = pd.Series({"r1": "1280", "r2": "1280", "r3": "562", "r4": "562", "r5": "1313"})
    blast = pd.DataFrame([
        ("r1", "1280", 500), ("r1", "1313", 400),
        ("r2", "1280", 500), ("r2", "1313", 495),
        ("r3", "623", 500), ("r3", "562;623", 499),
        ("r4", "1313", 500),
    ], columns=["read_id", "tax_ids", "bitscore"])

    agreement = blast_agreement(emu_tax_ids, blast, [["Escherichia coli", "Shigella flexneri"]], FakeTaxonomy())

    assert agreement.set_index("tax_id")["blast_agreement"].to_dict() == {"1280": 0.5, "562": 0.5}
