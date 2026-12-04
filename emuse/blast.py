import pandas as pd

from emuse.taxonomy import TaxTranslator

BLAST_COLUMNS = ["read_id", "tax_ids", "bitscore"]
BEST_HIT_FRACTION = 0.98


def read_blast_results(paths):
    """BLAST tables from blastn -outfmt "6 qseqid staxids bitscore"."""
    tables = [pd.read_csv(path, sep="\t", names=BLAST_COLUMNS, dtype={"read_id": str, "tax_ids": str}) for path in paths]
    return pd.concat(tables, ignore_index=True)


def species_key(tax_id, taxonomy, species_groups):
    """Tax ID, or the species group it belongs to, so that grouped species count as one."""
    species = taxonomy.taxid_to_label(tax_id)
    for i, group in enumerate(species_groups):
        if species in group:
            return f"group_{i}"
    return tax_id


def best_hit_species(blast):
    """Tax IDs among each read's best hits (bitscore within 2% of its top hit)."""
    top = blast.groupby("read_id")["bitscore"].transform("max")
    best = blast[blast["bitscore"] >= BEST_HIT_FRACTION * top]
    tax_ids = best.assign(tax_id=best["tax_ids"].str.split(";")).explode("tax_id")
    return tax_ids.groupby("read_id")["tax_id"].agg(set)


def blast_agreement(emu_tax_ids, blast, species_groups=(), taxonomy=None):
    """Fraction of each Emu hit's BLASTed reads whose best BLAST hits are only the Emu species.

    emu_tax_ids is a Series of Emu tax IDs indexed by read ID.
    """
    taxonomy = taxonomy or TaxTranslator()
    groups = [set(group) for group in species_groups]
    blast_species = best_hit_species(blast)
    reads = emu_tax_ids[emu_tax_ids.index.isin(blast_species.index)]
    agrees = [
        {species_key(tax_id, taxonomy, groups) for tax_id in blast_species[read_id]}
        == {species_key(emu_tax_id, taxonomy, groups)}
        for read_id, emu_tax_id in reads.items()
    ]
    agreement = pd.Series(agrees, index=reads.index, dtype=bool).groupby(reads).mean()
    return agreement.rename_axis("tax_id").reset_index(name="blast_agreement")
