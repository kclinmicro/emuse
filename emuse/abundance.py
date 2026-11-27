import pandas as pd


def read_rel_abundance(path):
    abundance = pd.read_csv(path, sep="\t", dtype={"tax_id": str})
    abundance = abundance.rename(columns={"estimated counts": "estimated_counts"})
    # Sort based on descending abundance
    abundance_ordered = abundance.sort_values(by="abundance", ascending=False)
    # Re-index the table
    return abundance_ordered.reset_index(drop=True)
