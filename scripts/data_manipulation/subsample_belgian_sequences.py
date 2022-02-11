"""subsample_belgian_sequences.py"""
from typing import List

import pandas as pd
from argh import dispatch_command  # type: ignore


def main(
    output_filename: str,
    max_taxa: int = 10_000,
    metadata_filename: str = "data/metadata.tsv",
    include_strains: List[str] = None,
    pango_lineage_focus: str = "B.1.617.2",
    include_nextstrain: bool = False,
) -> None:
    """main"""

    if include_strains is None:
        include_strains = []

    # remove two from max for Wuhan reference strains
    max_taxa = max_taxa - 2 - len(include_strains)
    df_full = pd.read_csv(metadata_filename, sep="\t", low_memory=False)
    df_belgium = df_full[df_full["country"] == "Belgium"]
    df_belgium = df_belgium[
        df_belgium["pango_lineage"].isin(pango_lineage_focus.split(" "))
    ]
    df_belgium = df_belgium.reset_index()

    if include_nextstrain:
        nextstrain_sequences = list_tsv_strains(
            "data/non_gisaid/nextstrain_ncov_global_metadata.tsv"
        )
    else:
        nextstrain_sequences = []

    n_belgian_taxa = max_taxa - len(nextstrain_sequences)

    if len(df_belgium) > n_belgian_taxa:
        df_belgium = df_belgium.sample(n_belgian_taxa)

    belgian_taxa = []
    for index, row in df_belgium.iterrows():
        belgian_taxa.append(row["strain"])

    all_strains = (
        ["Wuhan/WH01/2019", "Wuhan/Hu-1/2019"] + belgian_taxa + nextstrain_sequences
    )

    print(f"total strains: {len(all_strains)}")

    with open(output_filename, "w") as o_handle:
        for strain in all_strains:
            o_handle.write(f"{strain}\n")


def list_tsv_strains(nextstrain_filename: str) -> List[str]:
    """Read a nextstrain metadata tsv and return strain names.
    """

    strains = []
    with open(nextstrain_filename, "r") as f:
        for line in f.readlines():
            strains.append(line.split("\t")[0])

    return strains


if __name__ == "__main__":
    dispatch_command(main)
