# -*- coding: utf-8
"""

Two sentence overview of the module.

Example:
    Here's how you can run this thing

        $ python example_file.py -h

Attributes:
    module_level_variable1 (int): Module level variables may be documented in
        either the Symbol’s function definition is void: end-of-fileAttributesSymbol’s function definition is void: end-of-file section of the module docstring, or in an
        inline docstring immediately following the variable.

Todo:
    * For module TODOs

"""

-*-
"""subsample_b1214.py

This module subsamples the GISAID nextmeta file to create a sequence
list for ML analysis.

Example:
    This script prints to stdout, so it is recommended to pipe the
    output into a file.

        $ python subsample_b1214.py > outputfile.txt

Todo:
    * For module TODOs

"""
import sys
from typing import Dict, List, Set

import pandas as pd


def main():
    """

    Returns:
        None

    """
    df = pd.read_csv("data/metadata.tsv", sep="\t")

    all_lineages = ["B.1.214",
                    "B.1.214.1",
                    "B.1.214.2",
                    "B.1.214.2",
                    "B.1.214.3",
                    "B.1.214.4"]

    # Countries that we expect B.1.214 may have arisen within
    countries = ["Central African Republic",
                 "Angola",
                 "Republic of the Congo",
                 "Democratic Republic of the Congo",
                 "Gabon",
                 "Rwanda",
                 "Equatorial Guinea",
                 "Zimbabwe",
                 "Senegal"]

    # Context lineages:
    cl = {"A.2.5": 500}

    latest = "2021-07-07"  # latest date that we care about in this project

    ns_lineages = build_strain_list(df, all_lineages, countries, cl, latest)

    print_sequence_set(ns_lineages)


def add_strains_to_set(df: pd.DataFrame, s: Set[str]):
    """Add all strain names in a given dataframe to a set

    Args:
       df: pd.DataFrame Handle to the dataframe that will be used
       s: set Handle to the set that will be modified (in place)

    Returns:
        None

    """
    for index, row in df.iterrows():
        s.add(row["strain"])


def build_strain_list(df: pd.DataFrame,
                      lineages: List[str],
                      countries: List[str],
                      context_lineages: Dict[str, int],
                      latest_date: str):
    """

    Args:
       df: pd.DataFrame ${1:arg1}
       lineages: List[str] ${2:arg2}
       countries: List[str] ${3:arg3}
       latest_date: str

    Returns:


    """
    # Store all the taxa that we've added in a set (deduplicates)
    all_lineages = set(["Wuhan/WH01/2019", "Wuhan/Hu-1/2019"])

    # Ignore out of range dates
    df = df[df["date"] <= latest_date]

    # Handle lineages of interest first
    df_target = df[df["pango_lineage"].isin(lineages)]
    print(f"Taxa in {', '.join(lineages)}: {len(df_target)}", file=sys.stderr)
    add_strains_to_set(df_target, all_lineages)

    # Handle context from countries of interest
    df_countries = df[df["country"].isin(countries)]
    df_countries = df_countries.sample(n=min(1000, len(df_countries)))
    print(f"Taxa in {', '.join(countries)}: {len(df_countries)}", file=sys.stderr)
    add_strains_to_set(df_countries, all_lineages)

    for key in context_lineages.keys():
        df_cl = df[df["pango_lineage"] == key].sample(n=context_lineages[key])
        print(f"Taxa in {key}: {len(df_cl)}", file=sys.stderr)
        add_strains_to_set(df_cl, all_lineages)

        # Add buffer of additional context sequences
    df = df[df["pango_lineage"].isin(lineages) == False]
    df = df[df["country"].isin(countries) == False]
    df = df.sample(n=500)
    for index, row in df.iterrows():
        all_lineages.add(row["strain"])

    return all_lineages


def print_sequence_set(s: Set[str]):
    """Take in a set of sequences, convert it to a list, sort it, and print it

    Args:
       s: Set[str] The set of strain names that will get printed to stdout.

    Returns:
        None

    """
    s = sorted(list(s))
    for strain in s:
        print(strain)


if __name__=="__main__":
    main()
