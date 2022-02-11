"""extract_nextstrain_seq_list.py

Prints the first column of a nextstrain (or any) tsv to stdout.

Example:
    One such metadata tsv for Emma Hodcroft's sars-cov-2 21A.Delta build can be
    downloaded from https://nextstrain.org/groups/neherlab/ncov/21A.Delta
    by navigating to the bottom of the page and selecting
        Download Data -> Acknowledgements (TSV) -> rename file to download.tsv

        $ python extract_nextstrain_seq_list.py download.tsv
"""
from argh import dispatch_command  # type: ignore


def print_tsv_strains(nextstrainFilename: str) -> None:
    """Read a nextstrain metadata tsv and print
          all the strains it contains to stdout.
    """

    with open(nextstrainFilename, "r") as f:
        for line in f.readlines():
            print(line.split("\t")[0])


if __name__ == "__main__":
    dispatch_command(print_tsv_strains)
