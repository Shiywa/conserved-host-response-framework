"""Export the published type I and II interferon catalog for the airway analysis."""

import argparse
import csv
from pathlib import Path

from openpyxl import load_workbook


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("workbook", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    book = load_workbook(args.workbook,read_only=True,data_only=True)
    try:
        rows = list(book["Table S2 - Interferome Genes"].values)
    finally:
        book.close()
    if len(rows)!=2202 or tuple(rows[0])!=("Gene","IFN_Class"):
        raise ValueError("Unexpected source catalog size or headers")
    with args.output.open("w",encoding="utf-8",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)


if __name__=="__main__":
    main()
