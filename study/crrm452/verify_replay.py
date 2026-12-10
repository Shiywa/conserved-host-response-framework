"""Compare independent replay outputs with the reference CRRM452 result tables."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parent


def compare(reference, observed):
    specification = json.loads((ROOT / "validation/replay_checks.json").read_text())
    tolerance = specification["comparison_tolerances"]
    comparisons = []
    for result in specification["outputs_in_agreement"]:
        path = Path(result["result"])
        if path.name == "primary_epithelium":
            path = path.with_suffix(".csv")
        delimiter = "\t" if path.suffix == ".tsv" else ","
        expected, actual = (
            pd.read_csv(folder / path, sep=delimiter) for folder in (reference, observed)
        )
        if actual.shape != expected.shape or list(actual) != list(expected):
            raise ValueError(f"Schema mismatch for {path}")
        if len(actual) != result["rows"]:
            raise ValueError(f"Unexpected row count for {path}")
        for column in expected:
            left, right = expected[column], actual[column]
            if pd.api.types.is_numeric_dtype(left) and pd.api.types.is_numeric_dtype(right):
                np.testing.assert_allclose(
                    left.to_numpy(dtype=float), right.to_numpy(dtype=float),
                    equal_nan=True, err_msg=f"{path}: {column}", **tolerance
                )
            elif not left.fillna("").astype(str).equals(right.fillna("").astype(str)):
                raise ValueError(f"Different nonnumeric values in {path}: {column}")
        comparisons.append({"table":path.as_posix(), "rows":len(actual), "columns":len(actual.columns)})
    return {"tables_matched":len(comparisons), "tolerance":tolerance, "results":comparisons}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference",type=Path)
    parser.add_argument("observed",type=Path)
    parser.add_argument("--report",type=Path)
    args = parser.parse_args()
    receipt = json.dumps(compare(args.reference,args.observed),indent=2) + "\n"
    if args.report:
        args.report.write_text(receipt,encoding="utf-8")
    else:
        print(receipt,end="")


if __name__ == "__main__":
    main()
