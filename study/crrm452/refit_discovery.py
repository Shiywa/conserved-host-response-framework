"""Refit the three discovery contrasts from preserved host count matrices."""

import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

from verify_definition import verify

ROOT = Path(__file__).resolve().parent


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts-root", required=True, type=Path)
    cli.add_argument("--human-gtf", required=True, type=Path)
    cli.add_argument("--workspace", required=True, type=Path)
    cli.add_argument("--rscript", default="Rscript")
    args = cli.parse_args()
    output = args.workspace.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        cli.error(f"Use an empty refit workspace: {output}")
    with (ROOT/"discovery"/"count_matrix_manifest.tsv").open() as handle:
        rows = list(csv.DictReader(handle,delimiter="\t"))
    files = {}
    for row in rows:
        relative = Path(row["path"])
        path = args.counts_root / relative
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != row["sha256"]:
            cli.error(f"Missing or different count matrix: {relative}")
        files[row["model"]] = path.resolve()
    original_gtf = args.human_gtf
    if not original_gtf.is_file():
        cli.error(f"Missing Ensembl gene annotation: {original_gtf}")

    sample_folder = output / "inputs"
    sample_folder.mkdir(parents=True)
    shutil.copyfile(ROOT/"discovery"/"inputs"/"discovery_libraries.tsv",
                    sample_folder/"discovery_libraries.tsv")
    index = output / "reference"
    index.mkdir()
    records = index / "human_gene_records.gtf"
    reader = gzip.open if original_gtf.suffix == ".gz" else open
    with reader(original_gtf,"rt") as inp, records.open("w") as out:
        for line in inp:
            if line.startswith("#"):
                continue
            fields = line.split("\t",3)
            if len(fields)>2 and fields[2]=="gene":
                out.write(line)
    (index/"complete.json").write_text(json.dumps({"gtf":str(records)}))
    for model, expected in (("A549",6),("mouse",6),("cotton_rat",24)):
        root = output/"counts"/model
        root.mkdir(parents=True)
        info = {"complete_discovery_cohort":True, "libraries_quantified":expected,
                "strand_mode":"reverse", "matrix":str(files[model]), "index":str(index)}
        (root/"matrix_metadata.json").write_text(json.dumps(info))
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    subprocess.run([args.rscript,"--vanilla",str(ROOT/"discovery/scripts/refit_major2_integer_counts.R"),
                    str(output),str(ROOT/"frozen/discovery_thresholds.json")],env=env,check=True)
    result = json.dumps(verify(output/"reanalysis/de"),indent=2)+"\n"
    (output/"definition_verification.json").write_text(result)
    print(result,end="")


if __name__ == "__main__":
    main()
