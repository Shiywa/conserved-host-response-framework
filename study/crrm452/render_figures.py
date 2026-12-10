"""Render CRRM452 figures from frozen definitions or checksummed figure inputs."""

import argparse
import csv
import os
from pathlib import Path
import shutil
import subprocess
import sys

from run_scoring import ROOT, file_hash


FAMILIES = ("discovery", "external", "clinical", "clinical_incremental",
            "Result4_analysis", "Result5_analysis", "Result6_analysis")


def render(section, inputs, output):
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError("Use an empty figure output directory")
    selected = FAMILIES if section=="all" else () if section=="S8" else (section,)
    if selected and inputs is None:
        raise ValueError("Provide --inputs for the prepared figure input files")
    with (ROOT/"figure_input_manifest.tsv").open(newline="") as stream:
        selected_rows = [r for r in csv.DictReader(stream,delimiter="\t") if r["family"] in selected]
    copies, problems = [], []
    for row in selected_rows:
        rel = Path(row["family"])/row["relative_path"]
        src = ROOT/row["bundled_path"] if row["bundled_path"] else inputs/rel
        if not src.is_file() or src.stat().st_size!=int(row["bytes"]) or file_hash(src)!=row["sha256"]:
            problems.append(str(rel))
        else:
            copies.append((src,output/rel))
    if problems:
        raise ValueError("Missing or different figure inputs:\n" + "\n".join(problems))
    env = dict(os.environ)
    env.setdefault("MPLCONFIGDIR",str(output/"matplotlib-cache"))
    env.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    for src, dest in copies:
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,dest)
    if "Result5_analysis" in selected and "Result4_analysis" not in selected:
        helper = output/"Result4_analysis/scripts/plot.py"
        helper.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/"figures/Result4_analysis/scripts/plot.py",helper)
    for family in selected:
        stage = output/family
        for folder in ("scripts","figures","logs","audit","tables"):
            (stage/folder).mkdir(parents=True,exist_ok=True)
        script = stage/"scripts/plot.py"
        shutil.copyfile(ROOT/"figures"/family/"scripts/plot.py",script)
        subprocess.run([sys.executable,str(script)],cwd=stage,env=env,check=True)
    if section in ("all","S8"):
        subprocess.run([sys.executable,str(ROOT/"figures/plot_FigS8.py"),
                        "--frozen",str(ROOT/"frozen"),"--output",str(output/"S8")],env=env,check=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("section",choices=("all","S8",*FAMILIES))
    cli.add_argument("--inputs",type=Path)
    cli.add_argument("--output",type=Path,required=True)
    args=cli.parse_args()
    render(args.section,args.inputs.resolve() if args.inputs else None,args.output.resolve())


if __name__=="__main__":
    main()
