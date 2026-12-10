"""Execute the preserved CRRM452 scoring scripts with a prepared input bundle."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SCRIPTS = {
    "external": ("external_models.py",),
    "clinical": ("clinical_models.py",),
    "clinical_incremental": ("clinical_incremental.py",),
    "Result4_analysis": ("04_score_and_test_profiles.py", "05_cellular_interpretation.py",
                         "07_measurement_robustness.py", "08_finalize_cellular_evidence.py"),
    "Result4_descriptive_analysis": ("score_source_profiles.py", "summarize_atlas.py"),
    "Result5_analysis": ("02_score_and_compare.py", "03_supplementary_checks.py",
                         "06_extended_measurement_checks.py"),
    "Result6_analysis": ("host_score_models.py", "host_composition.py",
                         "host_clinical_correspondence.py", "export_host_plot_values.py"),
}
DEPENDENCIES = {
    "clinical_incremental": ("clinical",),
    "Result4_descriptive_analysis": ("Result4_analysis",),
    "Result5_analysis": ("Result4_analysis",),
    "Result6_analysis": ("clinical",),
}
CELL_RESOURCE_STAGES = {"Result4_analysis", "Result5_analysis", "Result6_analysis"}


def file_hash(file):
    h = hashlib.sha256()
    with file.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def stages(section):
    if section == "all":
        return tuple(SCRIPTS)
    return (*DEPENDENCIES.get(section, ()), section)


def verified_inputs(input_bundle, selected):
    with (ROOT / "prepared_input_manifest.tsv").open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream, delimiter="\t")
                if row["analysis_role"] in selected]
    files = []
    issues = []
    for row in rows:
        rel = Path(row["analysis_path"])
        if rel.is_absolute() or ".." in rel.parts:
            raise ValueError(f"Unexpected input path {rel}")
        path = input_bundle / rel
        if not path.is_file():
            issues.append(f"missing {rel}")
        elif path.stat().st_size != int(row["bytes"]) or file_hash(path) != row["sha256"]:
            issues.append(f"size or checksum differs {rel}")
        else:
            files.append((rel, path))
    if issues:
        raise ValueError("\n".join(issues))
    return files


def execute(input_bundle, workspace, resource_root, section):
    planned = stages(section)
    if CELL_RESOURCE_STAGES.intersection(planned) and resource_root is None:
        raise ValueError("Provide --resource-root for cellular or perturbation stages")
    if workspace.exists() and (not workspace.is_dir() or any(workspace.iterdir())):
        raise ValueError(f"Use an empty replay workspace: {workspace}")
    files = verified_inputs(input_bundle, planned)
    workspace.mkdir(parents=True, exist_ok=True)
    for key in planned:
        target = workspace / key
        shutil.copytree(ROOT / "analysis" / key, target)
        for directory in ("data", "tables", "results", "audit", "logs", "models"):
            (target / directory).mkdir(exist_ok=True)
    for rel, source in files:
        target = workspace / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        if rel.parts[0] == "declared_inputs":
            target.symlink_to(source.resolve())
        else:
            shutil.copyfile(source, target)

    env = dict(os.environ)
    env["OPENBLAS_NUM_THREADS"] = env["OMP_NUM_THREADS"] = "1"
    if resource_root is not None:
        env["CRRM_RESOURCE_ROOT"] = str(resource_root)
    for key in planned:
        for script in SCRIPTS[key]:
            stage = workspace / key
            with (stage / "logs" / (Path(script).stem + ".log")).open("w") as out:
                subprocess.run([sys.executable, str(stage / "scripts" / script)],
                               cwd=stage, env=env, stdout=out, stderr=subprocess.STDOUT, check=True)
        print(f"Completed {key}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("section", choices=("all", *SCRIPTS))
    parser.add_argument("--input-bundle", type=Path, required=True)
    parser.add_argument("--workspace", type=Path, required=True)
    parser.add_argument("--resource-root", type=Path)
    args = parser.parse_args()
    execute(args.input_bundle.resolve(), args.workspace.resolve(),
            args.resource_root.resolve() if args.resource_root else None, args.section)


if __name__ == "__main__":
    main()
