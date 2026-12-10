"""Link the existing prepared inputs into the archive's expected layout."""

import argparse
import csv
from pathlib import Path

from run_scoring import ROOT, SCRIPTS, file_hash, stages


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--root", action="append", default=[], metavar="NAME=PATH",
                     help="Named root in prepared_source_layout.tsv")
    cli.add_argument("--output", required=True, type=Path)
    cli.add_argument("--section", choices=("all", *SCRIPTS),
                     help="Link inputs for this section and its dependencies. Omit to verify the entire input inventory.")
    args = cli.parse_args()
    roots = {}
    for value in args.root:
        name, delimiter, path = value.partition("=")
        if not delimiter or not name or not path:
            cli.error(f"Expected NAME=PATH, received {value}")
        roots[name]=Path(path).resolve()
    output = args.output.resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        cli.error(f"Use an empty output directory: {output}")
    with (ROOT/"prepared_source_layout.tsv").open(newline="") as f:
        sources = {r["analysis_path"]: r for r in csv.DictReader(f,delimiter="\t")}
    with (ROOT/"prepared_input_manifest.tsv").open(newline="") as f:
        expected = list(csv.DictReader(f,delimiter="\t"))
    if args.section:
        selected = set(stages(args.section))
        expected = [row for row in expected if row["analysis_role"] in selected]
    plan = []
    missing = []
    for entry in expected:
        rel = entry["analysis_path"]
        origin = sources[rel]
        root = roots.get(origin["root_name"])
        path = (root/origin["source_relative_path"]) if root else None
        if path and path.is_file() and file_hash(path)==entry["sha256"]:
            plan.append((rel,path.resolve()))
        else:
            missing.append(f'{rel} from {origin["root_name"]}/{origin["source_relative_path"]}')
    if missing:
        cli.error("Supply the verified files for:\n" + "\n".join(missing))
    output.mkdir(parents=True,exist_ok=True)
    for rel, source in plan:
        link=output/rel
        link.parent.mkdir(parents=True,exist_ok=True)
        link.symlink_to(source)
    print(f"Linked and verified {len(plan)} prepared inputs.")


if __name__ == "__main__":
    main()
