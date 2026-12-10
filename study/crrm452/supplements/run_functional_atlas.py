"""Stage the recorded annotation inputs and execute the CRRM452 functional atlas."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import shutil
import subprocess
from zipfile import ZipFile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--workspace",type=Path,required=True)
    args = parser.parse_args()
    out = args.workspace.resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):
        parser.error("Use an empty annotation workspace")
    provider = HERE/"annotation_source_files.json"
    records = json.loads(provider.read_text())
    for row in records:
        source = args.inputs/row["name"]
        if not source.is_file() or checksum(source)!=row["sha256"]:
            parser.error(f"Missing or different annotation source: {row['name']}")
    for folder in ("parameters","scripts","evidence","data/public","data/processed","tables","logs"):
        (out/folder).mkdir(parents=True,exist_ok=True)
    for row in records:
        shutil.copyfile(args.inputs/row["name"],out/"data/public"/row["name"])
    with ZipFile(out/"data/public/Reactome_pathways.gmt.zip") as archive:
        (out/"data/public/ReactomePathways.gmt").write_bytes(archive.read("ReactomePathways.gmt"))
    shutil.copyfile(provider,out/"evidence/public_source_downloads.json")
    config = {"inputs":{}}
    for name, src in {
        "joint_background_452.csv":ROOT/"frozen/joint_tested_background.csv",
        "panel_452.csv":ROOT/"analysis/external/parameters/frozen_CRRM388.csv",
    }.items():
        copy = out/"parameters"/name
        shutil.copyfile(src,copy)
        config["inputs"][name] = {"path":str(copy),"sha256":checksum(copy)}
    (out/"parameters/functional_comparison_plan_v1.json").write_text(json.dumps(config,indent=2)+"\n")
    script = out/"scripts/replay_functional_atlas.R"
    shutil.copyfile(HERE/script.name,script)
    subprocess.run(["Rscript","--vanilla",str(script)],cwd=out,check=True)


if __name__=="__main__":
    main()
