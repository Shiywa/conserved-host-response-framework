"""Check the frozen CRRM452 definition using the original membership rules."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "discovery" / "scripts"))
from compare_major2_crrm_membership import native_evidence, new_membership, project_models, read_table


def verify(de):
    frozen = ROOT / "frozen"
    config = json.loads((frozen / "discovery_thresholds.json").read_text())
    stats, admitted = native_evidence(
        de, {"fdr": config["per_family_q_lt"], "abs_logFC": config["per_family_abs_log2FC_gt"]}
    )
    graph = read_table(frozen / "mouse_human_babelgene22.9_one_to_one.csv")
    bridge = read_table(frozen / "cotton_rat_mouse_gene_bridge.tsv")
    background, _, selected = new_membership(project_models(graph, bridge, admitted, primary=True), stats)
    reported_background = {x["human_ensembl"] for x in read_table(frozen / "joint_tested_background.csv")}
    members = read_table(frozen / "CRRM452_members_and_evidence.tsv")
    reported = {x["human_ensembl"]: x["rebuilt_direction"] for x in members}
    sets = json.loads((frozen / "CRRM452_score_sets.json").read_text())
    if not len(background) == 9394 or background != reported_background:
        raise ValueError("The common tested background differs from the frozen background")
    if len(members) != 452 or selected != reported:
        raise ValueError("The gene identities or directions differ from the frozen module")
    if set(sets["CRRM452"]) != set(reported):
        raise ValueError("The score definition and evidence table disagree")
    if any(set(sets[key]) != {g for g, sign in reported.items() if sign == key.lower()}
           for key in ("Up", "Down")):
        raise ValueError("The directions encoded in the scoring sets differ")
    sizes = Counter(selected.values())
    if sizes != {"up":328, "down":124}:
        raise ValueError("Unexpected member direction counts")
    return {"tested_background":len(background), "members":len(selected), "directions":dict(sizes),
            "identities_and_directions_match":True}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--de-directory", type=Path, default=ROOT / "tests" / "fixtures" / "native_de")
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    result = json.dumps(verify(args.de_directory), indent=2) + "\n"
    if args.output:
        args.output.write_text(result)
    print(result, end="")


if __name__ == "__main__":
    main()
