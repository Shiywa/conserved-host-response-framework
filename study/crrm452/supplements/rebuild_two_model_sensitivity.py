"""Apply the archived two-model sensitivity rule to the integer-count evidence."""

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def select(effects):
    signs = [direction for _, direction in effects]
    if len(signs) < 2 or len(set(signs)) != 1:
        return None
    return signs[0]


def main(recount, archive, work, output):
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "discovery" / "scripts"))
    from compare_major2_crrm_membership import MODELS, native_evidence, project_models, read_table, yes
    from prepare_major2_downstream_check import needed_gene_symbols

    phase = archive / "phase05_mapping_corrected_reconstruction"
    historical = read_table(phase / "construction/experimental_consensus/all_mapped_gene_evidence.csv")
    original = read_table(phase / "tables/04_CRRM_v2_broad1980_members.csv")
    old = {r["human_ensembl"]: r["frozen_direction"] for r in original}
    check = {}
    for row in historical:
        passes = []
        for model in MODELS:
            if yes(row[f"{model}_mapped_and_tested"]):
                effect = float(row[f"{model}_log2FC"])
                q = float(row[f"{model}_FDR"])
                if q < .05 and abs(effect) > .58:
                    passes.append((model, "up" if effect > 0 else "down"))
        decision = select(passes)
        if decision:
            check[row["human_ensembl"]] = decision
    assert len(old) == 1980 and check == old

    latest = recount / "reanalysis/cotton_stat1_stat4_recount/reanalysis"
    stats, admitted = native_evidence(latest / "de", {"fdr": .05, "abs_logFC": .58})
    graph = read_table(phase / "mapping/babelgene22.9_mouse_human_one_to_one.csv")
    bridge = read_table(latest / "orthology/cotton_rat_mouse_gene_bridge.tsv")
    projection = project_models(graph, bridge, admitted, primary=True)
    tested = set().union(*(projections.keys() for projections in projection.values()))
    members = []
    for gene in sorted(tested):
        supported = []
        n_tested = 0
        for model in MODELS:
            stat = stats[model].get(projection[model].get(gene))
            if stat:
                n_tested += 1
                if stat[2]:
                    supported.append((model, "up" if stat[0] > 0 else "down"))
        direction = select(supported)
        if direction:
            row = dict(human_ensembl=gene, frozen_direction=direction,
                       direction_multiplier=1 if direction == "up" else -1,
                       n_tested_models=n_tested, n_supporting_models=len(supported),
                       supporting_models=";".join(model for model, _ in supported))
            members.append(row)

    audit = work / "reanalysis/panel_impact"
    locked = {r["human_ensembl"]: r["frozen_direction"] for r in read_table(audit / "452/core.csv")}
    rebuilt = {r["human_ensembl"]: r["frozen_direction"] for r in members}
    assert {r["human_ensembl"]:r["frozen_direction"] for r in members if r["n_supporting_models"] == 3} == locked
    symbols = {r["human_ensembl"]: r["display_symbol"] for r in historical if r["display_symbol"]}
    symbols.update({r["human_ensembl"]: r["display_symbol"] for r in read_table(audit / "452/core.csv")})
    reference = json.loads((recount / "references/A549_STAR/complete.json").read_text())
    missing = set(rebuilt) - symbols.keys()
    if missing:
        symbols.update(needed_gene_symbols(Path(reference["gtf"]), missing))
    for row in members:
        row["display_symbol"] = symbols.get(row["human_ensembl"], row["human_ensembl"])
    output.mkdir(parents=True, exist_ok=True)
    with (output / "CRRM452_扩展池成员.csv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(members[0]))
        writer.writeheader()
        writer.writerows(members)
    report = dict(original=1980, rebuilt=len(rebuilt), shared=len(old.keys() & rebuilt.keys()),
                  shared_same_direction=sum(rebuilt[g] == old[g] for g in old.keys() & rebuilt.keys()),
                  directions=dict(Counter(rebuilt.values())), strict_members_reproduced=len(locked),
                  two_model_only=len(rebuilt) - len(locked))
    (output / "broad_pool_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    main(*map(Path,sys.argv[1:]))
