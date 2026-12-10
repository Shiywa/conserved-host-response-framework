"""Render Figure S8 from the frozen CRRM452 memberships and gene evidence."""
from collections import defaultdict
import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

SUBSETS = (
    ("IFN-alpha", "IFN-α response", "up"),
    ("IFN-gamma", "IFN-γ response", "up"),
    ("TNF / NF-kB", "TNF/NF-κB", "up"),
    ("TLR signaling", "TLR signaling", "up"),
    ("Neutrophil degranulation", "Granule annotation", "up"),
    ("RTK signaling", "RTK signaling", "down"),
    ("Microtubule", "Microtubule", "down"),
)
WIDTH_MM = 210
HEIGHT_MM = 74
SINGLE = "#8F9FA5"
SHARED = "#237079"
INK = "#172A33"


def render(patterns, labels, out):
    plt.rcParams.update({
        "font.family": "Arial", "font.size": 7,
        "axes.labelsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5,
        "pdf.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "FigS8-CRRM452", "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(WIDTH_MM / 25.4, HEIGHT_MM / 25.4))
    fig.text(204 / WIDTH_MM, 1 - 2 / HEIGHT_MM, "Liu et al. FigS8",
             ha="right", va="top", fontsize=12)
    left, width = 36 / WIDTH_MM, 168 / WIDTH_MM
    bars = fig.add_axes([left, 1 - 38 / HEIGHT_MM, width, 27 / HEIGHT_MM])
    matrix = fig.add_axes([left, 1 - 71 / HEIGHT_MM, width, 31 / HEIGHT_MM], sharex=bars)
    xs = range(len(patterns))
    max_size = max(n for _, n in patterns)
    bars.set(xlim=(-.59, len(patterns) - .41), ylim=(0, max_size * 1.17),
             ylabel="Genes per intersection")
    bars.yaxis.grid(True, color="#E5E9EA", linewidth=0.45)
    bars.set_axisbelow(True)
    bars.tick_params(axis="x", bottom=False, labelbottom=False)
    bars.tick_params(axis="y", length=2.5, pad=2)
    for name in ("top", "right"):
        bars.spines[name].set_visible(False)

    for i, (pattern, n) in enumerate(patterns):
        color = SHARED if len(pattern) > 1 else SINGLE
        bars.bar(i, n, width=.72, color=color, linewidth=0)
        bars.text(i, n + max_size * .027, str(n), ha="center", va="bottom", color=INK)
    for i in range(len(labels)):
        if i % 2 == 0:
            matrix.axhspan(i - .5, i + .5, color="#F1F5F6", linewidth=0, zorder=0)
        matrix.scatter(xs, [i] * len(patterns), s=11, color="#BFCBD0", linewidths=0, zorder=1)
    matrix.axhline(4.5, color="#6A7A80", linewidth=.5, linestyle=(0, (2, 2)), zorder=1)
    for i, (pattern, _) in enumerate(patterns):
        color = SHARED if len(pattern) > 1 else INK
        if len(pattern) > 1:
            matrix.vlines(i, min(pattern), max(pattern), color=color, linewidth=1, zorder=2)
        matrix.scatter([i] * len(pattern), pattern, s=16, color=color, linewidths=0, zorder=3)
    matrix.set(ylim=(len(labels) - .5, -.5), yticks=range(len(labels)), yticklabels=labels)
    matrix.tick_params(axis="y", length=0, pad=5)
    matrix.tick_params(axis="x", bottom=False, labelbottom=False)
    for spine in matrix.spines.values():
        spine.set_visible(False)

    fig.savefig(out / "FigS8.pdf", metadata={"CreationDate": None})
    fig.savefig(out / "FigS8.svg", metadata={"Date": None})
    fig.savefig(out / "FigS8.png", dpi=600)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    sets = json.loads((args.frozen / "CRRM452_score_sets.json").read_text(encoding="utf-8"))
    with (args.frozen / "CRRM452_members_and_evidence.tsv").open(encoding="utf-8", newline="") as f:
        evidence = {row["human_ensembl"]: row for row in csv.DictReader(f, delimiter="\t")}

    universe = set(sets["CRRM452"])
    assert len(universe) == 452 and universe == set(evidence)
    up, down = set(sets["Up"]), set(sets["Down"])
    assert len(up) == 328 and len(down) == 124 and (up | down) == universe and not (up & down)
    assert all(evidence[g]["rebuilt_direction"] == "up" for g in up)
    assert all(evidence[g]["rebuilt_direction"] == "down" for g in down)
    members = []
    for key, _, direction in SUBSETS:
        group = set(sets[key])
        assert len(group) == len(sets[key]) and group <= (up if direction == "up" else down)
        members.append(group)

    groups = defaultdict(list)
    for gene in sorted(universe):
        key = tuple(i for i, subset in enumerate(members) if gene in subset)
        if key:
            groups[key].append(gene)
    keys = sorted(groups, key=lambda key: (-len(groups[key]), -len(key), key))
    labels = [f"{subset[1]} ({len(members[i])})" for i, subset in enumerate(SUBSETS)]
    patterns = [(key, len(groups[key])) for key in keys]

    with (args.output / "FigS8_gene_intersections.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("figure_column", "exact_subsets", "intersection_size",
                         "human_ensembl", "gene_symbol", "discovery_direction"))
        for column, key in enumerate(keys, 1):
            name = " | ".join(SUBSETS[i][1] for i in key)
            for gene in groups[key]:
                row = evidence[gene]
                writer.writerow((column, name, len(groups[key]), gene,
                                 row["display_symbol"], row["rebuilt_direction"]))

    render(patterns, labels, args.output)
    union_size = sum(map(len, groups.values()))
    print(json.dumps({
        "members": len(universe),
        "subset_union": union_size,
        "outside_seven": len(universe) - union_size,
        "shared": sum(n for pattern, n in patterns if len(pattern) > 1),
        "patterns": len(patterns),
        "ifn_pair": len(members[0] & members[1]),
        "ifn_pair_only": len(groups[(0, 1)]),
        "ifng_tnf": len(members[1] & members[2]),
        "ifn_up_union": len(members[0] | members[1]),
        "ifn_both_directions": len(sets["IFN-list overlap"]),
        "rtk_microtubule": len(members[5] & members[6]),
        "subset_sizes": [len(group) for group in members],
    }, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

