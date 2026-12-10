"""Score the fixed CRRM partitions in two GEO airway datasets with IFN-only contrasts."""

import argparse
import csv
import gzip
import hashlib
import itertools
from io import StringIO
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


ARRAY_TREATMENTS = {"no": "Control", "IFNa": "IFN-alpha", "IFNb": "IFN-beta",
                    "IFNg": "IFN-gamma", "IFNL1": "IFN-lambda1", "IFNL3": "IFN-lambda3"}
NASAL_TREATMENTS = {"Control": "Control", "IFN-B1": "IFN-beta", "IFN-L1": "IFN-lambda1",
                    "IFN-L2": "IFN-lambda2", "IFN-L3": "IFN-lambda3", "IFN-L4": "IFN-lambda4"}


def read_geo_matrix(path):
    sample_fields = {}
    with gzip.open(path, "rt", newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if not row:
                continue
            tag = row[0].rstrip()
            if tag == "!series_matrix_table_begin":
                break
            if tag.startswith("!Sample_"):
                sample_fields.setdefault(tag[len("!Sample_"):], []).append(row[1:])
        else:
            raise ValueError(f"GEO matrix start marker absent in {path}")
        table_header = next(handle)
        table = [table_header]
        for line in handle:
            if line.startswith("!series_matrix_table_end"):
                break
            table.append(line)
    metadata = pd.DataFrame({"sample": sample_fields["geo_accession"][0],
                             "title": sample_fields["title"][0],
                             "source": sample_fields["source_name_ch1"][0]})
    assert metadata["sample"].is_unique
    for source_field in ("characteristics_ch1", "description"):
        for entries in sample_fields.get(source_field, []):
            fields = [v.partition(": ") for v in entries]
            if fields and all(v[1] for v in fields) and len({v[0] for v in fields}) == 1:
                label = fields[0][0]
                if label not in metadata:
                    metadata[label] = [v[2] for v in fields]
    expression = pd.read_csv(StringIO("".join(table)), sep="\t", index_col=0)
    assert tuple(expression.columns) == tuple(metadata["sample"])
    return metadata, expression


def read_platform(path, symbols):
    probes = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("!platform_table_begin"):
                break
        else:
            raise ValueError(f"Platform table missing: {path}")
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["ID"] == "!platform_table_end":
                break
            gene = symbols.get(row["GENE_SYMBOL"].strip())
            if row["CONTROL_TYPE"] == "FALSE" and gene:
                probe = row["ID"]
                if probe in probes:
                    raise ValueError(f"Duplicate mapped probe {probe}")
                probes[probe] = gene
    return probes


def bronchial_data(inputs, symbols):
    meta, signal = read_geo_matrix(inputs / "GSE209727_series_matrix.txt.gz")
    assert len(meta) == 27 and set(meta["source"]) == {"NHBE"}
    assert set(meta["treatment"]) == set(ARRAY_TREATMENTS)
    assert meta["donor no."].nunique() == 6
    assert float(signal.quantile(.5).median()) < 20 and signal.to_numpy().min() < 0
    probes = read_platform(inputs / "GPL21185_full.txt", symbols)
    keep = signal.index.intersection(probes)
    mapped = signal.loc[keep].set_axis([probes[x] for x in keep])
    expression = mapped.groupby(level=0).median()
    metadata = meta.assign(condition=meta["treatment"].map(ARRAY_TREATMENTS),
                           donor=meta["donor no."].astype(str),
                           stratum="Array")
    return metadata[["sample", "condition", "donor", "stratum"]], expression


def nasal_data(inputs):
    meta, empty_matrix = read_geo_matrix(inputs / "GSE342661_series_matrix.txt.gz")
    assert empty_matrix.empty and len(meta) == 180
    assert set(meta["source"]) == {"human nasal epithelial culture"}
    assert set(meta["time"]) == {"6h", "24h", "72h"} and set(meta["treatment"]) == set(NASAL_TREATMENTS)
    rep = meta["title"].str.extract(r"biol rep (\d+), (a|ab)$")
    assert not rep.isna().any().any() and set(rep[0]) == set("12345")
    assert (meta["route"].map({"apical-only": "a", "apical-basal": "ab"}) == rep[1]).all()
    meta = meta.assign(donor=rep[0], stratum=rep[1], condition=meta["treatment"].map(NASAL_TREATMENTS))
    table = inputs / "GSE342661_counts_tpm.matrix.gz"
    with gzip.open(table, "rt", newline="") as stream:
        header = next(csv.reader(stream, delimiter="\t"))
    assert len(header) == 181 and header.count("") == 1
    libraries = [item for item in header if item]
    library_keys = [re.sub(r"_L\d+\.genes\.results$", "", name) for name in libraries]
    assert len(set(library_keys)) == len(libraries) == 180 and set(library_keys) == set(meta["Library name"])
    library_to_sample = dict(zip(meta["Library name"], meta["sample"]))
    column_labels = [library_to_sample[key] for key in library_keys]
    matched = meta.loc[meta["time"] == "24h", ["sample","condition","donor","stratum"]].copy()
    samples = list(matched["sample"])
    assert len(samples) == 60 and matched.groupby(["condition","donor","stratum"]).size().eq(1).all()
    assert matched.groupby("condition")["donor"].nunique().eq(5).all()
    tpm = pd.read_csv(table, sep="\t", compression="gzip", skiprows=1, header=None,
                      names=["human_ensembl", *column_labels], usecols=["human_ensembl", *samples])
    tpm["human_ensembl"] = tpm["human_ensembl"].str.replace(r"\.\d+$", "", regex=True)
    tpm = tpm.loc[tpm["human_ensembl"].str.fullmatch(r"ENSG\d+")].set_index("human_ensembl")
    assert tpm.index.is_unique and np.isfinite(tpm.to_numpy()).all() and (tpm.to_numpy() >= 0).all()
    return matched, np.log2(tpm + 1)


def paired_summary(delta):
    d = np.asarray(delta)
    n = len(d)
    assert n >= 3 and np.isfinite(d).all()
    mean = float(d.mean())
    se = float(d.std(ddof=1) / np.sqrt(n))
    half_width = float(stats.t.ppf(.975, n - 1) * se)
    p = float(2 * stats.t.sf(abs(mean / se), n - 1)) if se > 0 else float(mean == 0)
    signs = np.asarray(list(itertools.product((-1, 1), repeat=n)), dtype=int)
    p_exact = float(np.mean(np.abs(signs @ d / n) >= abs(mean) - 1e-12))
    return dict(n_donors=n, observed_positive=int((d > 0).sum()), estimate=mean,
                CI95_low=mean-half_width, CI95_high=mean+half_width,
                paired_t_P=p, exact_signflip_P=p_exact)


def bh(p):
    order = np.argsort(p)
    correction = np.empty(len(p))
    scaled = p[order] * len(p) / np.arange(1, len(p)+1)
    correction[order] = np.minimum(1., np.minimum.accumulate(scaled[::-1])[::-1])
    return correction


def analyze_airway(metadata, expression, groups, signs, dataset):
    assert set(metadata["sample"]) == set(expression.columns)
    assert set(metadata["condition"]).issuperset({"Control"})
    key = ["condition", "donor", "stratum"]
    biological = (expression.loc[:, metadata["sample"]].T
                  .join(metadata.set_index("sample")[key])
                  .groupby(key, sort=True).mean().T)
    complete = np.isfinite(biological.to_numpy()).all(axis=1)
    sd = biological.std(axis=1, ddof=1)
    expressed = sd[(sd > 1e-8) & complete].index
    normalized = biological.loc[expressed].sub(biological.loc[expressed].mean(axis=1), axis=0)
    normalized = normalized.div(sd.loc[expressed], axis=0)
    results, donor_rows, coverage = [], [], []
    score_vectors = {}
    for name, genes in groups.items():
        indices = normalized.index.intersection(genes)
        assert len(indices) >= 5 and len(indices)/len(genes) >= .5, (dataset, name, len(indices))
        vectors = normalized.loc[indices].mul(signs.loc[indices], axis=0)
        score_vectors[name] = vectors.mean(axis=0)
        coverage.append(dict(dataset=dataset, score=name, nominal_members=len(genes),
                             measured_members=len(indices),
                             up_measured=int((signs.loc[indices] == 1).sum()),
                             down_measured=int((signs.loc[indices] == -1).sum())))
    series = pd.DataFrame(score_vectors)
    control = series.xs("Control", level="condition")
    for treatment in sorted(set(metadata["condition"]) - {"Control"}):
        exposed = series.xs(treatment, level="condition")
        assert exposed.index.isin(control.index).all()
        matched_delta = exposed.subtract(control.loc[exposed.index]).groupby(level="donor").mean()
        if dataset == "GSE342661":
            assert exposed.groupby(level="donor").size().eq(2).all()
        for metric in matched_delta:
            results.append(dict(dataset=dataset, cytokine=treatment, score=metric,
                                **paired_summary(matched_delta[metric])))
        d = matched_delta.reset_index().assign(dataset=dataset, cytokine=treatment)
        donor_rows.append(d)
    out = pd.DataFrame(results).merge(pd.DataFrame(coverage), on=["dataset","score"], validate="many_to_one")
    for p in ["paired_t_P", "exact_signflip_P"]:
        out[p + "_BH5"] = out.groupby("score")[p].transform(lambda x: bh(x.to_numpy()))
    return out, pd.concat(donor_rows, ignore_index=True), pd.DataFrame(coverage)


def score_partition(sets_path, panel_path, background_path, input_dir, output):
    sets = json.loads(sets_path.read_text())
    signs = pd.read_csv(panel_path, sep="\t").set_index("human_ensembl")["rebuilt_direction"].map({"up": 1,"down": -1})
    background = pd.read_csv(background_path)
    assert len(background) == background["human_ensembl"].nunique() == 9394
    assert background["display_symbol"].is_unique
    symbols = dict(zip(background["display_symbol"], background["human_ensembl"]))
    groups = {k: sets[k] for k in ("IFN-list overlap","Outside IFN lists")}
    assert len(signs) == 452 and signs.notna().all()
    assert len(groups["IFN-list overlap"]) == 89 and len(groups["Outside IFN lists"]) == 363
    assert set(groups["IFN-list overlap"]).isdisjoint(groups["Outside IFN lists"])
    assert set(groups["IFN-list overlap"]).union(groups["Outside IFN lists"]) == set(signs.index)
    catalog_path = input_dir / "Gaudet_2026_IFN_types_I_II.tsv"
    catalog = pd.read_csv(catalog_path, sep="\t").set_index("Gene")["IFN_Class"]
    assert catalog.index.is_unique and len(catalog) == 2201
    assert catalog.value_counts().to_dict() == {"Type I": 778, "Both": 765, "Type II": 658}
    rows = []
    annotations = background.set_index("human_ensembl")["display_symbol"].loc[signs.index].to_frame()
    annotations["frozen_direction"] = signs.map({1:"up",-1:"down"})
    annotations["Hallmark_IFN_reference"] = annotations.index.isin(groups["IFN-list overlap"])
    annotations["broader_IFN_class"] = annotations["display_symbol"].map(catalog)
    for label, ids in [("Common tested background",background["human_ensembl"].tolist()),
                       ("CRRM452",sets["CRRM452"]),*groups.items(),
                       ("Granule annotation subset",sets["Neutrophil degranulation"])]:
        sy = background.set_index("human_ensembl")["display_symbol"].loc[ids]
        counts = sy.map(catalog).value_counts()
        rows.append(dict(gene_set=label,n_genes=len(ids),reference_matches=int(counts.sum()),
                         type_I_only=int(counts.get("Type I",0)),type_II_only=int(counts.get("Type II",0)),
                         both_classes=int(counts.get("Both",0))))
    catalog_overlap = pd.DataFrame(rows)

    diagnostic = {"Outside-list up members": [x for x in groups["Outside IFN lists"] if signs[x]==1],
                  "Outside-list down members": [x for x in groups["Outside IFN lists"] if signs[x]==-1]}
    full_groups = dict(groups, **diagnostic)
    meta, ex = bronchial_data(input_dir, symbols)
    nasal_meta,nasal_ex = nasal_data(input_dir)
    results, donor_deltas, coverage = [], [], []
    for gse, m, e in [("GSE209727",meta,ex),("GSE342661",nasal_meta,nasal_ex)]:
        r,d,c = analyze_airway(m,e,full_groups,signs,gse)
        results.append(r); donor_deltas.append(d); coverage.append(c)
    stats_all = pd.concat(results,ignore_index=True)
    assert set(stats_all.groupby(["dataset","score"]).size()) == {5}
    output.mkdir(parents=True,exist_ok=True)
    used_inputs = [sets_path,panel_path,background_path,catalog_path,
                   input_dir/"Gaudet_Supplementary_File_S1.xlsx",input_dir/"GPL21185_full.txt",
                   input_dir/"GSE209727_series_matrix.txt.gz",input_dir/"GSE342661_series_matrix.txt.gz",
                   input_dir/"GSE342661_counts_tpm.matrix.gz"]
    audit = {
        "inputs_sha256": {str(x): hashlib.sha256(x.read_bytes()).hexdigest() for x in used_inputs},
        "scoring": "Signed mean of within-study gene z scores, donor-matched contrasts",
        "source_blocks": {"GSE209727":"all deposited study arrays, duplicate donor-condition profiles averaged",
                          "GSE342661":"24-hour TPM matrices, equal-weight contrast across source strata within donor"},
        "same_donor_tests": "paired t means and pointwise intervals; exhaustive two-sided sign flips",
        "multiplicity": "BH separately over five IFN arms, each study and each partition",
        "catalog_datasets_include_neither_GEO_series": True,
    }
    catalog_overlap.to_csv(output/"broad_IFN_catalog_overlap.tsv",sep="\t",index=False)
    annotations.to_csv(output/"CRRM452_IFN_catalog_membership.tsv",sep="\t")
    stats_all.to_csv(output/"airway_IFN_only_effects.tsv",sep="\t",index=False)
    pd.concat(coverage).to_csv(output/"airway_IFN_score_coverage.tsv",sep="\t",index=False)
    pd.concat(donor_deltas).to_csv(output/"airway_IFN_paired_donor_deltas.tsv",sep="\t",index=False)
    (output/"analysis_audit.json").write_text(json.dumps(audit,ensure_ascii=False,indent=2)+"\n")
    print(catalog_overlap.to_string(index=False))
    print(stats_all.loc[stats_all["score"].isin(groups), ["dataset","cytokine","score","n_donors","observed_positive",
           "measured_members","estimate","CI95_low","CI95_high","paired_t_P_BH5","exact_signflip_P"]].to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("sets", "panel", "background", "inputs", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    score_partition(args.sets,args.panel,args.background,args.inputs,args.out)
