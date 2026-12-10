"""Compare the full granule RNA score with the archived leave-one-profile analyses."""

import argparse
import ast
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import expit


def read_ridge_fitter(script_path):
    tree = ast.parse(script_path.read_text(), filename=str(script_path))
    fitter = [node for node in tree.body
              if isinstance(node, ast.FunctionDef) and node.name == "ridge_logistic"]
    if len(fitter) != 1:
        raise ValueError("Could not locate the archived ridge-logistic fitter")
    namespace = {"np": np, "math": math, "expit": expit}
    exec(compile(ast.Module(body=fitter, type_ignores=[]), str(script_path), "exec"), namespace)
    return namespace["ridge_logistic"]


def metrics(outcomes, probabilities):
    probabilities = np.asarray(probabilities)
    safe = np.clip(probabilities, 1e-12, 1 - 1e-12)
    positive = outcomes == 1
    n_positive = int(positive.sum())
    ranks = stats.rankdata(probabilities)
    return {
        "logloss": float(-np.mean(outcomes * np.log(safe) + (1 - outcomes) * np.log1p(-safe))),
        "Brier": float(np.mean((probabilities - outcomes) ** 2)),
        "AUC": float((ranks[positive].sum() - n_positive * (n_positive + 1) / 2)
                     / (n_positive * (len(outcomes) - n_positive))),
    }


def compare_models(inc, validated_sets_file, output):
    source = inc / "scripts" / "clinical_incremental.py"
    ridge = read_ridge_fitter(source)
    member_file = inc / "parameters" / "resolved_score_members.csv"
    members = pd.read_csv(member_file)
    groups = {name: data.set_index("human_ensembl")["display_symbol"]
              for name, data in members.groupby("set_name", sort=False)}
    validated = json.loads(validated_sets_file.read_text())
    full_ids = groups["CRRM25"]
    omit_ids = groups["CRRM24"]
    assert len(full_ids) == 24 and full_ids.index.is_unique
    assert len(omit_ids) == 23 and omit_ids.index.is_unique
    assert set(full_ids.index) == set(validated["Neutrophil degranulation"])
    assert set(omit_ids.index) == set(validated["Degranulation without LCN2"])
    removed = full_ids.loc[full_ids.index.difference(omit_ids.index)]
    assert removed.tolist() == ["LCN2"]
    feature_sets = {"full": full_ids, "LCN2_omitted": omit_ids,
                    "neutrophil_reference": groups["Zhang10"], "IFN_reference": groups["IFNUnion"]}

    old_prob = inc / "tables" / "19_leave_one_unit_out_predictions.csv"
    old_metrics = inc / "tables" / "20_descriptive_out_of_fold_comparison.csv"
    old_predictions = pd.read_csv(old_prob).set_index(["dataset", "sample_id", "model"])
    old_summary = pd.read_csv(old_metrics).set_index("dataset")
    summary = []
    verified = []
    evidence_sources = [source, member_file, validated_sets_file, old_prob, old_metrics]
    scenarios = {
        "GSE246622": (36, 79),
        "GSE69606": (8, 9),
        "GSE105450": (56, 33),
        "GSE246622_RMA": (36, 79),
    }
    for dataset, (positive, reference) in scenarios.items():
        processed = inc / "data" / "processed"
        expression_file = processed / f"{dataset}_target_log_expression.csv.gz"
        metadata_file = processed / f"{dataset}_metadata.csv"
        evidence_sources.extend([expression_file, metadata_file])
        expression = pd.read_csv(expression_file, index_col=0, float_precision="round_trip")
        metadata = pd.read_csv(metadata_file).set_index("sample_id")
        assert metadata.index.is_unique and expression.index.is_unique
        assert expression.columns.tolist() == metadata.index.tolist()
        reference_cols = np.flatnonzero(metadata.reference_for_scaling.astype(str).str.lower().eq("true"))
        ref_sd = expression.iloc[:, reference_cols].std(axis=1, ddof=1)
        expression = expression.loc[np.isfinite(ref_sd) & (ref_sd > 1e-8)]
        raw = expression.to_numpy()

        if dataset == "GSE69606":
            severity = metadata.loc[metadata.visit.eq("Acute") & metadata.group.isin(["Mild", "Severe"])]
            case_ids = severity.index.tolist()
            outcomes = severity.group.eq("Severe").astype(float).to_numpy()
            clinical = np.ones((len(case_ids), 1))
        else:
            source_dataset = "GSE246622" if dataset.endswith("_RMA") else dataset
            design_file = inc.parent / "clinical" / "models" / f"{source_dataset}_adjusted_design.csv"
            evidence_sources.append(design_file)
            design = pd.read_csv(design_file).set_index("sample_id")
            case_ids = design.index.tolist()
            outcomes = design["high"].to_numpy(float)
            clinical = design.drop(columns=["high"]).to_numpy()
        assert len(case_ids) == len(set(case_ids)) == len(outcomes) == positive + reference
        assert int(outcomes.sum()) == positive
        assert metadata.loc[case_ids, "unit_id"].is_unique
        assert np.isfinite(clinical).all() and np.all(clinical[:, 0] == 1)
        case_cols = expression.columns.get_indexer(case_ids)
        assert np.all(case_cols >= 0) and set(case_cols).issubset(reference_cols)
        take = {}
        for name, genes in feature_sets.items():
            take[name] = expression.index.get_indexer(genes.index.intersection(expression.index, sort=False))
        assert len(take["full"]) == (24 if dataset in ("GSE246622", "GSE246622_RMA") else 22)
        assert len(take["LCN2_omitted"]) == len(take["full"]) - 1
        assert len(take["neutrophil_reference"]) >= 7
        assert len(take["IFN_reference"]) / len(feature_sets["IFN_reference"]) >= 0.70

        probabilities = {name: [] for name in ("baseline", "full", "LCN2_omitted")}
        for i, case in enumerate(case_cols):
            train = np.arange(len(outcomes)) != i
            reference_without_case = reference_cols[reference_cols != case]
            counts = raw[:, reference_without_case]
            mean = counts.mean(axis=1)
            sd = counts.std(axis=1, ddof=1)
            assert np.all(sd[np.unique(np.concatenate(list(take.values())))] > 1e-8)
            z = (raw[:, case_cols] - mean[:, None]) / sd[:, None]
            scores = {name: z[indices].mean(axis=0) for name, indices in take.items()}
            baseline = np.column_stack([clinical, scores["neutrophil_reference"], scores["IFN_reference"]])
            models = {
                "baseline": baseline,
                "full": np.column_stack([baseline, scores["full"]]),
                "LCN2_omitted": np.column_stack([baseline, scores["LCN2_omitted"]]),
            }
            for name, A in models.items():
                A = A.copy()
                center = A[train, 1:].mean(axis=0)
                scale = A[train, 1:].std(axis=0, ddof=1)
                scale[scale < 1e-12] = 1
                A[:, 1:] = (A[:, 1:] - center) / scale
                coefficients, _, gradient = ridge(A[train], outcomes[train], penalty=1.0)
                assert gradient < 1e-6
                probabilities[name].append(float(expit(A[i] @ coefficients)))

        for method, label in [("baseline", "Baseline"), ("LCN2_omitted", "Augmented")]:
            index = [(dataset, case, label) for case in case_ids]
            replayed = old_predictions.loc[index, "held_out_probability"].to_numpy()
            assert np.array_equal(old_predictions.loc[index, "high"].to_numpy(), outcomes)
            assert np.allclose(probabilities[method], replayed, atol=2e-8, rtol=2e-8), (dataset, method)

        baseline_metrics = metrics(outcomes, probabilities["baseline"])
        for name in ("full", "LCN2_omitted"):
            augmented_metrics = metrics(outcomes, probabilities[name])
            if name == "LCN2_omitted":
                for metric in baseline_metrics:
                    assert np.isclose(baseline_metrics[metric], old_summary.loc[dataset, "Baseline_"+metric])
                    assert np.isclose(augmented_metrics[metric], old_summary.loc[dataset, "Augmented_"+metric])
            summary.append(dict(
                dataset=dataset, role=old_summary.loc[dataset, "role"],
                augmented_score="Full 24-gene score" if name == "full" else "LCN2-omitted score",
                n_positive=positive, n_reference=reference, n_measured_subset=len(take[name]),
                **{f"Baseline_{key}": value for key, value in baseline_metrics.items()},
                **{f"Augmented_{key}": value for key, value in augmented_metrics.items()},
                logloss_improvement=baseline_metrics["logloss"] - augmented_metrics["logloss"],
                Brier_improvement=baseline_metrics["Brier"] - augmented_metrics["Brier"],
                AUC_difference=augmented_metrics["AUC"] - baseline_metrics["AUC"],
            ))
        verified.append({"dataset": dataset, "held_out_profiles": len(case_ids),
                         "baseline_and_LCN2_omitted_reproduced": True})
    output.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(summary)
    result.to_csv(output/"granule_leave_one_profile_out.csv", index=False)
    audit = {
        "reference_predictors": ["clinical covariates when available", "Zhang et al. ten-gene mean-z score",
                                 "Hallmark IFN alpha/gamma union mean-z score"],
        "penalty": 1,
        "fold_scaling": "Gene-reference parameters exclude the held-out profile. Model scaling uses training profiles.",
        "role": "Descriptive within-cohort comparison",
        "archived_replay": verified,
        "source_sha256": {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                          for p in sorted(set(evidence_sources))},
    }
    (output/"granule_leave_one_profile_out_audit.json").write_text(
        json.dumps(audit, indent=2, ensure_ascii=False)+"\n")
    print(result[["dataset", "augmented_score", "n_measured_subset", "logloss_improvement",
                  "Brier_improvement", "AUC_difference"]].to_string(index=False))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("incremental_reanalysis", type=Path)
    cli.add_argument("validated_sets", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    compare_models(args.incremental_reanalysis, args.validated_sets, args.output)
