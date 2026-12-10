"""Export editor-requested full-subset estimates and Fig. S7 plot values."""

import ast
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def clinical_models(panel):
    root = panel / "clinical_incremental"
    script = root / "scripts/clinical_incremental.py"
    module = ast.parse(script.read_text())
    functions = [node for node in module.body if isinstance(node, ast.FunctionDef)
                 and node.name in {"hc3", "welch", "adjust"}]
    assert len(functions) == 3
    env = {"np": np, "stats": stats}
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(script), "exec"), env)
    hc3, welch, adjust = (env[name] for name in ("hc3", "welch", "adjust"))
    samples = pd.read_csv(root / "tables/05_exploratory_sample_scores.csv")
    available = pd.read_csv(root / "tables/06_score_eligibility.csv")
    declared = pd.read_csv(root / "tables/08_conditional_clinical_models.csv")
    models = ["Clinical", "Clinical+Zhang10", "Clinical+IFNUnion", "Clinical+Zhang10+IFNUnion"]
    rows = []
    for dataset in ("GSE246622", "GSE69606"):
        c = samples.loc[samples.dataset.eq(dataset)].set_index("sample_id")
        prior = declared.loc[declared.dataset.eq(dataset) & declared.target.eq("CRRM24")].set_index("model")
        covered = available.loc[available.dataset.eq(dataset) & available.set_name.eq("CRRM25")].iloc[0]
        assert covered.n_nominal == 24 and covered.eligible
        base_fields = dict(dataset=dataset, subset="Full Reactome R-HSA-6798695",
                           member_count=24, measured_members=int(covered.n_measured))
        for model in models:
            record = prior.loc[model]
            design = pd.read_csv(root / record.design_file)
            cols = design.columns[1:-1].tolist()
            matrix = design[cols].to_numpy()
            score = c.loc[design.sample_id, "score_CRRM25"].to_numpy()
            replayed = hc3(design.outcome_score, matrix, cols)
            for field in ("effect", "CI95_low", "CI95_high", "p_value"):
                np.testing.assert_allclose(replayed[field], record[field], atol=1e-11, rtol=1e-8)
            if model == "Clinical":
                high = design.high.astype(bool)
                rows.append(dict(**base_fields, model="Unadjusted Welch", n=len(score),
                                 n_positive=int(high.sum()), n_reference=int((~high).sum()),
                                 **welch(score, high)))
            rows.append(dict(**base_fields, model=model, **hc3(score, matrix, cols)))
    table = pd.DataFrame(rows)
    joint = table.model.eq("Clinical+Zhang10+IFNUnion")
    assert joint.sum() == 2 and len(table) == 10
    table["joint_model_Holm2_P"] = np.nan
    table.loc[joint, "joint_model_Holm2_P"] = adjust(table.loc[joint, "p_value"], n=2)
    table["role"] = "Editorial sensitivity requested after first decision"
    table.to_csv(root / "tables/editorial_full_branch_models.csv", index=False)
    print(table.loc[joint, ["dataset", "effect", "CI95_low", "CI95_high", "joint_model_Holm2_P"]].to_string(index=False))


def host_plot_values(panel):
    root = panel / "Result6_analysis"
    source = (root / "scripts/host_clinical_correspondence.py").read_text()
    marker = "al.to_csv(OUT/'results/clinical_gene_alignment.csv',index=False)"
    assert source.count(marker) == 1
    code = source.replace(marker, """
previous=pd.read_csv(OUT/'results/clinical_gene_alignment.csv')
pd.testing.assert_frame_equal(al,previous,check_exact=False,rtol=1e-10,atol=1e-12)
pd.DataFrame(points).to_csv(OUT/'results/clinical_gene_alignment_points.csv',index=False)
pd.DataFrame(dict(human_ensembl=cx.index,recovery_minus_acute_log_effect=recovery,n_pairs=15)).to_csv(OUT/'results/frozen_recovery_gene_vector.csv',index=False)
""")
    script = root / "scripts/export_host_plot_values.py"
    script.write_text(code)
    subprocess.run([sys.executable, "-B", str(script)], check=True)


if __name__ == "__main__":
    panel = Path(sys.argv[1])
    clinical_models(panel)
    host_plot_values(panel)
