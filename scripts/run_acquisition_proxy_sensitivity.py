"""Post hoc audit sensitivity: how much signal do acquisition proxies and single genes carry?

Nothing here selects, tunes or replaces a locked model. Marker sets were chosen after the
primary results were known. GSE41258 labels are used only to score genes ranked on GSE44076.
"""
from __future__ import annotations

import os
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from joblib import Parallel, delayed
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score, f1_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.data.cross_platform import within_sample_percentile_rank
from src.modeling.evaluation import class_probability
from src.modeling.splitters import stratified_group_splits

TABLES = ROOT / "results/tables"
FIELD = ["healthy", "adjacent_normal"]
PROVENANCE = "raw_cel_rma"


def marker_score(expression: pd.DataFrame, genes: list[str]) -> pd.Series:
    """Mean gene-wise z-score per sample; genes in rows, samples in columns."""
    present = expression.loc[expression.index.intersection(genes)]
    if present.empty:
        raise ValueError("No marker gene is measured")
    return present.sub(present.mean(axis=1), axis=0).div(present.std(axis=1), axis=0).mean(axis=0)


def grouped_oof(
    x: np.ndarray, positive: np.ndarray, groups: np.ndarray, seeds: list[int], splits: int
) -> np.ndarray:
    """Repeat-averaged grouped out-of-fold probability of a fixed-feature logistic model."""
    scores = np.zeros((len(seeds), len(positive)))
    for repeat, seed in enumerate(seeds):
        for train, test in stratified_group_splits(positive, groups, splits, seed):
            model = make_pipeline(
                StandardScaler(),
                LogisticRegression(C=0.2, class_weight="balanced", max_iter=5000),
            ).fit(x[train], positive[train])
            scores[repeat, test] = class_probability(
                model.predict_proba(x[test]), model.classes_, True
            )
    return scores.mean(axis=0)


def summarize(positive: np.ndarray, score: np.ndarray) -> dict[str, float]:
    called = score >= 0.5
    return {
        "roc_auc": roc_auc_score(positive, score),
        "f1_macro": f1_score(positive, called, average="macro"),
        "balanced_accuracy": balanced_accuracy_score(positive, called),
        "sensitivity": float(called[positive].mean()),
        "specificity": float((~called[~positive]).mean()),
    }


def adjusted_effects(expression: pd.DataFrame, tissue: np.ndarray, covariates: np.ndarray) -> pd.DataFrame:
    """Ordinary least-squares tissue effect per gene with BH adjustment (no moderation)."""
    design = np.column_stack([np.ones(len(tissue)), tissue, covariates]).astype(float)
    if np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError("Acquisition sensitivity design is rank deficient")
    outcome = expression.T.to_numpy(dtype=float)
    inverse = np.linalg.inv(design.T @ design)
    coefficients = inverse @ design.T @ outcome
    residual_df = len(tissue) - design.shape[1]
    variance = ((outcome - design @ coefficients) ** 2).sum(axis=0) / residual_df
    statistic = coefficients[1] / np.sqrt(variance * inverse[1, 1])
    p_value = 2 * stats.t.sf(np.abs(statistic), residual_df)
    return pd.DataFrame(
        {"effect": coefficients[1], "fdr": stats.false_discovery_control(p_value)},
        index=expression.index,
    )


def rank_single_genes(ranks: np.ndarray, positive: np.ndarray) -> np.ndarray:
    """Development ROC AUC of every gene (columns), tumor as positive."""
    order = np.apply_along_axis(stats.rankdata, 0, ranks)
    cases, controls = positive.sum(), (~positive).sum()
    return (order[positive].sum(axis=0) - cases * (cases + 1) / 2) / (cases * controls)


def main() -> None:
    os.chdir(ROOT)
    warnings.simplefilter("ignore", FutureWarning)
    config = yaml.safe_load((ROOT / "config/analysis.yaml").read_text(encoding="utf-8"))
    modeling, biology = config["modeling"], config["biology"]
    expression, external_expression = (
        pd.read_parquet(
            ROOT / f"data/processed/{accession}_gene_expression_{PROVENANCE}.parquet"
        ).set_index("gene_symbol")
        for accession in ("GSE44076", "GSE41258")
    )
    metadata = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv").set_index("geo_accession")
    metadata = metadata.loc[expression.columns]
    stress = pd.read_csv(ROOT / biology["stress_gene_set"], sep="\t")["gene_symbol"].tolist()
    depth = pd.read_csv(ROOT / "config/sampling_depth_genes.tsv", sep="\t")
    depth_sets = {name: rows["gene_symbol"].tolist() for name, rows in depth.groupby("category")}
    panel = pd.read_csv(TABLES / "task_b_final_signature.csv")["gene_symbol"].tolist()

    # 1. Marker scores in all three tissues. Tumor is also a surgical specimen.
    rows = []
    for name, genes in {"handling_stress": stress, **depth_sets}.items():
        score = marker_score(expression, genes)
        tissue = metadata["tissue_class"]
        row = {"marker_set": name, "measured_genes": len(expression.index.intersection(genes))}
        row |= {f"mean_z_{label}": score[tissue.eq(label)].mean() for label in [*FIELD, "tumor"]}
        for case, control in (("adjacent_normal", "healthy"), ("tumor", "healthy"), ("adjacent_normal", "tumor")):
            use = tissue.isin([case, control])
            row[f"auc_{case}_vs_{control}"] = roc_auc_score(tissue[use].eq(case), score[use])
        rows.append(row)
    scores_by_tissue = pd.DataFrame(rows)
    scores_by_tissue.to_csv(TABLES / "acquisition_proxy_scores_by_tissue.csv", index=False)

    # 2. Task B baselines on the same grouped splits as the primary analysis.
    field = metadata[metadata["tissue_class"].isin(FIELD)]
    field_expression = expression[field.index]
    adjacent = field["tissue_class"].eq("adjacent_normal").to_numpy()
    groups = field["donor_or_patient_group"].astype(str).to_numpy()

    def evaluate(genes: list[str]) -> dict[str, float]:
        x = field_expression.loc[genes].T.to_numpy()
        return summarize(
            adjacent, grouped_oof(x, adjacent, groups, modeling["seeds"], modeling["outer_splits"])
        )

    measured = field_expression.index
    sets = {f"single_gene:{gene}": [gene] for gene in panel}
    sets["handling_stress_genes"] = [gene for gene in stress if gene in measured]
    sets["sampling_depth_genes"] = [gene for gene in depth["gene_symbol"] if gene in measured]
    baselines = [{"predictor": name, "genes": len(genes), **evaluate(genes)} for name, genes in sets.items()]
    rng = np.random.default_rng(config["project"]["random_seed"])
    random_panels = [rng.choice(measured, len(panel), replace=False).tolist() for _ in range(200)]
    random_metrics = pd.DataFrame(Parallel(n_jobs=-1)(delayed(evaluate)(p) for p in random_panels))
    for label, quantile in (("median", 0.5), ("95th_percentile", 0.95)):
        baselines.append({
            "predictor": f"random_{len(panel)}_gene_panels_{label}_of_{len(random_panels)}",
            "genes": len(panel), **random_metrics.quantile(quantile).to_dict(),
        })
    baseline_table = pd.DataFrame(baselines).assign(
        positive_class="adjacent_normal", role="post_hoc_audit_sensitivity",
        analysis_provenance=PROVENANCE,
    )
    baseline_table.to_csv(TABLES / "task_b_acquisition_proxy_baselines.csv", index=False)

    # 3. High-confidence signature after adding depth and handling scores to U1/U3.
    signature = pd.read_csv(TABLES / "final_high_confidence_field_signature.csv").set_index("gene_symbol")
    composition = pd.read_csv(TABLES / "tissue_composition_scores.csv").set_index("geo_accession")
    populations = pd.read_csv(TABLES / "tissue_composition_group_comparison.csv")["population"]
    mcp = composition.loc[field.index, populations].to_numpy(dtype=float)
    scaled = (mcp - mcp.mean(axis=0)) / mcp.std(axis=0, ddof=1)
    left, singular, _ = np.linalg.svd(scaled, full_matrices=False)
    count = int(biology["composition_principal_components"])
    demographics = np.column_stack([field["age"].astype(float), field["sex"].eq("Male")])
    components = left[:, :count] * singular[:count]
    depth_scores = np.column_stack([marker_score(field_expression, genes) for genes in depth_sets.values()])
    stress_score = marker_score(field_expression, stress).to_numpy()[:, None]
    plates = pd.read_csv(ROOT / "data/metadata/gse44076_array_plates.csv", dtype=str)
    plate = pd.get_dummies(
        plates.set_index("geo_accession").loc[field.index, "plate_barcode"], drop_first=True
    ).to_numpy(dtype=float)
    models = {
        "age_sex": [demographics],
        "age_sex_plate": [demographics, plate],
        "age_sex_composition": [demographics, components],
        "age_sex_composition_depth": [demographics, components, depth_scores],
        "age_sex_composition_depth_stress": [demographics, components, depth_scores, stress_score],
    }
    rows = []
    for name, covariates in models.items():
        effects = adjusted_effects(field_expression, adjacent, np.column_stack(covariates))
        significant = effects["fdr"].lt(biology["fdr_threshold"]) & effects["effect"].abs().ge(biology["log2fc_threshold"])
        chosen = effects.loc[signature.index]
        same_sign = np.sign(chosen["effect"]).eq(np.sign(signature["u1_log2fc"]))
        rows.append({
            "model": name, "tested_genes": len(effects), "significant_genes": int(significant.sum()),
            "high_confidence_genes": len(signature),
            "high_confidence_retained": int((significant.loc[signature.index] & same_sign).sum()),
            "median_absolute_effect": float(chosen["effect"].abs().median()),
            "method": "ordinary least squares; BH; not limma-moderated",
            "analysis_provenance": PROVENANCE,
        })
    signature_table = pd.DataFrame(rows)
    signature_table.to_csv(TABLES / "field_signature_acquisition_sensitivity.csv", index=False)

    # 4. Task C single genes: ranked on GSE44076 only, then scored once on GSE41258.
    common = expression.index.intersection(external_expression.index)
    cancer = metadata[metadata["tissue_class"].isin(["adjacent_normal", "tumor"])]
    tumor = cancer["tissue_class"].eq("tumor").to_numpy()
    development = within_sample_percentile_rank(expression.loc[common, cancer.index].T.to_numpy())
    auc = rank_single_genes(development, tumor)
    top = np.argsort(-np.abs(auc - 0.5), kind="stable")[:10]
    external_metadata = pd.read_csv(ROOT / "data/metadata/gse41258_samples.csv")
    external_metadata = external_metadata[external_metadata["inclusion_status"].eq("included")]
    external_tumor = external_metadata["tissue_class"].eq("primary_tumor").to_numpy()
    external = within_sample_percentile_rank(
        external_expression.loc[common, external_metadata["geo_accession"]].T.to_numpy()
    )
    single = pd.DataFrame([
        {
            "development_rank": position + 1, "gene_symbol": common[index],
            "direction": "up_in_tumor" if auc[index] >= 0.5 else "down_in_tumor",
            "development_roc_auc": max(auc[index], 1 - auc[index]),
            "external_roc_auc": roc_auc_score(
                external_tumor, external[:, index] * (1 if auc[index] >= 0.5 else -1)
            ),
            "selection_data": "GSE44076 only", "analysis_provenance": PROVENANCE,
        }
        for position, index in enumerate(top)
    ])
    single.to_csv(TABLES / "task_c_single_gene_baselines.csv", index=False)

    overlap = [gene for gene in panel if gene in stress]
    report = f"""# Acquisition proxy sensitivity

Post hoc analysis added by the independent audit. It informs interpretation only.
No panel, hyperparameter, endpoint or threshold depends on it.

Healthy samples are colonoscopy biopsies. Adjacent-normal samples are surgical
margins. The tests below ask whether genes that respond to handling, or that mark
deeper layers of the bowel wall, carry the same signal as the Task B panel.
Task B panel genes on the handling-stress list: {', '.join(overlap) or 'none'}.

## Marker scores by tissue

{scores_by_tissue.round(3).to_markdown(index=False)}

Tumors are surgical specimens too. A handling score raised in both surgical
tissues follows collection rather than adjacent mucosa alone. Tumor biology can
also raise these genes, so this is supporting evidence and not proof.

## Task B baselines

{baseline_table[['predictor', 'genes', 'roc_auc', 'f1_macro', 'sensitivity', 'specificity']].round(3).to_markdown(index=False)}

## High-confidence signature

{signature_table[['model', 'significant_genes', 'high_confidence_retained', 'median_absolute_effect']].round(3).to_markdown(index=False)}

## Task C single genes

{single[['development_rank', 'gene_symbol', 'direction', 'development_roc_auc', 'external_roc_auc']].round(3).to_markdown(index=False)}

The plate model uses the array-plate barcode stored in the CEL headers. Plates
are balanced across tissue classes, so array batch does not explain the contrast.
It says nothing about collection method, which has no overlap between classes.

Muscle and nerve markers were chosen by the auditor after the panel was known.
Adjusting for them can also remove real biology.
"""
    (ROOT / "reports/acquisition_proxy_sensitivity.md").write_text(report, encoding="utf-8")
    print(baseline_table.round(3).to_string(), signature_table.round(3).to_string(), single.round(3).to_string(), sep="\n")


if __name__ == "__main__":
    main()
