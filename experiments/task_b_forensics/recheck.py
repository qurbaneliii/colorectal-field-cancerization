"""Recheck archived Task B evidence with a metric implementation separate from the audits.

Reads committed artifacts only. It fits no expression model and changes no historical file.
"""

import argparse
import csv
import json
from itertools import combinations
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.special import logit
from scipy.stats import beta, rankdata, spearmanr

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.data.provenance import file_sha256  # noqa: E402

POS, NEG, TASK = "adjacent_normal", "healthy", "task_b_field_effect"
CAL = ROOT / "results/NEST-CAL-B-02"
DEV = ROOT / "results/DEV-PM-01"
META = ROOT / "data/metadata/gse44076_samples.csv"
FIGURE = ROOT / "results/figures/internal_validation_figure_data.json"
TABLES = ROOT / "results/tables"
PANEL = ["CLC", "DYNC1H1", "FOS", "VIP", "SNORA12"]
# Rows in these files carry both the generic field and the two class-specific recalls.
LABELLED = [
    "results/tables/task_b_confounding_sensitivity.csv",
    "results/metrics/nested_cv_metrics.csv",
    "results/metrics/compact_panel_fold_metrics.csv",
    "results/tables/supplementary_fold_metrics.csv",
    "results/ai_audit/task_b_development_ablations.csv",
    "results/ai_audit/current_geo_task_b_ablations.csv",
    "results/ai_audit/gse4107_transfer_metrics.csv",
    "results/GSE4107-REPLAY-02/gse4107_transfer_metrics.csv",
]


def curves(case, score):
    """Return ROC and PR vertices, one per distinct score, from high to low."""
    case, score = np.asarray(case, bool), np.asarray(score, float)
    order = np.argsort(-score, kind="stable")
    last = np.r_[np.flatnonzero(np.diff(score[order])), len(score) - 1]
    tp = np.cumsum(case[order])[last]
    fp = np.cumsum(~case[order])[last]
    return tp / case.sum(), fp / (~case).sum(), tp / (tp + fp)


def recompute(case, score, decision):
    case, score, decision = (
        np.asarray(case, bool), np.asarray(score, float), np.asarray(decision, bool)
    )
    if not (len(case) == len(score) == len(decision)) or not case.any() or case.all():
        raise ValueError("Aligned rows from both classes are required")
    if not np.isfinite(score).all() or ((score < 0) | (score > 1)).any():
        raise ValueError("Scores must be finite probabilities")
    p, n = case.sum(), (~case).sum()
    recall, _, precision = curves(case, score)
    tp, fp = int((case & decision).sum()), int((~case & decision).sum())
    fn, tn = int(p - tp), int(n - fp)
    true_class = np.clip(np.where(case, score, 1 - score), np.finfo(float).eps, 1)
    return dict(
        n=len(case), tp=tp, fp=fp, fn=fn, tn=tn,
        roc_auc=(rankdata(score)[case].sum() - p * (p + 1) / 2) / (p * n),
        average_precision=float(np.sum(np.diff(np.r_[0, recall]) * precision)),
        sensitivity=tp / p, specificity=tn / n,
        balanced_accuracy=(tp / p + tn / n) / 2,
        macro_f1=tp / (2 * tp + fp + fn) + tn / (2 * tn + fp + fn),
        brier=float(np.mean((case - score) ** 2)),
        log_loss=float(-np.log(true_class).mean()),
    )


def reconcile(source, computed, stored, names):
    """Compare recomputed values with stored columns and return one row per metric."""
    rows = []
    for mine, theirs in names.items():
        gap = abs(computed[mine] - float(stored[theirs]))
        rows.append(dict(source=source, metric=mine, difference=gap, passed=bool(gap <= 1e-9)))
    return rows


def stability(selected, universe):
    """Nogueira, Sechidis and Brown (2018) index plus mean pairwise Jaccard similarity."""
    genes = sorted(set().union(*selected))
    z = np.array([[g in s for g in genes] for s in selected], float)
    m, k = len(z), z.sum(axis=1).mean()
    variance = (m / (m - 1) * z.mean(0) * (1 - z.mean(0))).sum() / universe
    index = 1 - variance / (k / universe * (1 - k / universe))
    jaccard = np.mean([len(a & b) / len(a | b) for a, b in combinations(selected, 2)])
    return dict(fits=m, mean_panel_size=k, distinct_genes=len(genes),
                genes_in_all_fits=int((z.mean(0) == 1).sum()),
                nogueira=float(index), mean_jaccard=float(jaccard))


def convention(row):
    """Name the class whose recall is stored as `sensitivity`."""
    s, h, a = (float(row[k]) for k in ("sensitivity", f"recall_{NEG}", f"recall_{POS}"))
    if abs(h - a) < 1e-12:
        return "uninformative"
    return NEG if abs(s - h) < 1e-12 else POS if abs(s - a) < 1e-12 else "neither"


def corrected(row):
    """Restate threshold metrics for the declared positive class.

    With q = 1 - p, logit(q) = -logit(p): the calibration slope is unchanged and the intercept
    changes sign. Average precision has no such identity and needs the prediction rows.
    """
    ap = float(row["pr_auc"])
    return dict(
        scenario=row["scenario"], positive_class=POS,
        sensitivity=float(row[f"recall_{POS}"]), specificity=float(row[f"recall_{NEG}"]),
        positive_predictive_value=float(row[f"precision_{POS}"]),
        negative_predictive_value=float(row[f"precision_{NEG}"]),
        calibration_intercept=-float(row["calibration_intercept"]),
        calibration_slope=float(row["calibration_slope"]),
        roc_auc=float(row["roc_auc"]), brier_score=float(row["brier_score"]),
        average_precision=ap if abs(ap - 1) < 1e-9 else None,
        average_precision_healthy_as_positive=ap,
    )


def limits(successes, n):
    low = 0.0 if successes == 0 else beta.ppf(0.025, successes, n - successes + 1)
    high = 1.0 if successes == n else beta.ppf(0.975, successes + 1, n - successes)
    return float(low), float(high)


def holm(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    steps = np.maximum.accumulate(p[order] * (len(p) - np.arange(len(p))))
    out = np.empty(len(p))
    out[order] = np.minimum(steps, 1)
    return out


def read_rows(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def run(out):
    used = [CAL / f for f in ("predictions.csv", "donor_means.csv", "summary.csv",
                              "fold_metrics.csv", "models.csv")]
    used += [DEV / f for f in ("predictions.csv", "fold_metrics.csv", "policies.csv")]
    checks, levels, result = [], [], {}

    # R1 and R2: calibrated-pipeline evidence at fold, repeat and donor level.
    names = {k: k for k in ("tp", "fp", "fn", "tn", "roc_auc", "average_precision", "sensitivity",
                            "specificity", "balanced_accuracy", "macro_f1", "brier", "log_loss")}
    pred = pd.read_csv(CAL / "predictions.csv")
    if pred.duplicated(["method", "repeat", "sample_id"]).any():
        raise ValueError("A donor has two predictions in one repeat")
    fold_ref = pd.read_csv(CAL / "fold_metrics.csv").set_index(["method", "repeat", "fold"])
    for key, part in pred.groupby(["method", "repeat", "fold"]):
        value = recompute(part.observed, part.score, part.decision)
        checks += reconcile("NEST-CAL-B-02 fold", value, fold_ref.loc[key], names)
        levels.append(dict(level="fold", method=key[0], repeat=key[1], fold=key[2], **value))
    for key, part in pred.groupby(["method", "repeat"]):
        levels.append(dict(level="repeat", method=key[0], repeat=key[1],
                           **recompute(part.observed, part.score, part.decision)))
    means = pred.groupby(["method", "sample_id"], as_index=False).agg(
        observed=("observed", "first"), score=("score", "mean"), cutoff=("cutoff", "mean"),
        lowest=("score", "min"), highest=("score", "max"), rows=("repeat", "size"),
        wrong=("decision", lambda d: int((d != pred.loc[d.index, "observed"]).sum())))
    stored = pd.read_csv(CAL / "donor_means.csv").set_index(["method", "sample_id"])
    gap = (means.set_index(["method", "sample_id"]).score - stored.score).abs().max()
    checks.append(dict(source="NEST-CAL-B-02 donor means", metric="score", difference=float(gap),
                       passed=bool(gap <= 1e-9)))
    summary = pd.read_csv(CAL / "summary.csv").set_index("method")
    influence = []
    for method, part in means.groupby("method"):
        decision = part.score >= part.cutoff
        value = recompute(part.observed, part.score, decision)
        checks += reconcile("NEST-CAL-B-02 donor", value, summary.loc[method], names)
        levels.append(dict(level="donor_mean", method=method, **value))
        margin = np.where(part.observed, part.score, 1 - part.score)
        kept = part.iloc[np.argsort(margin)[10:]]
        influence.append(dict(
            method=method, donors=len(part), rows_per_donor=int(part.rows.iloc[0]),
            donors_wrong_in_any_repeat=int((part.wrong > 0).sum()),
            donors_wrong_in_every_repeat=int((part.wrong == part.rows).sum()),
            smallest_case_score=float(part.score[part.observed].min()),
            largest_control_score=float(part.score[~part.observed].max()),
            auc_all=value["roc_auc"],
            auc_without_ten_smallest_margins=recompute(
                kept.observed, kept.score, kept.score >= kept.cutoff)["roc_auc"]))

    # R1 for the earlier donor-nested development run.
    names = {"tp": "tp", "fp": "fp", "fn": "fn", "tn": "tn", "roc_auc": "roc_auc",
             "average_precision": "pr_auc", "sensitivity": "sensitivity",
             "specificity": "specificity", "brier": "brier_score", "log_loss": "log_loss"}
    dev = pd.read_csv(DEV / "predictions.csv").query("task == @TASK")
    ref = pd.read_csv(DEV / "fold_metrics.csv").query("task == @TASK").set_index(
        ["method", "repeat", "fold"])
    outer = {}
    for key, part in dev.groupby(["method", "repeat", "fold"]):
        value = recompute(part.observed, part.probability, part.decision)
        checks += reconcile("DEV-PM-01 fold", value, ref.loc[key], names)
        outer[key] = value

    # R3: the inner estimate belongs to the policy chosen to minimise it, so some optimism is
    # expected even without overfitting.
    policies = pd.read_csv(DEV / "policies.csv").query("task == @TASK")
    policies = policies.assign(
        outer_loss=[outer[r.method, r.repeat, r.fold]["log_loss"] for r in policies.itertuples()],
        outer_auc=[outer[r.method, r.repeat, r.fold]["roc_auc"] for r in policies.itertuples()])
    policies["gap"] = policies.outer_loss - policies.inner_loss
    optimism = policies.groupby("method").agg(
        fits=("gap", "size"), inner_log_loss=("inner_loss", "mean"),
        outer_log_loss=("outer_loss", "mean"), mean_gap=("gap", "mean"),
        folds_worse_outside=("gap", lambda g: int((g > 0).sum())),
        mean_outer_auc=("outer_auc", "mean"), min_outer_auc=("outer_auc", "min")).reset_index()

    # R4
    mapping = ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv"
    universe = pd.read_csv(mapping, keep_default_na=False).query(
        "mapping_status == 'mapped_unique'").gene_symbol.nunique()
    models = pd.read_csv(CAL / "models.csv")
    panels = {"NEST-CAL-B-02 native": [set(g.split("|")) for g in models.genes]}
    for method, part in policies.groupby("method"):
        panels[f"DEV-PM-01 {method}"] = [set(g.split("|")) for g in part.panel]
    stable = [dict(procedure=k, universe=universe, **stability(v, universe))
              for k, v in panels.items()]

    # R5
    result["exact_limits_if_error_free"] = {
        "sensitivity_98_of_98": limits(98, 98), "specificity_50_of_50": limits(50, 50)}

    # R6
    audit = []
    for name in LABELLED:
        for i, row in enumerate(read_rows(ROOT / name)):
            if row.get("task", TASK) == TASK and row.get(f"recall_{POS}"):
                audit.append(dict(file=name, row=i, sensitivity_describes=convention(row)))
        used.append(ROOT / name)
    audit = pd.DataFrame(audit).groupby(["file", "sensitivity_describes"]).size().rename("rows")
    restated = [corrected(r) for r in read_rows(TABLES / "task_b_confounding_sensitivity.csv")]
    signature = pd.read_csv(TABLES / "task_b_final_signature.csv").set_index("gene_symbol")
    effects_file = TABLES / "supplementary_full_raw_cel_de_results.csv"
    effects = pd.read_csv(effects_file).query(
        "model == 'U1_age_sex_adjusted' and comparison == 'adjacent_vs_healthy'"
    ).set_index("gene_symbol")
    if effects.index.has_duplicates or not set(PANEL) <= set(effects.index):
        raise ValueError("Ambiguous or missing limma panel effects")
    signs = pd.DataFrame(dict(
        adjacent_minus_healthy_log2fc=effects.loc[PANEL, "log2_fold_change"],
        stored_coefficient_toward_healthy=signature.loc[PANEL, "median_coefficient"],
        coefficient_toward_adjacent_normal=-signature.loc[PANEL, "median_coefficient"],
    )).rename_axis("gene_symbol").reset_index()
    signs["direction_agrees"] = np.sign(signs.adjacent_minus_healthy_log2fc) == np.sign(
        signs.coefficient_toward_adjacent_normal)
    used += [TABLES / "task_b_final_signature.csv", effects_file, mapping, META, FIGURE]

    # R7
    meta = pd.read_csv(META).query("tissue_class in [@POS, @NEG]").set_index("geo_accession")
    code = meta.donor_or_patient_group.str.extract(r"^[A-Z](\d+)$")[0].astype(int)
    case = meta.tissue_class.eq(POS).to_numpy()
    block = code.to_numpy() <= code[case].max()
    x = np.column_stack([np.ones(len(case)), case, block])
    result["registration_order"] = dict(
        donors=len(code), unique_codes=int(code.nunique()),
        case_range=[int(code[case].min()), int(code[case].max())],
        control_range=[int(code[~case].min()), int(code[~case].max())],
        auc_of_code_alone=float(1 - recompute(case, rankdata(code) / len(code),
                                              block)["roc_auc"]),
        design_columns=["intercept", "crc_status", "registration_block"],
        design_rank=int(np.linalg.matrix_rank(x)),
        mod_23_check_letter=bool(all(
            "TRWAGMYFPDXBNJZSQVHLCKE"[n % 23] == d[0]
            for n, d in zip(code, meta.donor_or_patient_group))),
        status="administrative identifier; not an observed batch or date")

    # R8
    native = means.query("method == 'native_0.5'").set_index("sample_id").score
    handling_file = ROOT / "results/HANDLE-B-02/handling_scores.csv"
    qc_file = TABLES / "GSE44076_raw_cel_qc_diagnostics.csv"
    pca_file = TABLES / "GSE44076_raw_cel_pca_scores.csv"
    qc = pd.read_csv(qc_file).set_index("geo_accession")
    pca = pd.read_csv(pca_file).set_index("geo_accession")
    used += [handling_file, qc_file, pca_file]
    outcomes = dict(
        native_oof_log_odds=pd.Series(logit(native), index=native.index),
        handling_score=pd.read_csv(handling_file).set_index("sample_id").handling_score,
        array_median=qc.sample_median, array_iqr=qc.sample_iqr, PC1=pca.PC1, PC2=pca.PC2)
    drift = []
    for label in (NEG, POS):
        ids = meta.index[meta.tissue_class.eq(label)]
        for name, values in outcomes.items():
            test = spearmanr(code[ids], values.loc[ids])
            drift.append(dict(tissue_class=label, outcome=name, donors=len(ids),
                              spearman=float(test.statistic), p=float(test.pvalue)))
    drift = pd.DataFrame(drift)
    drift["p_holm"] = holm(drift.p)

    # R9
    figure = json.loads(FIGURE.read_text())["task_b_roc_pr_calibration"]
    fake = np.r_[np.linspace(0.6, 0.9, 98), np.linspace(0.1, 0.4, 50)]
    recall, _, precision = curves(np.arange(148) < 98, fake)
    result["figure_curve_information"] = dict(
        arbitrary_separated_scores_reproduce_pr_curve=bool(
            np.allclose(np.r_[precision[::-1], 1], figure["pr"]["precision"], atol=1e-12)
            and np.allclose(np.r_[recall[::-1], 0], figure["pr"]["recall"], atol=1e-12)),
        source_identifying_panel="calibration")

    checks = pd.DataFrame(checks)
    result["reconciliation"] = dict(comparisons=len(checks), failures=int((~checks.passed).sum()),
                                    largest_difference=float(checks.difference.max()))
    out.mkdir(parents=True, exist_ok=False)
    tables = dict(
        metric_reconciliation=checks.groupby(["source", "metric"]).agg(
            comparisons=("passed", "size"), failures=("passed", lambda v: int((~v).sum())),
            largest_difference=("difference", "max")).reset_index(),
        metrics_by_level=levels, donor_influence=influence, inner_outer_gap=optimism,
        feature_stability=stable, positive_class_audit=audit.reset_index(),
        confounding_metrics_restated=restated, panel_direction=signs, registration_drift=drift)
    for name, table in tables.items():
        pd.DataFrame(table).to_csv(out / f"{name}.csv", index=False)
    manifest = dict(
        experiment="TASK-B-RECHECK-03",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
        script_sha256=file_sha256(Path(__file__)),
        plan_sha256=file_sha256(ROOT / "reports/task_b_forensics/RECHECK_PLAN.md"),
        findings=result,
        input_sha256={str(p.relative_to(ROOT)): file_sha256(p) for p in sorted(set(used))},
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))})
    (out / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out)
