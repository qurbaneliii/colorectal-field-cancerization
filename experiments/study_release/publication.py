"""Render versioned publication tables and figures from verified evidence."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
VERIFIED = ROOT / "results/VERIFY-PM-01"
OUT = ROOT / "manuscript/study-2026-12/evidence"
TASK_B = "task_b_field_effect"
TASK_C = "task_c_tumor_vs_adjacent"


def plot(out, others, cohort, transport, paired):
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.6), layout="constrained")
    labels = ["Healthy", "CRC-adjacent"]
    labels += ["Tumor"]
    ax[0].barh(labels[::-1], [98, 98, 50], color=["#B85B34", "#B85B34", "#216968"])
    ax[0].set(xlim=(0, 111), xlabel="Arrays", title="A   GSE44076 specimens")
    ax[0].text(3, 2, "Colonoscopy", color="white", va="center")
    ax[0].text(3, 1, "Resection", color="white", va="center")
    ax[0].text(3, 0, "Resection", color="white", va="center")
    order = [
        "frozen",
        "rank",
        "no_stress",
        "no_composition",
        "residualized",
        "stress_only",
        "composition_only",
        "metadata",
        "prevalence",
    ]
    b = cohort.query("task == @TASK_B and metric == 'roc_auc'").set_index("method").loc[order]
    y = np.arange(len(b))
    ax[1].errorbar(
        b.estimate,
        y,
        xerr=[b.estimate - b.lower, b.upper - b.estimate],
        fmt="o",
        color="#216968",
        markersize=4,
        capsize=2,
    )
    ax[1].set(
        yticks=y,
        yticklabels=[name.replace("_", " ") for name in order],
        xlim=(0.35, 1.02),
        xlabel="ROC AUC",
        title="B   Task B grouped development",
    )
    ax[1].invert_yaxis()
    ax[1].axvline(0.5, ls="--", color="#aaa")
    methods = ["fresh_frozen_L2", "archived_joint_L2", "archived_joint_ElasticNet"]
    labels = ["Frozen L2", "Joint RMA L2", "Joint RMA Elastic Net"]
    for i, metric in enumerate(["roc_auc", "specificity"]):
        frame = transport.query("metric == @metric").set_index("method").loc[methods]
        y = np.arange(len(frame)) + (i - 0.5) * 0.18
        ax[2].errorbar(
            frame.estimate,
            y,
            xerr=[frame.estimate - frame.lower, frame.upper - frame.estimate],
            fmt="o",
            markersize=4,
            capsize=3,
            color=["#216968", "#B85B34"][i],
            label=["ROC AUC", "Specificity"][i],
        )
    ax[2].set(
        yticks=range(3),
        yticklabels=labels,
        xlim=(0.38, 1.02),
        xlabel="Estimate and conditional 95% CI",
        title="C   GSE41258 transport",
    )
    ax[2].invert_yaxis()
    ax[2].legend(loc="lower right", frameon=False, fontsize=8)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"benchmark-v1.{ext}", dpi=220)
    plt.close(fig)
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.5), layout="constrained")
    p = others.loc[others.method.isin(methods)].copy()
    p["bin"] = pd.cut(p.probability, np.linspace(0, 1, 11), include_lowest=True)
    bins = (
        p.groupby(["method", "bin"], observed=True)
        .agg(
            mean_prediction=("probability", "mean"),
            observed_fraction=("observed", "mean"),
            count=("observed", "size"),
        )
        .reset_index()
    )
    bins.to_csv(out / "transport_calibration_bins.csv", index=False)
    for method, label, color in zip(methods, labels, ["#216968", "#B85B34", "#565282"]):
        d = bins.loc[bins.method.eq(method)]
        ax[0].plot(d.mean_prediction, d.observed_fraction, color=color, label=label, lw=1)
        ax[0].scatter(
            d.mean_prediction,
            d.observed_fraction,
            s=np.sqrt(d["count"]) * 7,
            color=color,
            alpha=0.75,
        )
    ax[0].plot([0, 1], [0, 1], ls="--", color="#aaa")
    ax[0].set(
        xlabel="Mean predicted score",
        ylabel="Observed fraction",
        title="A   GSE41258 score calibration",
    )
    ax[0].legend(frameon=False, fontsize=8)
    x = paired.loc[paired.metric.isin(["roc_auc", "specificity", "sensitivity", "f1_macro"])].copy()
    y = np.arange(len(x))
    ax[1].errorbar(
        x.estimate,
        y,
        xerr=[x.estimate - x.delta_lower, x.delta_upper - x.estimate],
        fmt="o",
        color="#216968",
        capsize=2,
        markersize=4,
    )
    ax[1].axvline(0, ls="--", color="#aaa")
    ax[1].set(
        xlabel="Difference and paired conditional 95% CI",
        yticks=y,
        yticklabels=x.metric.str.replace("_", " "),
        title="B   Frozen L2 minus joint RMA L2",
    )
    for ext in ("png", "pdf"):
        fig.savefig(out / f"calibration-v1.{ext}", dpi=220)
    plt.close(fig)


def main(external, out):
    out.mkdir(exist_ok=True, parents=True)
    cohort = pd.read_csv(VERIFIED / "development_intervals.csv")
    transport = pd.read_csv(VERIFIED / "transport_intervals.csv")
    others = pd.read_csv(external)
    paired = pd.read_csv(
        ROOT / "results/phase_iii/frozen_preprocessing/external_paired_intervals.csv"
    )
    differences = transport.pivot(index="metric", columns="method", values="estimate")
    paired["estimate"] = paired.metric.map(
        differences.fresh_frozen_L2 - differences.archived_joint_L2
    )
    paired.to_csv(out / "paired_preprocessing_contrasts.csv", index=False)
    dev = cohort.loc[
        cohort.metric.isin(
            [
                "roc_auc",
                "balanced_accuracy",
                "f1_macro",
                "brier_score",
                "log_loss",
                "calibration_in_large",
                "calibration_slope",
            ]
        )
    ]
    dev.to_csv(out / "development_summary.csv", index=False)
    transport.to_csv(out / "transport_summary.csv", index=False)
    plot(out, others, cohort, transport, paired)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("external", type=Path)
    p.add_argument("--output", type=Path, default=OUT)
    args = p.parse_args()
    main(args.external, args.output)
