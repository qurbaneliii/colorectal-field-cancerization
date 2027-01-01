"""Draw the three main manuscript figures from committed result tables.

They are drawn at their printed size, 19.05 cm (7.5 inches) wide, with sans-serif text of 8 to 12 points,
as PLOS ONE asks. Liberation Sans has the same metrics as Arial and is used where Arial is missing.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.modeling.small_sample import perfect_auc_interval

TABLES = ROOT / "results/tables"
PHASE_IV = ROOT / "results/phase_iv"
FIGURES = ROOT / "results/figures"
BLUE, ORANGE, INK, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e4e4e4"
STYLE = {
    "font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
    "xtick.color": MUTED, "ytick.color": INK, "axes.spines.top": False,
    "axes.spines.right": False, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "svg.hashsalt": "confounding",
}


WIDTH = 7.5
PRINT_STYLE = {**STYLE, "font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
               "font.size": 8.5, "axes.titlesize": 9, "legend.fontsize": 8.5, "xtick.labelsize": 8,
               "ytick.labelsize": 8.5, "pdf.fonttype": 42}


def save_figure(fig: plt.Figure, stem: Path) -> None:
    """Export at the drawn size, so that the font sizes hold in print."""
    fig.savefig(stem.with_suffix(".png"), dpi=300, facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white", metadata={"CreationDate": None})
    fig.savefig(stem.with_suffix(".svg"), facecolor="white", metadata={"Date": None})
    plt.close(fig)


def internal_proxies() -> None:
    proxy = pd.read_csv(TABLES / "task_b_acquisition_proxy_baselines.csv").set_index("predictor")
    demographic = pd.read_csv(TABLES / "task_b_confounding_sensitivity.csv").set_index("scenario")
    policy = pd.read_csv(TABLES / "nested_compact_panel_summary.csv")
    policy = policy[policy["task"].eq("task_b_field_effect")
                    & policy["panel_size"].eq("nested_selected_policy")].iloc[0]
    rows = [
        ("Age, sex and location only", demographic.loc["demographic_only", "f1_macro"]),
        ("Random five-gene panel, median", proxy.loc["random_5_gene_panels_median_of_200", "f1_macro"]),
        ("Random five-gene panel, 95th percentile",
         proxy.loc["random_5_gene_panels_95th_percentile_of_200", "f1_macro"]),
        ("FOS alone (stress gene)", proxy.loc["single_gene:FOS", "f1_macro"]),
        ("16 sampling-depth genes", proxy.loc["sampling_depth_genes", "f1_macro"]),
        ("VIP alone (nerve gene)", proxy.loc["single_gene:VIP", "f1_macro"]),
        ("24 handling-stress genes", proxy.loc["handling_stress_genes", "f1_macro"]),
        ("Selected panel, nested policy", policy["outer_fold_macro_f1_mean"]),
    ]
    fig, ax = plt.subplots(figsize=(WIDTH, 3.4), layout="constrained")
    for y, (_, value) in enumerate(rows):
        ax.plot([0.5, value], [y, y], color=GRID, lw=2, zorder=1)
        ax.scatter(value, y, s=42, color=BLUE, zorder=2)
        ax.text(value + 0.013, y, f"{value:.3f}", va="center", fontsize=8)
    ax.set_yticks(range(len(rows)), [label for label, _ in rows])
    ax.set_xlim(0.5, 1.07)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xlabel("Macro-F1 in GSE44076, surgical margin (98) versus colonoscopy biopsy (50)")
    ax.tick_params(length=0)
    save_figure(fig, FIGURES / "confounding_internal_proxies")


def method_contrast() -> None:
    table = pd.read_csv(PHASE_IV / "comparison_results.csv").set_index(["comparison", "signature"])
    comparisons = [
        ("crc_adjacent_vs_healthy_gse315715", "GSE315715:\nCRC 6, healthy 10", False),
        ("crc_adjacent_vs_healthy_gse20916", "GSE20916:\nCRC 16, healthy 7", False),
        ("adenoma_adjacent_vs_healthy", "GSE315715:\nadenoma 8, healthy 10", True),
        ("polyp_uninvolved_vs_healthy", "GSE76987:\npolyp 15, polyp-free 10", True),
        ("prior_crc_vs_healthy_pooled", "GSE23194 + GSE23011:\nprevious CRC 9, controls 16", True),
    ]
    signatures = [
        ("stress_genes", "Stress genes"), ("historical_five_gene", "Five-gene panel"),
        ("tier1_field", "Tier 1 signature"), ("tumor_direction", "Tumor direction"),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(WIDTH, 3.7), sharey=True, sharex=True, layout="constrained")
    for ax, (signature, title) in zip(axes, signatures, strict=True):
        ax.axvline(0.5, color=MUTED, lw=1, ls=(0, (3, 3)), zorder=0)
        for position, (comparison, _, matched) in enumerate(comparisons):
            y = len(comparisons) - 1 - position - (0.35 if matched else 0)
            row = table.loc[(comparison, signature)]
            color = BLUE if matched else ORANGE
            low, high, line = row["ci_low"], row["ci_high"], "-"
            if low == high:
                # Perfect separation: the bootstrap has no width, so draw the exact interval.
                low, high = perfect_auc_interval(int(row["n_case"]), int(row["n_control"]))
                line = (0, (2, 1.5))
            ax.plot([low, high], [y, y], color=color, lw=2, ls=line)
            ax.scatter(row["auc"], y, s=42, color=color, marker="o" if matched else "s", zorder=3)
            ax.text(row["auc"], y + 0.2, f"{row['auc']:.3f}", ha="center", fontsize=8,
                    bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.8})
        ax.set_title(title)
        ax.set_xlim(-0.05, 1.05)
        ax.set_ylim(-0.75, 4.6)
        ax.set_xticks([0, 0.5, 1.0])
        ax.tick_params(length=0)
        ax.set_xlabel("ROC-AUC")
    axes[0].set_yticks([4, 3, 1.65, 0.65, -0.35], [label for _, label, _ in comparisons])
    fig.legend(
        handles=[
            Line2D([], [], color=ORANGE, marker="s", lw=2, label="Cases surgical, controls colonoscopy"),
            Line2D([], [], color=BLUE, marker="o", lw=2, label="Same recorded method in both groups"),
        ],
        loc="outside lower center", ncol=2, frameon=False,
    )
    save_figure(fig, FIGURES / "confounding_method_contrast")


def gradient_and_position() -> None:
    shifts = pd.read_csv(PHASE_IV / "posthoc/paired_shifts.csv")
    primary = pd.read_csv(PHASE_IV / "comparison_results.csv").set_index(["comparison", "signature"])
    position = pd.read_csv(PHASE_IV / "posthoc/position_adjusted.csv")
    position = position.set_index(["comparison", "signature"])
    handling = pd.read_csv(PHASE_IV / "posthoc/handling_adjusted.csv")
    handling = handling.set_index(["comparison", "adjusted_for"])
    cohorts = [("near_vs_far_crypts", "GSE97689", BLUE, "o"), ("near_vs_far_rectum", "GSE90627", ORANGE, "s")]
    rng = np.random.default_rng(0)
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.4), width_ratios=[1, 1.1, 1.05], layout="constrained")
    for x, (name, label, color, marker) in enumerate(cohorts):
        table = shifts[shifts["comparison"].eq(name)]
        value = table["tumor_direction"]
        axes[0].scatter(x + rng.uniform(-0.16, 0.16, len(value)), value, s=20, color=color,
                        marker=marker, edgecolor="white", lw=0.6)
        axes[0].plot([x - 0.27, x + 0.27], [value.mean()] * 2, color=INK, lw=2)
        axes[0].text(x, 0.172, f"{int((value > 0).sum())} of {len(value)}\nabove 0", ha="center", fontsize=8)
        axes[1].scatter(table["position_genes"], value, s=20, color=color, marker=marker,
                        edgecolor="white", lw=0.6, label=label)
        slope, intercept = np.polyfit(table["position_genes"], value, 1)
        ends = np.array([table["position_genes"].min(), table["position_genes"].max()])
        axes[1].plot(ends, intercept + slope * ends, color=color, lw=2)
        raw = primary.loc[(name, "tumor_direction")]
        held = position.loc[(name, "tumor_direction")]
        estimates = [
            (raw["mean_difference"], raw["ci_low"], raw["ci_high"]),
            tuple(handling.loc[(name, "stress_genes")][["adjusted", "adjusted_ci_low", "adjusted_ci_high"]]),
            tuple(held[["adjusted", "adjusted_ci_low", "adjusted_ci_high"]]),
            tuple(handling.loc[(name, "stress_genes + position_genes")][
                ["adjusted", "adjusted_ci_low", "adjusted_ci_high"]]),
        ]
        for step, (middle, low, high) in enumerate(estimates):
            y = 3 - step + (0.13 if x == 0 else -0.13)
            axes[2].plot([low, high], [y, y], color=color, lw=2)
            axes[2].scatter(middle, y, s=36, color=color, marker=marker, zorder=3)
    for ax in axes[:2]:
        ax.axhline(0, color=MUTED, lw=1, ls=(0, (3, 3)), zorder=0)
        ax.set_ylim(-0.09, 0.2)
        ax.tick_params(length=0)
    axes[0].set_xticks([0, 1], [f"GSE97689\n({(shifts['comparison'] == cohorts[0][0]).sum()} patients)",
                                f"GSE90627\n({(shifts['comparison'] == cohorts[1][0]).sum()} patients)"])
    axes[0].set_xlim(-0.5, 1.5)
    axes[0].set_ylabel("Tumor-direction score, near minus far")
    axes[0].set_title("A  Shift in each patient")
    axes[1].axvline(0, color=MUTED, lw=1, ls=(0, (3, 3)), zorder=0)
    axes[1].set_xlabel("Lower-bowel genes, near minus far")
    axes[1].set_title("B  Shift against bowel position")
    axes[1].legend(frameon=False, loc="lower right", fontsize=8)
    axes[2].axvline(0, color=MUTED, lw=1, ls=(0, (3, 3)), zorder=0)
    axes[2].set_yticks([3, 2, 1, 0], ["Unadjusted", "Stress genes", "Bowel position", "Both"])
    axes[2].set_ylim(-0.5, 3.5)
    axes[2].tick_params(length=0)
    axes[2].set_xticks([-0.04, 0, 0.04])
    axes[2].set_xlabel("Expected shift (95% interval)")
    axes[2].set_title("C  After adjustment")
    save_figure(fig, FIGURES / "confounding_gradient_position")


def main() -> None:
    with plt.rc_context(PRINT_STYLE):
        internal_proxies()
        method_contrast()
        gradient_and_position()


if __name__ == "__main__":
    main()
