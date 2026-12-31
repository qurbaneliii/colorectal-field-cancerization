"""Draw the evaluation figures from metrics_latest.csv and the saved predictions.

Every figure is drawn at its printed width of 180 mm with text of at least 7 points. The plotted
numbers are written to results/figure_data/, one file per figure.
"""
from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory
from sklearn.metrics import precision_recall_curve, roc_curve

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.build_confounding_figures import GRID, INK, MUTED, STYLE
from scripts.build_evaluation_metrics import (
    CLASSES, EXTERNAL, GSE4107, GSE161023, MODELS, NESTED, OUTPUT, PANEL, PERMUTATION, PRIMARY_EXTERNAL,
    RANK_OOF, SCENARIOS, A, B, C, average_repeats, exact, fold_scores,
)

FIGURES = ROOT / "results/figures"
DATA = ROOT / "results/figure_data"
WIDTH = 180 / 25.4
# One color per tissue class in every evaluation figure. The set passes the color-blind check for all pairs.
TISSUE = {"healthy": "#257de0", "adjacent_normal": "#00b894", "normal_colon": "#00b894",
          "tumor": "#f47230", "primary_tumor": "#f47230"}
BAND = "#f3f3f3"
SMALL = 7
EVALUATION_STYLE = {
    **STYLE, "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": SMALL,
    "ytick.labelsize": SMALL, "legend.fontsize": SMALL, "pdf.fonttype": 42, "svg.hashsalt": "evaluation",
    "axes.linewidth": 0.7, "xtick.major.width": 0.7, "ytick.major.width": 0.7,
}
DASHED = (0, (3, 3))


def save(fig: plt.Figure, stem: str, data: pd.DataFrame) -> None:
    """Export at the drawn size, so that the font sizes hold in print."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    DATA.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{stem}.png", dpi=300, facecolor="white")
    fig.savefig(FIGURES / f"{stem}.pdf", facecolor="white", metadata={"CreationDate": None})
    fig.savefig(FIGURES / f"{stem}.svg", facecolor="white", metadata={"Date": None})
    plt.close(fig)
    data.to_csv(DATA / f"{stem}.csv", index=False, float_format="%.12g", lineterminator="\n")


def load_metrics(root: Path) -> pd.DataFrame:
    return pd.read_csv(root / OUTPUT)


def pick(metrics: pd.DataFrame, task: str, model: str, cohort: str, metric: str) -> pd.Series | None:
    rows = metrics[metrics["task"].eq(task) & metrics["model"].eq(model)
                   & metrics["cohort"].eq(cohort) & metrics["metric"].eq(metric)]
    return None if rows.empty else rows.iloc[0]


def span(row: pd.Series) -> str:
    return f"{row['value']:.3f} ({row['ci_low']:.3f}\N{EN DASH}{row['ci_high']:.3f})"


OVERVIEW = [
    ("Task A: healthy, adjacent or tumor (supporting)", None),
    ("GSE44076, Elastic Net\n148 donors", (A, "Elastic Net", "GSE44076", "roc_auc_ovr_macro")),
    ("Task B: adjacent or healthy mucosa (retired predictor)", None),
    ("GSE44076, nested five-gene panel\n98 adjacent, 50 healthy; cutoff 0.50",
     (B, "Nested compact panel", "GSE44076", "roc_auc")),
    ("GSE4107, four-gene refit\n12 adjacent, 10 healthy; cutoff 0.50", (B, "Four-gene refit", "GSE4107", "roc_auc")),
    ("GSE161023, five-gene rank score\n106 cancer, 7 cancer-free; no cutoff",
     (B, "Five-gene rank score", "GSE161023", "roc_auc")),
    ("Task C: tumor or normal mucosa", None),
    ("GSE44076, nested three-gene panel\n98 tumor, 98 adjacent; cutoff 0.50",
     (C, "Nested compact panel", "GSE44076", "roc_auc")),
    ("GSE41258, two-gene rank model\n181 tumor, 52 normal; locked cutoff 0.41",
     (C, "CEMIP and ETV4 rank model", "GSE41258", "roc_auc")),
    ("GSE106582, tumor-direction score\n77 tumor, 117 normal; locked cutoff 0.51",
     (C, "Tumor-direction rank score", "GSE106582", "roc_auc")),
]


def overview(metrics: pd.DataFrame) -> None:
    """E1. ROC-AUC of every task with sensitivity and specificity beside it."""
    fig = plt.figure(figsize=(WIDTH, 4.3))
    grid = fig.add_gridspec(1, 3, left=0.335, right=0.985, top=0.93, bottom=0.145, wspace=0.09,
                            width_ratios=[1.12, 1, 1])
    axes = [fig.add_subplot(grid[0])]
    axes += [fig.add_subplot(grid[i], sharey=axes[0]) for i in (1, 2)]
    names = {"roc_auc": "ROC-AUC", "sensitivity": "Sensitivity", "specificity": "Specificity"}
    rows = blended_transform_factory(fig.transFigure, axes[0].transData)
    # Headings run across all three panels, so the first panel is drawn last.
    axes[0].set_zorder(3)
    axes[0].patch.set_visible(False)
    y, data, positions = 0.0, [], {}
    for label, key in OVERVIEW:
        if key is None:
            y += 0.3 if y == 0 else -0.02
            heading = {"transform": rows, "va": "center", "fontsize": 7.5, "zorder": 5,
                       "bbox": {"facecolor": "white", "edgecolor": "none", "pad": 1}}
            axes[0].text(0.012, y, label, fontweight="bold", **heading)
            if label.startswith("Task B"):
                axes[0].text(0.425, y, "Shaded: the class is also the collection method, so the result "
                             "is confounded", **heading)
            y += 0.75
            continue
        positions[key] = y
        axes[0].text(0.012, y, label, transform=rows, va="center", fontsize=SMALL, linespacing=1.25)
        y += 1
    bottom = y - 0.35

    confounded = [positions[key] for _, key in OVERVIEW if key and key[0] == B and key[2] != "GSE161023"]
    for ax in axes:
        ax.axhspan(min(confounded) - 0.47, max(confounded) + 0.47, color=BAND, zorder=0, lw=0)

    for (task, model, cohort, auc_metric), position in positions.items():
        for ax, metric in zip(axes, (auc_metric, "sensitivity", "specificity"), strict=True):
            row = pick(metrics, task, model, cohort, metric)
            if row is None:
                reason = "Three classes" if task == A else "No cutoff was set"
                ax.text(0.5, position, reason, ha="center", va="center", color=MUTED, fontsize=SMALL,
                        transform=ax.get_yaxis_transform())
                continue
            ax.plot([row["ci_low"], row["ci_high"]], [position] * 2, color=INK, lw=1.4, zorder=2,
                    solid_capstyle="butt")
            internal = row["role"] == "internal"
            ax.scatter(row["value"], position, s=26, zorder=3, clip_on=False, marker="o" if internal else "D",
                       color=INK if internal else "white", edgecolor=INK, lw=1.1)
            middle = min(max((row["ci_low"] + row["ci_high"]) / 2, 0.35), 0.65)
            ax.text(middle, position - 0.27, span(row), ha="center", va="center", fontsize=SMALL,
                    bbox={"facecolor": BAND if position in confounded else "white", "edgecolor": "none", "pad": 0.4})
            data.append(row)
    for ax, metric in zip(axes, names, strict=True):
        ax.set_title(names[metric], fontsize=8)
        ax.set_xlim(-0.03, 1.03)
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.50", "0.75", "1"])
        ax.set_ylim(bottom, -0.05)
        ax.set_yticks([])
        ax.spines["left"].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(length=2)
    axes[0].axvline(0.5, color=MUTED, lw=0.9, ls=DASHED, zorder=1)
    fig.legend(
        handles=[
            Line2D([], [], color=INK, marker="o", ms=5, lw=1.4, label="Internal, held-out folds"),
            Line2D([], [], color=INK, marker="D", ms=5, lw=1.4, mfc="white", label="External cohort"),
            Line2D([], [], color=MUTED, lw=0.9, ls=DASHED, label="No discrimination"),
        ],
        loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.64, 0),
    )
    save(fig, "evaluation_overview", pd.DataFrame(data))


def external_primary(root: Path) -> pd.DataFrame:
    frame = pd.read_csv(root / EXTERNAL)
    return frame[np.logical_and.reduce([frame[key].eq(value) for key, value in PRIMARY_EXTERNAL.items()])]


def calibration_bins(score: np.ndarray, observed: np.ndarray, bins: int = 10) -> pd.DataFrame:
    """Observed fraction in equal-width bins with exact intervals."""
    which = np.minimum((score * bins).astype(int), bins - 1)
    rows = []
    for index in np.unique(which):
        inside = which == index
        low, high = exact(int(observed[inside].sum()), int(inside.sum()))
        rows.append({"bin": index, "mean_score": score[inside].mean(), "observed": observed[inside].mean(),
                     "low": low, "high": high, "n": int(inside.sum())})
    return pd.DataFrame(rows)


def square(ax: plt.Axes, xlabel: str, ylabel: str, title: str) -> None:
    ax.set(xlabel=xlabel, ylabel=ylabel, xlim=(-0.03, 1.03), ylim=(-0.03, 1.03))
    ax.set_title(title, fontsize=8)
    ax.set_xticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
    ax.tick_params(length=2)
    ax.set_box_aspect(1)


def task_c_external(metrics: pd.DataFrame) -> None:
    """E5. The locked Task C model in GSE41258."""
    frame = external_primary(ROOT)
    value = {name: pick(metrics, C, "CEMIP and ETV4 rank model", "GSE41258", name) for name in (
        "roc_auc", "pr_auc", "sensitivity", "specificity", "calibration_slope", "calibration_intercept")}
    cutoff = float(value["sensitivity"]["threshold"])
    tumor = frame["y_true"].eq("primary_tumor").to_numpy()
    score = frame["probability_primary_tumor"].to_numpy()
    called = score >= cutoff
    data = []

    fig = plt.figure(figsize=(WIDTH, 4.75))
    top = fig.add_gridspec(1, 3, left=0.07, right=0.985, top=0.945, bottom=0.535, wspace=0.33)
    low = fig.add_gridspec(1, 2, left=0.125, right=0.985, top=0.40, bottom=0.095, wspace=0.42,
                           width_ratios=[1.75, 1])

    ax = fig.add_subplot(top[0])
    fpr, tpr, _ = roc_curve(tumor, score)
    ax.plot([0, 1], [0, 1], color=MUTED, lw=0.9, ls=DASHED)
    ax.plot(fpr, tpr, color=INK, lw=1.6)
    x, y = 1 - value["specificity"]["value"], value["sensitivity"]["value"]
    ax.scatter(x, y, s=30, color=INK, zorder=4, clip_on=False)
    ax.annotate(f"Locked cutoff {cutoff:.2f}", (x, y), (0.1, y - 0.15), fontsize=SMALL)
    ax.text(0.98, 0.05, f"ROC-AUC {value['roc_auc']['value']:.3f}\n({value['roc_auc']['ci_low']:.3f}\N{EN DASH}"
            f"{value['roc_auc']['ci_high']:.3f})", ha="right", fontsize=SMALL)
    square(ax, "1 \N{MINUS SIGN} specificity", "Sensitivity", "A  ROC curve")
    data += [{"panel": "A", "series": "roc", "x": a, "y": b} for a, b in zip(fpr, tpr, strict=True)]
    data.append({"panel": "A", "series": "locked_cutoff", "x": x, "y": y})

    ax = fig.add_subplot(top[1])
    precision, recall, _ = precision_recall_curve(tumor, score)
    prevalence = tumor.mean()
    ax.axhline(prevalence, color=MUTED, lw=0.9, ls=DASHED)
    ax.step(recall, precision, where="post", color=INK, lw=1.6)
    ax.scatter(y, tumor[called].mean(), s=30, color=INK, zorder=4, clip_on=False)
    ax.text(0, prevalence - 0.03, f"Tumor share {prevalence:.3f} (181/233)", va="top", fontsize=SMALL)
    ax.text(0, 0.05, f"Average precision {value['pr_auc']['value']:.3f}\n({value['pr_auc']['ci_low']:.3f}"
            f"\N{EN DASH}{value['pr_auc']['ci_high']:.3f})", fontsize=SMALL)
    square(ax, "Recall", "Precision", "B  Precision-recall curve")
    data += [{"panel": "B", "series": "precision_recall", "x": a, "y": b}
             for a, b in zip(recall, precision, strict=True)]
    data += [{"panel": "B", "series": "prevalence", "y": prevalence},
             {"panel": "B", "series": "locked_cutoff", "x": y, "y": tumor[called].mean()}]

    ax = fig.add_subplot(top[2])
    bins = calibration_bins(score, tumor)
    ax.plot([0, 1], [0, 1], color=MUTED, lw=0.9, ls=DASHED)
    ax.vlines(bins["mean_score"], bins["low"], bins["high"], color=INK, lw=1.2)
    ax.scatter(bins["mean_score"], bins["observed"], s=20, color=INK, zorder=3, clip_on=False)
    square(ax, "Mean predicted score in bin", "Observed tumor fraction", "C  Calibration")
    ax.set_ylim(-0.2, 1.03)
    for _, row in bins.iterrows():
        ax.text(row["mean_score"], -0.12, f"{row['n']:.0f}", ha="center", va="center", fontsize=SMALL)
    ax.axhline(-0.055, color=GRID, lw=0.6)
    ax.text(0.0, -0.12, "n", ha="center", va="center", fontsize=SMALL, color=MUTED)
    ax.text(0.0, 0.89, f"Slope {value['calibration_slope']['value']:.2f}\nIntercept \N{MINUS SIGN}"
            f"{abs(value['calibration_intercept']['value']):.2f}", fontsize=SMALL)
    data += [{"panel": "C", "series": "calibration", "x": row["mean_score"], "y": row["observed"],
              "low": row["low"], "high": row["high"], "n": row["n"]} for _, row in bins.iterrows()]

    ax = fig.add_subplot(low[0])
    rng = np.random.default_rng(0)
    for position, (mask, label) in enumerate(((tumor, "primary_tumor"), (~tumor, "normal_colon"))):
        spread = rng.uniform(-0.27, 0.27, mask.sum())
        ax.scatter(score[mask], position + spread, s=11, color=TISSUE[label], alpha=0.75, lw=0, clip_on=False)
        ax.text(cutoff + 0.015, position - 0.42, f"{called[mask].sum()} of {mask.sum()} called tumor",
                fontsize=SMALL, va="center")
        data += [{"panel": "D", "series": label, "x": item} for item in score[mask]]
    ax.axvline(cutoff, color=INK, lw=1, ls=DASHED)
    ax.text(cutoff - 0.015, -0.42, f"Locked cutoff {cutoff:.2f}", ha="right", va="center", fontsize=SMALL)
    ax.set_yticks([0, 1], ["Tumor", "Normal"])
    ax.set(xlim=(-0.02, 1.02), ylim=(1.4, -0.58), xlabel="Predicted score for tumor")
    ax.set_title("D  Scores of all 233 samples", fontsize=8)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.50", "0.75", "1"])
    ax.tick_params(length=2)
    ax.spines["left"].set_visible(False)

    ax = fig.add_subplot(low[1])
    counts = np.array([[(called & tumor).sum(), (~called & tumor).sum()],
                       [(called & ~tumor).sum(), (~called & ~tumor).sum()]])
    share = counts / counts.sum(axis=1, keepdims=True)
    ax.imshow(share, cmap="Greys", vmin=0, vmax=2.6, aspect="auto")
    for (row, column), count in np.ndenumerate(counts):
        ax.text(column, row, f"{count}\n{share[row, column]:.1%}", ha="center", va="center", fontsize=8,
                linespacing=1.35)
        data.append({"panel": "E", "series": f"actual_{'tumor' if row == 0 else 'normal'}_"
                     f"called_{'tumor' if column == 0 else 'normal'}", "y": share[row, column], "n": count})
    ax.set_xticks([0, 1], ["Tumor", "Normal"])
    ax.set_yticks([0, 1], ["Tumor", "Normal"])
    ax.set(xlabel="Called at 0.41", ylabel="Actual tissue")
    ax.set_title("E  Confusion matrix (row %)", fontsize=8)
    ax.axhline(0.5, color="white", lw=2)
    ax.axvline(0.5, color="white", lw=2)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    save(fig, "evaluation_task_c_external", pd.DataFrame(data))


def models_by_fold(metrics: pd.DataFrame) -> None:
    """E2. Every held-out fold of every model."""
    nested, models = pd.read_csv(ROOT / NESTED), pd.read_csv(ROOT / MODELS)
    names = {PANEL: PANEL, "Elastic Net": "elastic_net", "Linear SVM": "linear_svm",
             "Random Forest": "random_forest"}
    titles = {A: "A  Task A: three classes", B: "B  Task B: adjacent or healthy", C: "C  Task C: tumor or adjacent"}
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 2.35), sharey=True)
    fig.subplots_adjust(left=0.15, right=0.985, top=0.88, bottom=0.27, wspace=0.09)
    data = []
    for ax, task in zip(axes, (A, B, C), strict=True):
        if task == B:
            ax.set_facecolor(BAND)
        for position, (label, key) in enumerate(names.items()):
            frame = nested if label == PANEL else models[models["model"].eq(key)]
            scores = fold_scores(frame[frame["task"].eq(task)]).to_numpy()
            offset = np.linspace(-0.27, 0.27, len(scores))
            ax.scatter(scores, position + offset, s=9, color=MUTED, alpha=0.65, lw=0, clip_on=False)
            mean = pick(metrics, task, label, "GSE44076", "mean_outer_fold_macro_f1")["value"]
            ax.plot([mean, mean], [position - 0.36, position + 0.36], color=INK, lw=2, clip_on=False)
            ax.text(0.758, position, f"{mean:.3f}", va="center", fontsize=SMALL)
            data += [{"task": task, "model": label, "fold": n, "macro_f1": value, "mean": mean}
                     for n, value in enumerate(scores)]
        ax.set(xlim=(0.752, 1.003), ylim=(3.6, -0.6), xlabel="Macro-F1 (axis starts at 0.75)")
        ax.set_xticks([0.8, 0.9, 1], ["0.8", "0.9", "1"])
        ax.set_yticks(range(4), ["Nested panel", *list(names)[1:]])
        ax.set_title(titles[task], fontsize=8)
        ax.tick_params(length=2)
        ax.grid(axis="x", color=GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False)
    fig.legend(
        handles=[Line2D([], [], color=MUTED, marker="o", ms=3.5, lw=0, label="One held-out fold (15 per model)"),
                 Line2D([], [], color=INK, marker="|", ms=8, mew=2, lw=0, label="Mean of the folds"),
                 plt.Rectangle((0, 0), 1, 1, fc=BAND, ec=GRID, label="Class is also the collection method")],
        loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.56, -0.01),
    )
    save(fig, "evaluation_models_by_fold", pd.DataFrame(data))


SCENARIO_LABELS = [
    ("primary_fixed_panel", "Fixed five-gene panel"),
    ("borderline_sample_excluded_fixed_panel", "One borderline sample removed"),
    ("age_sex_matched_fixed_panel", "Age and sex matched"),
    ("age_sex_location_residualized", "Age, sex and location removed"),
    ("composition_and_demographic_residualized", "Cell composition and\ndemographics removed"),
    ("demographic_only", "Demographics only, no genes"),
]


def confounding_scenarios(metrics: pd.DataFrame) -> None:
    """E3. Task B under every recorded confounding scenario."""
    predictions = pd.read_csv(ROOT / SCENARIOS)
    fig = plt.figure(figsize=(WIDTH, 3.6))
    grid = fig.add_gridspec(1, 3, left=0.245, right=0.985, top=0.83, bottom=0.155, wspace=0.09,
                            width_ratios=[1.15, 1, 1])
    axes = [fig.add_subplot(grid[0])]
    axes += [fig.add_subplot(grid[i], sharey=axes[0]) for i in (1, 2)]
    data, labels = [], []
    for position, (scenario, label) in enumerate(SCENARIO_LABELS):
        frame = predictions[predictions["scenario"].eq(scenario)]
        model = f"Fixed panel: {scenario}"
        scores = fold_scores(frame).to_numpy()
        axes[0].scatter(scores, position + np.linspace(-0.15, 0.18, len(scores)), s=9, color=MUTED, alpha=0.65,
                        lw=0, clip_on=False)
        for ax, metric in zip(axes, ("f1_macro", "sensitivity", "specificity"), strict=True):
            row = pick(metrics, B, model, "GSE44076", metric)
            if metric == "f1_macro":
                labels.append(f"{label}\n{row['n_positive']:.0f} adjacent, {row['n_negative']:.0f} healthy")
                text = f"{row['value']:.3f}"
            else:
                ax.plot([row["ci_low"], row["ci_high"]], [position] * 2, color=INK, lw=1.4, solid_capstyle="butt")
                text = span(row)
            ax.scatter(row["value"], position, s=26, color=INK, zorder=3, clip_on=False,
                       marker="s" if scenario == "demographic_only" else "o")
            place = row["value"] if metric == "f1_macro" else (row["ci_low"] + row["ci_high"]) / 2
            ax.text(min(max(place, 0.33), 0.67 if metric != "f1_macro" else 0.95), position - 0.39, text,
                    ha="center", va="center", fontsize=SMALL,
                    bbox={"facecolor": BAND, "edgecolor": "none", "pad": 0.4})
            data.append(row)
    baseline = pick(metrics, B, "Fixed panel: demographic_only", "GSE44076", "f1_macro")["value"]
    axes[0].axvline(baseline, color=MUTED, lw=0.9, ls=DASHED, zorder=1)
    for ax, title in zip(axes, ("Macro-F1", "Sensitivity (adjacent)", "Specificity (healthy)"), strict=True):
        ax.set_title(title, fontsize=8)
        ax.set_facecolor(BAND)
        ax.set(xlim=(-0.03, 1.03), ylim=(5.55, -0.75))
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.50", "0.75", "1"])
        ax.grid(axis="x", color="#dddddd", lw=0.6)
        ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False)
        ax.tick_params(length=2)
    axes[0].set_yticks(range(len(labels)), labels)
    axes[0].tick_params(axis="y", length=0)
    for ax in axes[1:]:
        ax.tick_params(axis="y", labelleft=False, length=0)
    fig.text(0.012, 0.95, "Every row is confounded: all healthy samples are biopsies and all adjacent "
             "samples are surgical", fontsize=7.5)
    fig.legend(
        handles=[Line2D([], [], color=INK, marker="o", ms=5, lw=1.4, label="Pooled held-out result"),
                 Line2D([], [], color=MUTED, marker="o", ms=3.5, lw=0, label="One held-out fold"),
                 Line2D([], [], color=MUTED, lw=0.9, ls=DASHED, label=f"Demographics only ({baseline:.3f})")],
        loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.62, -0.01),
    )
    save(fig, "evaluation_task_b_confounding", pd.DataFrame(data))


def task_b_transfer(metrics: pd.DataFrame) -> None:
    """E4. Task B scores in the training cohort and in two outside cohorts."""
    nested = pd.read_csv(ROOT / NESTED)
    inside = average_repeats(nested[nested["task"].eq(B)], CLASSES[B])
    outside, ranks = pd.read_csv(ROOT / GSE4107), pd.read_csv(ROOT / GSE161023)
    healthy, cancer = "healthy", "adjacent_normal"
    panels = [
        ("A  GSE44076, internal", inside["probability_adjacent_normal"], inside["y_true"], PANEL, "GSE44076",
         "Held-out probability of adjacent", ("Healthy", "Adjacent"), (-0.03, 1.03), 0.5,
         "Biopsy against surgery:\nconfounded by collection"),
        ("B  GSE4107, four-gene refit", outside["probability_adjacent_normal"], outside["y_true"],
         "Four-gene refit", "GSE4107", "Probability of adjacent", ("Healthy", "Adjacent"), (-0.03, 1.03), 0.5,
         "Biopsy against surgery:\nconfounded by collection"),
        ("C  GSE161023, rank score", ranks["panel_score"], ranks["crc_status"].map({1: cancer, 0: healthy}),
         "Five-gene rank score", "GSE161023", "Mean directed rank, five genes", ("Cancer-free", "Cancer"),
         None, None, "Surgery in both groups\n(assumed, not recorded)"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(WIDTH, 3.0))
    fig.subplots_adjust(left=0.075, right=0.985, top=0.75, bottom=0.17, wspace=0.36)
    rng, data = np.random.default_rng(0), []
    for ax, (title, score, truth, model, cohort, ylabel, names, limits, cutoff, note) in zip(axes, panels, strict=True):
        ticks = []
        for position, (label, name) in enumerate(zip((healthy, cancer), names, strict=True)):
            values = score[truth.eq(label)].to_numpy()
            ax.scatter(position + rng.uniform(-0.22, 0.22, len(values)), values, s=12, color=TISSUE[label],
                       alpha=0.75, lw=0, clip_on=False)
            ax.plot([position - 0.32, position + 0.32], [np.median(values)] * 2, color=INK, lw=1.8)
            ticks.append(f"{name}\nn = {len(values)}")
            data += [{"cohort": cohort, "group": name.replace("\n", " "), "score": item} for item in values]
        ax.set_xticks([0, 1], ticks)
        ax.set(xlim=(-0.5, 1.5), ylabel=ylabel)
        if limits:
            ax.set_ylim(*limits)
            ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
        if cutoff is not None:
            ax.axhline(cutoff, color=INK, lw=1, ls=DASHED)
        ax.tick_params(length=2)
        if cohort == "GSE4107":
            ax.text(0.5, 0.09, f"All 22 scores are below {np.ceil(score.max() * 100) / 100:.2f}", ha="center", fontsize=SMALL)
        row = pick(metrics, B, model, cohort, "roc_auc")
        ax.text(-0.5, 1.29, title, transform=ax.get_xaxis_transform(), fontsize=8, fontweight="bold")
        ax.text(-0.5, 1.05, f"{note}\nROC-AUC {span(row)}", transform=ax.get_xaxis_transform(), fontsize=SMALL,
                linespacing=1.25)
    fig.legend(
        handles=[Line2D([], [], color=INK, lw=1.8, label="Median"),
                 Line2D([], [], color=INK, lw=1, ls=DASHED, label="Cutoff 0.50 (none was set for GSE161023)")],
        loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.53, -0.015),
    )
    save(fig, "evaluation_task_b_transfer", pd.DataFrame(data))


def threshold_curves(metrics: pd.DataFrame) -> None:
    """E6. Sensitivity and specificity at every threshold, with the locked one marked."""
    inside, outside = pd.read_csv(ROOT / RANK_OOF), external_primary(ROOT)
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.7), sharey=True)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.9, bottom=0.17, wspace=0.09)
    grid, data = np.linspace(0, 1, 1001), []
    panels = (("A  GSE44076, held-out folds (98 tumor, 98 adjacent)", "GSE44076", inside["probability_tumor"],
               inside["y_true"].eq("tumor")),
              ("B  GSE41258, external (181 tumor, 52 normal)", "GSE41258", outside["probability_primary_tumor"],
               outside["y_true"].eq("primary_tumor")))
    for ax, (title, cohort, score, tumor) in zip(axes, panels, strict=True):
        called = score.to_numpy()[:, None] >= grid[None, :]
        lines = {"sensitivity": called[tumor].mean(axis=0), "specificity": (~called[~tumor]).mean(axis=0)}
        cutoff = pick(metrics, C, "CEMIP and ETV4 rank model", cohort, "sensitivity")["threshold"]
        ax.axvline(cutoff, color=INK, lw=1, ls=DASHED, zorder=1)
        for (metric, values), color, shift in zip(
            lines.items(), (TISSUE["tumor"], TISSUE["normal_colon"]), (-0.006, 0.006), strict=True
        ):
            ax.plot(grid, values, color=color, lw=2)
            row = pick(metrics, C, "CEMIP and ETV4 rank model", cohort, metric)
            ax.plot([cutoff + shift] * 2, [row["ci_low"], row["ci_high"]], color=INK, lw=1.3, zorder=3)
            ax.scatter(cutoff + shift, row["value"], s=24, zorder=4, clip_on=False, edgecolor=INK, lw=1,
                       color=color, marker="o" if metric == "sensitivity" else "s")
            data += [{"cohort": cohort, "metric": metric, "threshold": x, "value": y}
                     for x, y in zip(grid, values, strict=True)]
        ax.text(cutoff + 0.02, 0.03, f"Cutoff {cutoff:.2f}, locked", fontsize=SMALL)
        ax.set_title(title, fontsize=8)
        ax.set(xlim=(0, 1), ylim=(-0.02, 1.02), xlabel="Threshold on the predicted tumor score")
        ax.set_xticks([0, 0.25, 0.5, 0.75, 1], ["0", "0.25", "0.50", "0.75", "1"])
        ax.set_yticks([0, 0.5, 1], ["0", "0.5", "1"])
        ax.tick_params(length=2)
    axes[0].set_ylabel("Fraction correct")
    place = {"GSE44076": ((0.82, 0.38, "right"), (0.19, 0.38, "left")),
             "GSE41258": ((0.93, 0.38, "right"), (0.08, 0.38, "left"))}
    for ax, cohort in zip(axes, place, strict=True):
        for metric, (x, y, side) in zip(("sensitivity", "specificity"), place[cohort], strict=True):
            row = pick(metrics, C, "CEMIP and ETV4 rank model", cohort, metric)
            ax.text(x, y, f"{metric.capitalize()}\n" + span(row).replace(" ", "\n"), ha=side, fontsize=SMALL, linespacing=1.25)
    save(fig, "evaluation_threshold_transfer", pd.DataFrame(data))


def permutation_null(metrics: pd.DataFrame) -> None:
    """E7. Nested permutation null distributions with the observed scores."""
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.4), sharey=True, sharex=True)
    fig.subplots_adjust(left=0.075, right=0.975, top=0.9, bottom=0.19, wspace=0.09)
    edges, data = np.arange(0.3, 1.0001, 0.02), []
    titles = {B: "A  Task B: adjacent or healthy", C: "B  Task C: tumor or adjacent"}
    for ax, task in zip(axes, (B, C), strict=True):
        table = pd.read_csv(ROOT / PERMUTATION / f"{task}_scores.csv")
        # Iteration 0 is the run with the true labels.
        scores = table.loc[table["iteration"].gt(0), "mean_outer_fold_macro_f1"].to_numpy()
        ax.hist(scores, bins=edges, color="#9a9a9a", edgecolor="white", lw=0.5)
        observed = pick(metrics, task, PANEL, "GSE44076", "nested_permutation_observed_macro_f1")["value"]
        maximum = pick(metrics, task, PANEL, "GSE44076", "nested_permutation_null_maximum")["value"]
        p_value = pick(metrics, task, PANEL, "GSE44076", "nested_permutation_p_value")["value"]
        ax.axvline(observed, color=INK, lw=2, clip_on=False)
        ax.text(observed - 0.012, 0.93, f"Observed {observed:.3f}\nP = {p_value:.6f}", ha="right", va="top",
                transform=ax.get_xaxis_transform(), fontsize=SMALL, linespacing=1.25)
        ax.annotate(f"Highest null score\n{maximum:.3f}", (maximum, 1), (maximum + 0.02, 34), fontsize=SMALL,
                    arrowprops={"arrowstyle": "-", "color": MUTED, "lw": 0.7}, linespacing=1.25)
        ax.set_title(titles[task], fontsize=8)
        ax.set(xlim=(0.3, 1.005), xlabel="Mean macro-F1 of the held-out folds")
        ax.set_xticks([0.4, 0.6, 0.8, 1], ["0.4", "0.6", "0.8", "1"])
        ax.tick_params(length=2)
        data += [{"task": task, "series": "shuffled_labels", "macro_f1": value} for value in scores]
        data.append({"task": task, "series": "observed", "macro_f1": observed})
    axes[0].set_ylabel("Permutations (of 1,000)")
    save(fig, "evaluation_permutation_null", pd.DataFrame(data))


FIGURE_BUILDERS = (overview, models_by_fold, confounding_scenarios, task_b_transfer, task_c_external,
                   threshold_curves, permutation_null)


def main() -> None:
    metrics = load_metrics(ROOT)
    with plt.rc_context(EVALUATION_STYLE):
        for build in FIGURE_BUILDERS:
            build(metrics)


if __name__ == "__main__":
    main()
