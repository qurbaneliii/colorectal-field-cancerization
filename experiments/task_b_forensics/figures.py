"""Render the Task B evidence from verified archived and fresh predictions."""

import argparse
import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.metrics import balanced_accuracy_score, precision_recall_curve, roc_curve  # noqa: E402
from statsmodels.stats.proportion import proportion_confint  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.task_b_forensics.replay import metrics  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402

RES = ROOT / "results"
NEST = RES / "NEST-CAL-B-02"
EXT = RES / "GSE4107-REPLAY-02"
ARCH = RES / "TASK-B-REPLAY-02/hosted_summary.json"
HANDLE = RES / "HANDLE-B-02"
ROBUST = RES / "ROBUST-B-02"
COLORS = {"healthy": "#206f70", "adjacent_normal": "#af552b"}
TISSUE = {"healthy": "Healthy", "adjacent_normal": "CRC-associated"}


def checked(directory, name):
    manifest = json.loads((directory / "run.json").read_text())
    path = directory / name
    if manifest["output_sha256"][name] != file_sha256(path):
        raise ValueError(f"Stale report input {name}")
    return path


def write(fig, out, name):
    fig.savefig(out / f"{name}.pdf")
    fig.savefig(out / f"{name}.png", dpi=240)
    plt.close(fig)


def calibration_points(frame, bins):
    work = frame.assign(bin=bins)
    data = (
        work.groupby("bin", observed=True)
        .agg(
            count=("observed", "size"),
            cases=("observed", "sum"),
            mean_score=("score", "mean"),
            observed_fraction=("observed", "mean"),
        )
        .reset_index()
    )
    data["low"], data["high"] = proportion_confint(data.cases, data["count"], method="wilson")
    return data


def build(out):
    out.mkdir(parents=True, exist_ok=False)
    archive = json.loads(ARCH.read_text())[0]
    assert archive["archive_curves"] == "PASS"
    archived_bins = pd.DataFrame(archive["calibration_bins"])
    archived_bins["low"], archived_bins["high"] = proportion_confint(
        archived_bins.cases,
        archived_bins["count"],
        method="wilson",
    )
    native = checked(NEST, "donor_means.csv")
    cross = pd.read_csv(native)
    frozen = cross.query("method == 'native_0.5'")
    calibrated = cross.query("method == 'crossfit_platt_0.5'")
    ext_path = checked(EXT, "gse4107_evaluation_predictions.csv")
    dev_path = checked(EXT, "gse4107_refit_development_scores.csv")
    ext = pd.read_csv(ext_path).rename(columns={"probability_adjacent_normal": "score"})
    ext["observed"] = ext.y_true.eq("adjacent_normal")
    dev = pd.read_csv(dev_path).rename(columns={"probability_adjacent_normal": "score"})
    panel, axes = plt.subplots(1, 3, figsize=(12.6, 3.6), layout="constrained")
    axes[0].bar(
        ["Healthy\ncolonoscopy", "CRC-associated\nresection"], [50, 98], color=list(COLORS.values())
    )
    axes[0].set(ylabel="Unique donors", title="A  Task B acquisition")
    for j, count in enumerate([50, 98]):
        axes[0].text(j, count + 2, str(count), ha="center")
    axes[0].set_ylim(0, 110)
    axes[1].plot([0, 1], [0, 1], color="#888", ls="--")
    panels = [
        ("archived", archived_bins),
        (
            "native",
            calibration_points(
                frozen, pd.cut(frozen.score, np.linspace(0, 1, 5), include_lowest=True)
            ),
        ),
        (
            "Platt",
            calibration_points(
                calibrated, pd.cut(calibrated.score, np.linspace(0, 1, 5), include_lowest=True)
            ),
        ),
    ]
    for name, data in panels:
        y = data.observed_fraction
        axes[1].errorbar(
            data.mean_score,
            y,
            yerr=np.maximum(0, [y - data.low, data.high - y]),
            fmt="o-",
            ms=3,
            label=name,
        )
    axes[1].set(
        xlabel="Mean predicted probability",
        ylabel="Observed fraction",
        title="B  Donor-mean calibration",
    )
    axes[1].legend(frameon=False, fontsize=8)
    for label, part in ext.groupby("y_true"):
        axes[2].hist(
            part.score,
            bins=np.geomspace(1e-5, 0.55, 22),
            color=COLORS[label],
            alpha=0.7,
            label=label,
        )
    axes[2].axvline(0.5, color="#555", ls="--", label="Locked cutoff")
    axes[2].set(
        xlabel="GSE4107 probability",
        ylabel="Unique donors",
        title="C  Threshold transport",
        xlim=(1e-5, 0.55),
        xscale="log",
    )
    axes[2].legend(frameon=False, fontsize=8)
    write(panel, out, "task-b-diagnosis")
    pd.concat([d.assign(method=n) for n, d in panels], ignore_index=True).to_csv(
        out / "calibration_bins.csv", index=False
    )

    panel, axes = plt.subplots(1, 3, figsize=(12.6, 3.6), layout="constrained")
    for title, data in [("GSE44076 native OOF (148)", frozen), ("GSE4107 exposed test (22)", ext)]:
        p, y = data.score, data.observed
        x, t, _ = roc_curve(y, p)
        axes[0].plot(x, t, label=title)
        pre, rec, _ = precision_recall_curve(y, p)
        axes[1].step(rec, pre, where="post", label=title)
        axes[1].axhline(y.mean(), color="#aaa", ls=":", lw=1)
    axes[0].plot([0, 1], [0, 1], ls="--", color="#aaa")
    axes[0].set(xlabel="False positive rate", ylabel="True positive rate", title="A  ROC")
    axes[1].set(
        xlabel="Recall", ylabel="Precision", title="B  Precision and recall", ylim=(0, 1.02)
    )
    axes[0].legend(frameon=False, fontsize=7, loc="lower right")
    for label, color in COLORS.items():
        train = dev.loc[dev.y_true.eq(label), "score"].to_numpy()
        test = ext.loc[ext.y_true.eq(label), "score"].to_numpy()
        axes[2].scatter(
            np.sort(train),
            np.linspace(0, 1, len(train)),
            label=f"Dev fit · {TISSUE[label]}",
            s=6,
            color=color,
        )
        axes[2].plot(
            np.sort(test),
            np.linspace(0, 1, len(test)),
            label=f"Test · {TISSUE[label]}",
            color=color,
            ls="--",
        )
    axes[2].axvline(0.5, color="#aaa", ls=":")
    axes[2].set(
        xlabel="Four-gene refit score",
        ylabel="Empirical cumulative fraction",
        title="C  Score distributions",
        xscale="log",
        xlim=(1e-5, 1.03),
    )
    axes[2].legend(frameon=False, fontsize=6, loc="lower center")
    write(panel, out, "task-b-transport")
    thresholds = np.unique(np.r_[0, ext.score.to_numpy(), 0.5, 1])
    pd.DataFrame(
        dict(
            threshold=thresholds,
            balanced_accuracy=[
                balanced_accuracy_score(ext.observed, ext.score >= t) for t in thresholds
            ],
            role="exploratory_no_threshold_selection",
        )
    ).to_csv(out / "exploratory_threshold_curve.csv", index=False)

    learning = checked(ROBUST, "learning_curve.csv")
    handling = checked(HANDLE, "handling_scores.csv")
    p = pd.read_csv(learning)
    group_scores = pd.read_csv(handling)
    panel, axes = plt.subplots(1, 2, figsize=(8.5, 3.6), layout="constrained")
    axes[0].errorbar(
        p.training_donors.astype(str),
        p.auc,
        yerr=[p.auc - p.ci_low, p.ci_high - p.auc],
        fmt="o-",
        color="#206f70",
    )
    axes[0].set(
        xlabel="Training donors in one archived repeat",
        ylabel="Held-out ROC AUC",
        title="A  Learning curve",
    )
    groups = [group_scores.loc[group_scores.tissue_class.eq(k), "handling_score"] for k in COLORS]
    axes[1].boxplot(groups, tick_labels=["Healthy", "CRC-associated"])
    axes[1].set(ylabel="Independent signed handling score", title="B  Ex vivo delay signature")
    write(panel, out, "task-b-robustness")
    findings = metrics(ext.observed, ext.score, ext.score >= 0.5)
    findings["score_ranges"] = (
        ext.groupby("y_true").score.agg(["min", "median", "max"]).to_dict("index")
    )
    findings["development_resubstitution_score_ranges"] = (
        dev.groupby("y_true").score.agg(["min", "median", "max"]).to_dict("index")
    )
    (out / "external_summary.json").write_text(
        json.dumps(findings, indent=2, allow_nan=False) + "\n"
    )
    files = [ARCH, native, ext_path, dev_path, learning, handling]
    manifest = dict(
        script=str(Path(__file__).relative_to(ROOT)),
        input_sha256={str(p.relative_to(ROOT)): file_sha256(p) for p in files},
        output_sha256={p.name: file_sha256(p) for p in sorted(out.iterdir())},
    )
    (out / "figure_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    build(parser.parse_args().output)
