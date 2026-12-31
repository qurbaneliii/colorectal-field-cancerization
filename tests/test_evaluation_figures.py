"""The evaluation figures show exactly the values of metrics_latest.csv."""
from io import StringIO
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from scripts import build_evaluation_figures as figures
from scripts.build_evaluation_metrics import OUTPUT, PANEL, A, B, C, Table, build

RANK, DIRECTION = "CEMIP and ETV4 rank model", "Tumor-direction rank score"


@pytest.fixture(scope="module")
def metrics(root: Path) -> pd.DataFrame:
    return pd.read_csv(root / OUTPUT)


@pytest.fixture(scope="module")
def drawn(metrics: pd.DataFrame) -> dict:
    """Draw every figure without writing files."""
    result, patch = {}, pytest.MonkeyPatch()
    patch.setattr(figures, "save", lambda fig, stem, data: result.update({stem: (fig, data)}))
    with plt.rc_context(figures.EVALUATION_STYLE):
        for draw in figures.FIGURE_BUILDERS:
            draw(metrics)
        yield result
    patch.undo()
    plt.close("all")


def stored(root: Path, stem: str) -> pd.DataFrame:
    return pd.read_csv(root / f"results/figure_data/{stem}.csv")


def test_metrics_table_is_rebuilt_from_the_committed_predictions(root: Path, metrics: pd.DataFrame):
    rebuilt = pd.read_csv(StringIO(build(root).to_csv(index=False, float_format="%.12g")))
    pd.testing.assert_frame_equal(rebuilt, metrics, rtol=0, atol=1e-9)


def test_metrics_builder_stops_on_a_mismatch(root: Path):
    with pytest.raises(ValueError, match="recomputed"):
        Table(root).add(B, PANEL, "GSE44076", "internal", "roc_auc", 0.9, OUTPUT, published=0.9 + 2e-6)


@pytest.mark.parametrize(("task", "model", "cohort", "metric", "expected"), [
    (B, "Fixed panel: composition_and_demographic_residualized", "GSE44076", "f1_macro", 0.850),
    (B, "Fixed panel: demographic_only", "GSE44076", "f1_macro", 0.626),
    (B, PANEL, "GSE44076", "mean_outer_fold_macro_f1", 1.000),
    (B, "Five-gene rank score", "GSE161023", "roc_auc", 0.476),
    (C, RANK, "GSE41258", "roc_auc", 0.983),
    (C, RANK, "GSE41258", "sensitivity", 1.000),
    (C, RANK, "GSE41258", "specificity", 0.558),
    (C, RANK, "GSE41258", "calibration_slope", 2.62),
    (C, RANK, "GSE41258", "calibration_intercept", -2.07),
    (C, DIRECTION, "GSE106582", "roc_auc", 0.983),
    (C, DIRECTION, "GSE106582", "sensitivity", 0.961),
    (C, DIRECTION, "GSE106582", "specificity", 0.957),
])
def test_fixed_results_are_unchanged(metrics, task, model, cohort, metric, expected):
    digits = 2 if metric.startswith("calibration") else 3
    assert round(figures.pick(metrics, task, model, cohort, metric)["value"], digits) == expected


def test_drawn_values_equal_the_stored_source_data(root: Path, drawn: dict):
    assert len(drawn) == 7
    for stem, (_, data) in drawn.items():
        fresh = data.reset_index(drop=True)
        committed = stored(root, stem)
        assert list(fresh) == list(committed)
        for column in fresh:
            if pd.api.types.is_numeric_dtype(committed[column]) and committed[column].dtype != bool:
                np.testing.assert_allclose(fresh[column].astype(float), committed[column], rtol=0, atol=1e-9)
            else:
                assert fresh[column].fillna("").astype(str).tolist() == committed[column].fillna("").astype(str).tolist()


def test_points_in_the_overview_and_confounding_figures_equal_the_metrics(metrics, drawn):
    """Read the marker positions back from the drawn axes."""
    for stem, names in (
        ("evaluation_overview", (("roc_auc", "roc_auc_ovr_macro"), ("sensitivity",), ("specificity",))),
        ("evaluation_task_b_confounding", (("f1_macro",), ("sensitivity",), ("specificity",))),
    ):
        fig, data = drawn[stem]
        keys = ["task", "model", "cohort", "metric"]
        merged = data.merge(metrics, on=keys, suffixes=("", "_table"), validate="one_to_one")
        assert len(merged) == len(data)
        assert np.array_equal(merged["value"], merged["value_table"])
        for ax, wanted in zip(fig.axes, names, strict=True):
            offsets = [np.asarray(item.get_offsets()) for item in ax.collections if hasattr(item, "get_offsets")]
            shown = sorted(float(item[0, 0]) for item in offsets if len(item) == 1)
            assert shown == pytest.approx(sorted(data.loc[data["metric"].isin(wanted), "value"]), abs=1e-12)


def test_curves_and_folds_agree_with_the_metrics(root: Path, metrics):
    curve = stored(root, "evaluation_threshold_transfer")
    for cohort in ("GSE44076", "GSE41258"):
        for metric in ("sensitivity", "specificity"):
            row = figures.pick(metrics, C, RANK, cohort, metric)
            at = curve[curve["cohort"].eq(cohort) & curve["metric"].eq(metric)
                       & curve["threshold"].sub(row["threshold"]).abs().lt(1e-9)]
            assert at["value"].item() == pytest.approx(row["value"], abs=1e-9)

    folds = stored(root, "evaluation_models_by_fold")
    assert folds.groupby(["task", "model"]).size().eq(15).all()
    for (task, model), values in folds.groupby(["task", "model"]):
        row = figures.pick(metrics, task, model, "GSE44076", "mean_outer_fold_macro_f1")
        assert values["macro_f1"].mean() == pytest.approx(row["value"], abs=1e-9)
    assert set(folds["task"]) == {A, B, C}

    matrix = stored(root, "evaluation_task_c_external").query("panel == 'E'").set_index("series")
    assert matrix["n"].astype(int).to_dict() == {
        "actual_tumor_called_tumor": 181, "actual_tumor_called_normal": 0,
        "actual_normal_called_tumor": 23, "actual_normal_called_normal": 29,
    }

    permuted = stored(root, "evaluation_permutation_null")
    for task, values in permuted.groupby("task"):
        scores = values.loc[values["series"].eq("shuffled_labels"), "macro_f1"]
        observed = values.loc[values["series"].eq("observed"), "macro_f1"].item()
        assert len(scores) == 1000
        p_value = (1 + scores.ge(observed).sum()) / 1001
        assert p_value == pytest.approx(figures.pick(
            metrics, task, PANEL, "GSE44076", "nested_permutation_p_value")["value"], abs=1e-12)


def test_figures_keep_their_print_size_and_text_of_at_least_seven_points(root: Path, drawn: dict):
    for stem, (fig, _) in drawn.items():
        assert fig.get_size_inches()[0] * 25.4 == pytest.approx(180)
        small = {item.get_text() for item in fig.findobj(plt.Text) if item.get_text().strip() and item.get_fontsize() < 7}
        assert not small, (stem, small)
        assert all((root / f"results/figures/{stem}.{kind}").is_file() for kind in ("png", "pdf", "svg"))


def test_task_b_figures_and_legends_name_the_collection_confound(root: Path, drawn: dict):
    legends = (root / "manuscript/figure_legends.md").read_text(encoding="utf-8").split("**Figure ")
    for stem in ("evaluation_overview", "evaluation_task_b_confounding", "evaluation_task_b_transfer"):
        shown = " ".join(item.get_text() for item in drawn[stem][0].findobj(plt.Text))
        assert "confounded" in shown, stem
        legend = next(text for text in legends if f"`{stem}`" in text)
        assert "confounded" in legend and "biops" in legend, stem
    for stem in drawn:
        assert any(f"`{stem}`" in text for text in legends), stem
