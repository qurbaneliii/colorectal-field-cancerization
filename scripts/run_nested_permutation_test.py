"""Permutation test that repeats the whole nested compact-panel procedure for every permutation.

`run_permutation_tests.py` refits one Elastic Net with hyperparameters taken from the observed
labels. This script instead redraws the folds, tunes, ranks genes, chooses the panel size and
refits inside every permutation, so its p value belongs to the nested-panel result.

Runs can be split with --start and --count, and joined with --merge. A p value is written only
when every planned permutation is present; until then the summary says PARTIAL. See
reports/nested_permutation_protocol.md.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
import warnings
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(variable, "1")

import numpy as np
import pandas as pd
import yaml
from joblib import Parallel, delayed
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import f1_score
from sklearn.model_selection import GridSearchCV

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.run_compact_panel_analysis import (
    choose_panel,
    fit_panel_model,
    inner_panel_scores,
    panel_specs,
    rank_training_features,
)
from scripts.run_permutation_tests import TASKS, permute_labels
from src.data.provenance import expression_path, file_sha256
from src.modeling.pipelines import build_pipeline, parameter_grid
from src.modeling.splitters import stratified_group_splits


def nested_policy_score(
    x: np.ndarray, y: np.ndarray, groups: np.ndarray, genes: list[str], modeling: dict
) -> tuple[float, list[str], list[dict]]:
    """Mean outer-fold macro-F1 of the published nested policy for the given labels."""
    position = {gene: index for index, gene in enumerate(genes)}
    scores, sizes, tuned = [], [], []
    for seed in map(int, modeling["seeds"]):
        outer = stratified_group_splits(y, groups, int(modeling["outer_splits"]), seed)
        for fold, (train, test) in enumerate(outer):
            search = GridSearchCV(
                build_pipeline("elastic_net", seed, modeling),
                parameter_grid("elastic_net", modeling),
                scoring="f1_macro",
                cv=stratified_group_splits(
                    y[train], groups[train], int(modeling["inner_splits"]), seed + 1000 + fold
                ),
                refit=False,
                error_score="raise",
            ).fit(x[train], y[train], groups=groups[train])
            parameters = search.best_params_
            inner = inner_panel_scores(
                x[train], y[train], groups[train], genes, parameters, seed + fold, modeling
            )
            size, _ = choose_panel(inner, modeling)
            ranked, _ = rank_training_features(
                x[train], y[train], genes, parameters, seed, modeling
            )
            columns = [position[g] for g in panel_specs(ranked, modeling["compact_panels"])[size]]
            model = fit_panel_model(x[train][:, columns], y[train], parameters, seed, modeling)
            scores.append(f1_score(y[test], model.predict(x[test][:, columns]), average="macro"))
            sizes.append(size)
            tuned.append(parameters)
    return float(np.mean(scores)), sizes, tuned


def one_score(iteration: int, task: str, x, y, groups, genes, modeling, seed: int) -> dict:
    """Score permutation `iteration`; iteration 0 keeps the observed labels."""
    started = time.monotonic()
    labels = y
    if iteration:
        rng = np.random.default_rng([seed, list(TASKS).index(task), iteration])
        labels = permute_labels(task, y, groups, rng)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        score, _, _ = nested_policy_score(x, labels, groups, genes, modeling)
    return {
        "task": task, "iteration": iteration, "mean_outer_fold_macro_f1": score,
        "seconds": time.monotonic() - started,
    }


def summarize(scores: pd.DataFrame, planned: int) -> dict[str, object]:
    """Give a p value only for a complete run."""
    if scores["iteration"].duplicated().any():
        raise ValueError("A permutation was recorded twice")
    observed = scores.loc[scores["iteration"].eq(0), "mean_outer_fold_macro_f1"]
    null = scores.loc[scores["iteration"].between(1, planned), "mean_outer_fold_macro_f1"]
    complete = len(observed) == 1 and len(null) == planned
    return {
        "status": "COMPLETE" if complete else "PARTIAL",
        "tested_procedure": "nested compact-panel policy, repeated in full for each permutation",
        "planned_permutations": planned,
        "completed_permutations": len(null),
        "observed_mean_macro_f1": float(observed.iloc[0]) if len(observed) == 1 else None,
        "permutation_p_value": (
            float((1 + null.ge(observed.iloc[0]).sum()) / (planned + 1)) if complete else None
        ),
        "minimum_attainable_p_value": 1 / (planned + 1),
    }


def read_result(folder: Path, task: str) -> dict[str, object]:
    """Load a finished result, recompute its p value and describe the null scores."""
    summary = json.loads((folder / f"{task}_summary.json").read_text(encoding="utf-8"))
    scores = pd.read_csv(folder / f"{task}_scores.csv")
    recomputed = summarize(scores, summary["planned_permutations"])
    if recomputed["status"] != "COMPLETE" or any(summary[k] != v for k, v in recomputed.items()):
        raise ValueError(f"{task}: the summary does not match a complete set of scores")
    null = scores.loc[scores["iteration"].gt(0), "mean_outer_fold_macro_f1"]
    return {**summary, "null_mean": null.mean(), "null_95_percentile": null.quantile(0.95), "null_maximum": null.max()}


def merge(parts: Path, output: Path, planned: int) -> None:
    """Join the score files of split runs and summarize each task."""
    scores = pd.concat([pd.read_csv(path) for path in sorted(parts.rglob("*_scores.csv"))])
    if scores["matrix_sha256"].nunique() != 1:
        raise ValueError("Parts were computed from different expression matrices")
    published = pd.read_csv(ROOT / "results/tables/nested_compact_panel_summary.csv")
    published = published[published["panel_size"].eq("nested_selected_policy")].set_index("task")
    output.mkdir(parents=True, exist_ok=True)
    for task, rows in scores.groupby("task"):
        summary = {
            "task": task, "expression_matrix_sha256": rows["matrix_sha256"].iloc[0],
            "published_mean_macro_f1": float(published.loc[task, "outer_fold_macro_f1_mean"]),
            **summarize(rows, planned),
        }
        rows.sort_values("iteration").to_csv(output / f"{task}_scores.csv", index=False)
        (output / f"{task}_summary.json").write_text(
            json.dumps(summary, indent=2) + "\n", encoding="utf-8"
        )
        print(json.dumps(summary, indent=2))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--task", choices=list(TASKS), default="task_b_field_effect")
    parser.add_argument("--start", type=int, default=0, help="first iteration; 0 is the observed run")
    parser.add_argument("--count", type=int, default=1)
    parser.add_argument("--jobs", type=int, default=os.cpu_count())
    parser.add_argument("--output", type=Path, default=ROOT / "results/nested_permutation")
    parser.add_argument("--merge", type=Path, help="directory with the score files of split runs")
    args = parser.parse_args()
    config = yaml.safe_load((ROOT / "config/analysis.yaml").read_text(encoding="utf-8"))
    paths = yaml.safe_load((ROOT / "config/paths.yaml").read_text(encoding="utf-8"))
    modeling = config["modeling"]
    planned = int(modeling["permutation_iterations"])
    if args.merge:
        merge(args.merge, args.output, planned)
        return
    if args.start < 0 or args.count < 1 or args.start + args.count > planned + 1:
        raise ValueError(f"Iterations must lie between 0 and {planned}")
    provenance = modeling["expression_provenance"]
    matrix = expression_path(ROOT / paths["processed"], "GSE44076", "gene", provenance)
    expression = pd.read_parquet(matrix).set_index("gene_symbol")
    metadata = pd.read_csv(ROOT / paths["metadata"] / "gse44076_samples.csv", dtype=str)
    selected = metadata[
        metadata["inclusion_status"].eq("included") & metadata["tissue_class"].isin(TASKS[args.task])
    ]
    x = expression[selected["geo_accession"]].T.to_numpy(dtype=np.float32)
    args.output.mkdir(parents=True, exist_ok=True)
    scores_path = args.output / f"{args.task}_from_{args.start}_scores.csv"
    if scores_path.exists():
        raise FileExistsError(scores_path)
    digest, rows, stop = file_sha256(matrix), [], args.start + args.count
    # Save after every batch, so that an interrupted part keeps its finished permutations.
    batch = 8 * args.jobs
    with Parallel(n_jobs=args.jobs) as pool:
        for first in range(args.start, stop, batch):
            rows += pool(
                delayed(one_score)(
                    iteration, args.task, x, selected["tissue_class"].to_numpy(),
                    selected["donor_or_patient_group"].to_numpy(),
                    expression.index.astype(str).tolist(), modeling,
                    int(config["project"]["random_seed"]),
                )
                for iteration in range(first, min(first + batch, stop))
            )
            pd.DataFrame(rows).assign(matrix_sha256=digest).to_csv(scores_path, index=False)
            print(f"{args.task}: {len(rows)}/{args.count} done", flush=True)


if __name__ == "__main__":
    main()
