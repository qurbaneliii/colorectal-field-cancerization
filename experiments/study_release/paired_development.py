"""Compare frozen interpolation and PM ranks on common donor resamples."""

import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.verify_phase_ii import binary_metrics  # noqa: E402
from src.data.provenance import file_sha256  # noqa: E402

METRICS = ["roc_auc", "balanced_accuracy", "f1_macro", "brier_score", "log_loss"]


def contrasts(y, frame, ix):
    values = []
    for method in ["frozen", "rank"]:
        p = frame["probability"][method].to_numpy(dtype=float)[ix]
        d = frame["decision"][method].to_numpy(dtype=bool)[ix]
        values.append(binary_metrics(y[ix], d, p))
    return [values[0][name] - values[1][name] for name in METRICS]


def main(out):
    out.mkdir(parents=True, exist_ok=False)
    pred = ROOT / "results/VERIFY-PM-01/repeat_mean.csv"
    meta = ROOT / "data/metadata/gse44076_samples.csv"
    frame = pd.read_csv(pred).loc[lambda x: x.method.isin(["rank", "frozen"])]
    donors = pd.read_csv(meta, usecols=["geo_accession", "patient_id"], dtype=str)
    frame = frame.merge(
        donors, left_on="sample_id", right_on="geo_accession", validate="many_to_one"
    )
    rows = []
    for task, data in frame.groupby("task"):
        wide = data.pivot(
            index=["sample_id", "patient_id", "observed"],
            columns="method",
            values=["probability", "decision"],
        )
        if wide.isna().any().any():
            raise ValueError("Unpaired model predictions")
        y = wide.index.get_level_values("observed").to_numpy(dtype=bool)
        donor = wide.index.get_level_values("patient_id").to_numpy()
        groups = [np.flatnonzero(donor == d) for d in np.unique(donor)]
        one_per_donor = len(groups) == len(y)
        strata = [np.flatnonzero(y == outcome) for outcome in (False, True)]
        point = contrasts(y, wide, np.arange(len(y)))
        rng = np.random.default_rng(44076)
        draws = []
        for _ in range(2000):
            if one_per_donor:
                ix = np.concatenate([rng.choice(s, len(s), replace=True) for s in strata])
            else:
                ix = np.concatenate(
                    [groups[i] for i in rng.integers(len(groups), size=len(groups))]
                )
            if np.unique(y[ix]).size == 2:
                draws.append(contrasts(y, wide, ix))
        intervals = np.quantile(draws, [0.025, 0.975], axis=0)
        for i, metric in enumerate(METRICS):
            rows.append(
                dict(
                    task=task,
                    metric=metric,
                    delta_frozen_minus_rank=point[i],
                    lower=intervals[0, i],
                    upper=intervals[1, i],
                    valid_draws=len(draws),
                    donors=len(groups),
                    specimens=len(y),
                    attempted=2000,
                )
            )
    table = out / "paired_development.csv"
    pd.DataFrame(rows).to_csv(table, index=False)
    record = dict(
        experiment="PAIR-PM-01",
        scope="same-cohort conditional paired donor bootstrap on repeated-mean predictions",
        revision=subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        inputs={p.name: file_sha256(p) for p in [pred, meta]},
        output_sha256=file_sha256(table),
        seed=44076,
    )
    (out / "execution.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    main(parser.parse_args().output)
