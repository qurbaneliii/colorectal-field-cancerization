"""Expected precision of a healthy-segment difference in the tumor-direction score (H1).

Uses sample sizes from public records and the spread of paired differences that this study has already published.
It opens no expression value. The spread in the candidate datasets is an assumption, so three values are used.

    python scripts/expected_precision.py            write results/search_2027/expected_precision.csv
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results/search_2027/expected_precision.csv"
SHIFT = 0.03  # observed near-minus-far shift, rounded (0.033 in GSE97689, 0.035 in GSE90627)

# contrast, dataset, pairs, (people in group 1, people in group 2) when one site was taken from each person
DESIGNS = [
    ("sigmoid vs rectum", "GSE66407", 14, None),
    ("sigmoid vs rectum", "SRP068609, epithelium", 17, None),
    ("sigmoid vs rectum", "GSE66407 and SRP068609 together", 31, None),
    ("sigmoid vs rectum", "GSE9254", None, (4, 7)),
    ("left colon vs rectum", "GSE319878", 57, None),
    ("left colon vs rectum", "GSE48634, all three sites", 12, None),
    ("right colon or cecum vs rectum", "GSE193677", 91, None),
    ("right colon or cecum vs rectum", "GSE105074", 13, None),
    ("right colon or cecum vs rectum", "E-MTAB-9658", 9, None),
    ("right vs left colon", "GSE319878", 57, None),
    ("right vs left colon", "GSE139179, ascending vs sigmoid", 17, None),
    ("right vs left colon", "GSE11223, ascending vs sigmoid", 13, None),
    ("right vs left colon", "GSE76987", 10, None),
    ("right vs left colon", "GSE44076 healthy donors", None, (27, 23)),
]


def published_spreads() -> dict[str, float]:
    """Standard deviation of paired differences = mean difference / standardized difference, both already reported."""
    position = pd.read_csv(ROOT / "results/phase_iv/posthoc/bowel_position.csv")
    steps = pd.read_csv(ROOT / "results/phase_iv/posthoc/distance_steps.csv")
    main = pd.read_csv(ROOT / "results/phase_iv/comparison_results.csv")
    rows = {
        "low": position[position["accession"].eq("GSE76987") & position["signature"].eq("tumor_direction")],
        "middle": steps[steps["step"].eq("n1 minus n5") & steps["signature"].eq("tumor_direction")],
        "high": main[main["comparison"].eq("near_vs_far_rectum") & main["signature"].eq("tumor_direction")],
    }
    return {name: abs(float(row["mean_difference"].iloc[0]) / float(row["effect_dz"].iloc[0])) for name, row in rows.items()}


def half_width(spread: float, pairs: int | None, groups: tuple[int, int] | None) -> tuple[float, int, float]:
    """Return the standard error, degrees of freedom and half-width of the 95% interval."""
    scale = np.sqrt(1 / pairs) if pairs else np.sqrt(1 / groups[0] + 1 / groups[1])
    freedom = pairs - 1 if pairs else sum(groups) - 2
    return spread * scale, freedom, float(stats.t.ppf(0.975, freedom) * spread * scale)


def detectable(error: float, freedom: int, power: float = 0.8) -> float:
    """Smallest true difference found with the given power by a two-sided t test at 0.05."""
    limit = stats.t.ppf(0.975, freedom)

    def gap(effect: float) -> float:
        shift = effect / error
        return stats.nct.sf(limit, freedom, shift) + stats.nct.cdf(-limit, freedom, shift) - power

    return float(optimize.brentq(gap, error, 5 * error))


def table() -> pd.DataFrame:
    spreads, rows = published_spreads(), []
    for contrast, dataset, pairs, groups in DESIGNS:
        row = {"contrast": contrast, "dataset": dataset, "design": "paired" if pairs else "one site per person",
               "n": str(pairs) if pairs else f"{groups[0]} + {groups[1]}"}
        wide = []
        for name, spread in spreads.items():
            error, freedom, half = half_width(spread, pairs, groups)
            row[f"half_width_{name}"] = round(half, 4)
            row[f"detectable_{name}"] = round(detectable(error, freedom), 4)
            wide.append(half < SHIFT / 2)
        # Below half of the shift, one interval cannot hold both 0 and the full shift.
        row["separates_0_from_shift"] = ("in all three cases" if all(wide) else "if the spread is low or middle" if wide[1]
                                         else "only if the spread is low" if wide[0] else "no")
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    table().to_csv(OUTPUT, index=False)
    print({name: round(value, 4) for name, value in published_spreads().items()})
    print(table().to_string(index=False))
