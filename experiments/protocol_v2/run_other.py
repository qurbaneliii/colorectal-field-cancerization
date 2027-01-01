"""Protocol v2: procurement (H2), robustness (F3), bias and classifier (F6) analyses. Locked until the protocol is frozen.

Usage: python experiments/protocol_v2/run_other.py CACHE_DIR
Run run.py first. CACHE_DIR also needs the files of experiments/phase_iv/download.py, GSE37175_series_matrix.txt.gz and GPL6947.annot.gz.
"""
from __future__ import annotations

import csv
import gzip
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import secondary
import yaml
from h1 import core
from run import HERE, OUTPUT, ROOT, check_environment, check_freeze, probe_genes, record_opening, sha256
from scipy import stats
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

TITLE = r"Normal colon tissue patient (?P<person>\S+) (?P<time>T[0-3]) "


# ---- H2 ----
def field_statistics() -> pd.DataFrame:
    """Stored adjacent-versus-healthy results of GSE44076, one row per Entrez gene."""
    table = pd.read_csv(ROOT / "results/tables/supplementary_full_raw_cel_de_results.csv", dtype={"entrez_id": str})
    table = table[table["mapping_status"].eq("mapped_unique") & table["contrast"].eq("adjacent_vs_healthy")
                  & table["model"].eq("U0_unadjusted") & table["entrez_id"].notna()]
    return table.assign(entrez_id=table["entrez_id"].str.replace(r"\.0$", "", regex=True)).drop_duplicates("entrez_id").set_index("entrez_id")


def delay_profile(cache: Path, universe: pd.Index) -> tuple[pd.Series, pd.Series]:
    """GSE37175 normal mucosa: last minus first time after resection, one value per patient. Returns mean change and moderated t."""
    path = cache / "GSE37175_series_matrix.txt.gz"
    header = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(("!Sample_title", "!Sample_geo_accession")):
                row = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                header[row[0]] = row[1:]
    titles = pd.Series(header["!Sample_title"], index=header["!Sample_geo_accession"]).str.extract(TITLE).dropna()
    values = core.collapse(core.series_matrix(path)[titles.index], core.annotation_entrez(cache / "GPL6947.annot.gz"), universe)
    means = values.T.groupby([titles["person"], titles["time"]]).mean()
    change = (means.xs("T3", level="time") - means.xs("T0", level="time")).dropna().T
    return change.mean(axis=1), pd.Series(core.moderated_t(change.to_numpy()), index=change.index)


def top_genes(statistic: pd.Series, per_side: int) -> pd.Series:
    ordered = statistic.sort_values(kind="stable")
    return pd.concat([pd.Series(1, index=ordered.index[-per_side:]), pd.Series(-1, index=ordered.index[:per_side])])


def procurement(field: pd.DataFrame, sets: dict[str, pd.Series], residuals: pd.DataFrame, config: dict) -> pd.DataFrame:
    """The reported P widens the random distribution by the correlation between the genes of the set."""
    rule, rows = config["enrichment"], []
    for name, direction in sets.items():
        result = secondary.enrichment(field["moderated_statistic"], field["average_expression"], direction, rule["random_sets"],
                                      rule["neighbors"], config["seed"])
        inflation = max(1.0, secondary.correlation_inflation(residuals, direction[direction.index.isin(field.index)]))
        score = (result["mean_signed_statistic"] - result["random_mean"]) / (result["random_sd"] * np.sqrt(inflation))
        rows.append({"set": name, **result, "correlation_inflation": inflation, "p_adjusted": float(stats.norm.sf(score))})
    return pd.DataFrame(rows)


def group_residuals(cache: Path, universe: pd.Index) -> pd.DataFrame:
    """Healthy and adjacent arrays of GSE44076 after removing each group's mean, for the correlation between genes."""
    metadata = pd.read_csv(ROOT / "data/metadata/gse44076_samples.csv", dtype=str).set_index("geo_accession")["tissue_class"]
    metadata = metadata[metadata.isin(["healthy", "adjacent_normal"])]
    values = core.collapse(core.series_matrix(cache / "GSE44076_series_matrix.txt.gz")[metadata.index], probe_genes(), universe)
    return values - values.T.groupby(metadata.to_numpy()).transform("mean").T


# ---- F3: published marker adjustment ----
def marker_robustness(data, config: dict) -> pd.DataFrame:
    """GSE97689 and GSE90627: leave one patient, one marker or one crypt fraction out. `data` is the Phase IV loader."""
    from posthoc import DISTAL_GENES
    from run_analysis import build_signatures, donor_table, paired_differences

    lookup = data.reference.reset_index().drop_duplicates("gene_symbol").set_index("gene_symbol")["entrez_id"]
    signature = build_signatures(data.reference, config["phase_iv"])["tumor_direction"][0]
    parts, pooled = [], {}
    for name in ("near_vs_far_crypts", "near_vs_far_rectum"):
        spec = config["phase_iv"]["comparisons"][name]
        ranks = core.percentile(data.expression(spec["accession"]))
        table = donor_table(*data.groups(spec))
        score = core.signed_score(ranks, signature)[0]
        markers = [g for g in DISTAL_GENES if g in lookup.index and lookup[g] in ranks.index]
        by_gene = pd.DataFrame({g: paired_differences(ranks.loc[lookup[g]], table) for g in markers})
        shift = paired_differences(score, table)
        marker = by_gene.mean(axis=1)[shift.index]
        pooled[name] = (shift, marker)
        rows = [secondary.robustness(shift, marker, config["reliability"], config["seed"], config["draws"])]
        rows += [pd.DataFrame([{"analysis": f"without marker {g}", **secondary.adjusted_shift(
            shift.to_numpy(), by_gene.drop(columns=g).mean(axis=1)[shift.index].to_numpy())}]) for g in markers]
        if name == "near_vs_far_crypts":
            for fraction in ("top", "bottom"):
                part = table[table["fraction"].eq(fraction)]
                y = paired_differences(score, part)
                x = pd.DataFrame({g: paired_differences(ranks.loc[lookup[g]], part) for g in markers}).mean(axis=1)[y.index]
                rows.append(pd.DataFrame([{"analysis": f"crypt {fraction} only", "unadjusted": y.mean(),
                                           **secondary.adjusted_shift(y.to_numpy(), x.to_numpy())}]))
        parts.append(pd.concat(rows, ignore_index=True).assign(comparison=name))
    both = secondary.common_slope(pooled).rename(columns={"term": "analysis", "estimate": "adjusted"})
    return pd.concat([*parts, both.assign(comparison="both cohorts")], ignore_index=True)


# ---- F6: classifier ----
def classifier_check(blocks: dict[str, np.ndarray], labels: np.ndarray, config: dict, repeats: int, permutations: int) -> dict:
    """Repeat the choice among the candidate models in every permuted data set and count fits that did not converge."""
    from run_analysis import choose_c, make_model

    rule, failures = config["phase_iv"]["classifier"], {"fits": 0, "not_converged": 0}

    def auc_of(kind: str, x: np.ndarray, y: np.ndarray) -> float:
        found = []
        for repeat in range(repeats):
            decision = np.empty(len(y))
            for train, test in StratifiedKFold(rule["outer_folds"], shuffle=True, random_state=config["seed"] + repeat).split(x, y):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always", ConvergenceWarning)
                    model = make_model(kind, choose_c(kind, x[train], y[train], config["phase_iv"]), config["phase_iv"]).fit(x[train], y[train])
                failures["fits"] += 1
                failures["not_converged"] += any(issubclass(w.category, ConvergenceWarning) for w in caught)
                decision[test] = model.decision_function(x[test])
            found.append(roc_auc_score(y, decision))
        return float(np.mean(found))

    return secondary.selection_permutation(blocks, labels, auc_of, permutations, config["seed"]) | failures


def settings() -> dict:
    config = yaml.safe_load((HERE / "config.yaml").read_text(encoding="utf-8"))
    config["phase_iv"] = yaml.safe_load((ROOT / "experiments/phase_iv/config.yaml").read_text(encoding="utf-8"))
    return config


def analyze(cache: Path, data, field: pd.DataFrame, h1_tests: dict[str, float], config: dict) -> dict[str, pd.DataFrame]:
    from run_analysis import donor_table, hallmark_scores

    lookup = field.reset_index().drop_duplicates("gene_symbol").set_index("gene_symbol")["entrez_id"]
    change, statistic = delay_profile(cache, field.index)
    rule = config["enrichment"]
    resection = pd.Series({lookup[g]: s for s, names in ((1, rule["resection_up"]), (-1, rule["resection_down"])) for g in names})
    sets = {"delay after resection (GSE37175)": top_genes(statistic, rule["delay_genes_per_side"]),
            "resection against biopsy (PMC4294341)": resection}
    enriched = procurement(field, sets, group_residuals(cache, field.index), config)
    frames = {role: donor_table(*data.groups(config["phase_iv"]["comparisons"][config["phase_iv"]["classifier"][role]])).sort_values("donor")
              for role in ("train", "test")}
    genes = data.expression("GSE76987").index.intersection(data.expression("GSE315715").index)
    ranks = core.percentile(data.expression("GSE76987")[frames["train"].index].loc[genes])
    hallmark = hallmark_scores(ranks, genes).to_numpy()
    blocks = {kind: hallmark if kind == "ridge_hallmark" else ranks.T.to_numpy() for kind in config["phase_iv"]["classifier"]["candidates"]}
    result = classifier_check(blocks, frames["train"]["label"].to_numpy(), config, **config["classifier"])
    tests = h1_tests | enriched.set_index("set")["p_adjusted"].to_dict() | {"classifier with the choice of the model": result["p"]}
    return {"h2_enrichment": enriched, "bias_delay_units": pd.DataFrame([secondary.procurement_units(field["log2_fold_change"], change)]),
            "marker_adjustment_robustness": marker_robustness(data, config), "classifier_selection_permutation": pd.DataFrame([result]),
            "secondary_family": secondary.holm_family(tests, config["secondary_family"])}


def main(cache: Path) -> None:
    check_environment(("openpyxl",))             # reads the two workbooks of GSE76987
    check_freeze(cache)
    from run_analysis import Data

    written = OUTPUT / "h1_secondary_tests.csv"           # by run.py, after the freeze; its hash is in OPENED.json
    if json.loads(record_opening().read_text(encoding="utf-8"))["h1_tables"]["h1_secondary_tests"] != sha256(written):
        raise SystemExit("h1_secondary_tests.csv is not the table that run.py wrote.")
    h1_tests = pd.read_csv(written).set_index("test")["p"].to_dict()
    for name, table in analyze(cache, Data(cache, False), field_statistics(), h1_tests, settings()).items():
        table.to_csv(OUTPUT / f"{name}.csv", index=False)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(Path(sys.argv[1]))
