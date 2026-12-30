"""Independent normal-colon handling and within-case spatial sensitivities."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr, ttest_1samp, wilcoxon
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from experiments.development_pm.run import META, load_pm  # noqa: E402
from src.data.expression import (  # noqa: E402
    aggregate_probe_expression,
    fetch_platform_mapping,
    read_geo_series_matrix,
)
from src.data.provenance import file_sha256  # noqa: E402

PLAN = ROOT / "reports/task_b_forensics/STATISTICAL_ANALYSIS_PLAN.md"
PANEL = ROOT / "results/tables/task_b_final_signature.csv"
SIGNS = ROOT / "results/tables/supplementary_full_raw_cel_de_results.csv"
OOF = ROOT / "results/NEST-CAL-B-02/donor_means.csv"
HANDLING = re.compile(
    r"Normal colon tissue patient (?P<donor>\S+) (?P<time>T[0-3]) (?P<rep>[A-Z]) CL\d+"
)
SPATIAL = re.compile(r"AdjacentN_(?P<site>ProximalEnd|5cm|1cm)_patient(?P<donor>\d+)")


def geo_titles(path):
    fields = {}
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("!series_matrix_table_begin"):
                break
            key = line.split("\t", 1)[0]
            if key in {"!Sample_title", "!Sample_geo_accession"}:
                fields[key] = next(csv.reader([line], delimiter="\t"))[1:]
    titles = pd.Series(fields["!Sample_title"], index=fields["!Sample_geo_accession"])
    if not titles.index.is_unique:
        raise ValueError("Duplicate GEO sample identifiers")
    return titles


def gene_expression(matrix, annotation, symbol, entrez):
    with TemporaryDirectory() as tmp:
        mapping = fetch_platform_mapping(
            annotation.resolve().as_uri(), "ID", symbol, entrez, Path(tmp) / "mapping.csv"
        )
    return aggregate_probe_expression(read_geo_series_matrix(matrix), mapping).T


def run_handling(cache, matrix, annotation, out):
    expression = gene_expression(matrix, annotation, "Gene symbol", "Gene ID")
    titles = geo_titles(matrix).loc[expression.index]
    identities = titles.str.extract(HANDLING)
    if identities.isna().any().any() or identities.duplicated().any():
        raise ValueError("Unresolved normal-colon donor, time or replicate")
    samples, genes, low, high, _ = load_pm(cache)
    target = pd.DataFrame((low + high) / 2, index=samples, columns=genes)
    common = sorted(set(expression.columns) & set(genes))
    donor_time = (
        expression[common]
        .rank(axis=1, pct=True)
        .groupby([identities.donor, identities.time])
        .mean()
    )
    delta = (donor_time.xs("T3", level="time") - donor_time.xs("T0", level="time")).dropna()
    effect = ttest_1samp(delta, 0, axis=0)
    ranked = pd.DataFrame(
        dict(
            gene=common,
            mean_difference=delta.mean().to_numpy(),
            t=effect.statistic,
            p=effect.pvalue,
        )
    ).dropna()
    ranked["abs_t"] = ranked.t.abs()
    signature = ranked.sort_values(["abs_t", "gene"], ascending=[False, True]).head(20)
    sign = np.sign(signature.mean_difference.to_numpy())
    score = target[common].rank(axis=1, pct=True)[signature.gene].to_numpy() @ sign / len(sign)
    scores = pd.Series(score, index=samples, name="handling_score")
    # Outcome and archival model probability are only consulted after target scores exist.
    metadata = pd.read_csv(META).set_index("geo_accession")
    cohort = metadata.query("tissue_class in ['healthy','adjacent_normal']").copy()
    cohort["handling_score"] = scores.loc[cohort.index]
    case = cohort.tissue_class.eq("adjacent_normal")
    oof = (
        pd.read_csv(OOF)
        .query("method == 'native_0.5'")
        .set_index("sample_id")
        .loc[cohort.index, "score"]
    )
    stat = mannwhitneyu(cohort.loc[case, "handling_score"], cohort.loc[~case, "handling_score"])
    rows = [
        dict(
            contrast="CRC-associated minus healthy",
            task_b_donors=len(cohort),
            reference_paired_donors=len(delta),
            common_genes=len(common),
            score_auc=roc_auc_score(case, cohort.handling_score),
            case_median=cohort.loc[case, "handling_score"].median(),
            control_median=cohort.loc[~case, "handling_score"].median(),
            p_rank_sum=stat.pvalue,
            spearman_oof=spearmanr(oof, cohort.handling_score).statistic,
        )
    ]
    for label in ["healthy", "adjacent_normal"]:
        mask = cohort.tissue_class.eq(label)
        rows.append(
            dict(
                contrast=label,
                task_b_donors=int(mask.sum()),
                spearman_oof=spearmanr(oof[mask], cohort.loc[mask, "handling_score"]).statistic,
            )
        )
    out.mkdir(parents=True, exist_ok=False)
    signature.to_csv(out / "handling_signature.csv", index=False)
    pd.DataFrame(rows).to_csv(out / "handling_association.csv", index=False)
    cohort[["tissue_class", "handling_score"]].rename_axis("sample_id").to_csv(
        out / "handling_scores.csv"
    )
    seal(out, "HANDLE-B-02", [matrix, annotation, cache / "index.json", META, OOF])
    print(pd.DataFrame(rows).to_string(index=False))


def run_spatial(matrix, annotation, out):
    expression = gene_expression(matrix, annotation, "GENE_SYMBOL", "LOCUSLINK_ID")
    titles = geo_titles(matrix).loc[expression.index]
    ids = titles.str.extract(SPATIAL).dropna()
    if ids.duplicated().any() or len(ids) != 96 or ids.donor.nunique() != 32:
        raise ValueError("Unexpected spatial cohort, donor count or duplicate site")
    panel = pd.read_csv(PANEL).gene_symbol.tolist()
    prior = (
        pd.read_csv(SIGNS, usecols=["gene_symbol", "model", "comparison", "log2_fold_change"])
        .query("model == 'U1_age_sex_adjusted' and comparison == 'adjacent_vs_healthy'")
        .set_index("gene_symbol")
        .loc[panel, "log2_fold_change"]
    )
    sample_rank = expression.loc[ids.index].rank(axis=1, pct=True)
    available = [g for g in panel if g in sample_rank]
    selected = sample_rank[available].copy()
    if available == panel:
        selected["fixed_direction_score"] = (
            selected.to_numpy() @ np.sign(prior.to_numpy()) / len(panel)
        )
    else:
        selected["covered_gene_direction_score"] = (
            selected.to_numpy() @ np.sign(prior.loc[available].to_numpy()) / len(available)
        )
    scores = ids.join(selected)
    rows = []
    for endpoint in selected.columns:
        wide = scores.pivot(index="donor", columns="site", values=endpoint).dropna()
        delta = wide.ProximalEnd - wide["1cm"]
        _, p = wilcoxon(delta)
        rng = np.random.default_rng(44076)
        ci = np.quantile(
            np.mean(rng.choice(delta.to_numpy(), size=(2000, len(delta)), replace=True), axis=1),
            [0.025, 0.975],
        )
        rows.append(
            dict(
                gene_or_score=endpoint,
                n_paired=len(delta),
                mean_difference=delta.mean(),
                ci_lower=ci[0],
                ci_upper=ci[1],
                p=p,
                proximal_median=wide.ProximalEnd.median(),
                one_cm_median=wide["1cm"].median(),
                five_cm_median=wide["5cm"].median(),
            )
        )
    findings = pd.DataFrame(rows)
    findings["p_holm"] = multipletests(findings.p, method="holm")[1]
    coverage = pd.DataFrame(dict(gene=panel, measured=[g in available for g in panel]))
    out.mkdir(parents=True, exist_ok=False)
    coverage.to_csv(out / "panel_coverage.csv", index=False)
    findings.to_csv(out / "spatial_contrasts.csv", index=False)
    seal(out, "SPATIAL-B-02", [matrix, annotation, PANEL, SIGNS])
    print(findings.to_string(index=False))


def seal(out, experiment, sources):
    manifest = dict(
        experiment=experiment,
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
        input_sha256={p.name: file_sha256(p) for p in [PLAN, *sources]},
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))},
    )
    (out / "run.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["handling", "spatial"])
    for name in ["matrix", "annotation", "output"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--cache", type=Path)
    a = parser.parse_args()
    if a.mode == "handling":
        if a.cache is None:
            parser.error("Handling transfer requires verified development PM cache")
        run_handling(a.cache, a.matrix, a.annotation, a.output)
    else:
        run_spatial(a.matrix, a.annotation, a.output)
