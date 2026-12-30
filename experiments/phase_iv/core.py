"""Shared Phase IV code: acquisition gate, gene mapping, rank scores and donor-level inference."""
from __future__ import annotations

import gzip
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, t as student_t

ROOT = Path(__file__).resolve().parents[2]
UNVERIFIED = "unverified"
MIN_DONORS = 4
MIN_COVERAGE = 0.8


# ---- Metadata gate: runs on the sample manifest only, never on expression values ----
def acquisition_gate(cases: pd.DataFrame, controls: pd.DataFrame, paired: bool) -> dict:
    """Decide whether a comparison can be read as disease rather than collection method."""
    everything = pd.concat([cases, controls])
    methods = {name: set(part["procurement"]) for name, part in
               (("cases", cases), ("controls", controls))}
    donors = {name: set(part["donor"]) for name, part in
              (("cases", cases), ("controls", controls))}
    status, reason = "ELIGIBLE", "same recorded collection method in both groups"
    if everything["accession"].nunique() != 1:
        status, reason = "INELIGIBLE", "cases and controls come from different studies"
    elif paired and donors["cases"] != donors["controls"]:
        status, reason = "INELIGIBLE", "paired comparison with incomplete pairs"
    elif paired and methods["cases"] == methods["controls"] == {UNVERIFIED}:
        status = "PAIRED_UNVERIFIED"
        reason = "both sites come from the same patient, but the method is not stated"
    elif UNVERIFIED in methods["cases"] | methods["controls"]:
        status, reason = "BLOCKED", "collection method is not recorded per sample"
    elif not methods["cases"] & methods["controls"]:
        status, reason = "ALIASED", "collection method separates the two groups completely"
    elif methods["cases"] != methods["controls"] or len(methods["cases"]) > 1:
        status, reason = "INELIGIBLE", "collection methods are mixed within the comparison"
    elif not paired and donors["cases"] & donors["controls"]:
        status, reason = "INELIGIBLE", "the same donor appears in both groups"
    elif min(map(len, donors.values())) < MIN_DONORS:
        status, reason = "INELIGIBLE", f"fewer than {MIN_DONORS} donors in a group"
    return {
        "status": status, "reason": reason, "case_donors": len(donors["cases"]),
        "control_donors": len(donors["controls"]),
        "case_method": ";".join(sorted(methods["cases"])),
        "control_method": ";".join(sorted(methods["controls"])),
    }


# ---- Gene mapping ----
def reference_genes() -> pd.DataFrame:
    """Entrez-indexed GSE44076 genes with both locked directions."""
    table = pd.read_csv(
        ROOT / "results/tables/supplementary_full_raw_cel_de_results.csv", dtype={"entrez_id": str}
    )
    table = table[table["mapping_status"].eq("mapped_unique") & table["entrez_id"].notna()]
    table["entrez_id"] = table["entrez_id"].str.replace(r"\.0$", "", regex=True)
    field = table[
        table["contrast"].eq("adjacent_vs_healthy") & table["model"].eq("U0_unadjusted")
    ].drop_duplicates("entrez_id").set_index("entrez_id")
    tumor = table[table["contrast"].eq("tumor_vs_adjacent")]
    tumor = tumor.drop_duplicates("entrez_id").set_index("entrez_id")
    out = field[["gene_symbol"]].copy()
    out["field_t"], out["field_log2fc"] = field["moderated_statistic"], field["log2_fold_change"]
    out["tumor_t"] = tumor["moderated_statistic"]
    out["tumor_log2fc"], out["tumor_fdr"] = tumor["log2_fold_change"], tumor["adjusted_p_value"]
    return out.dropna()


def collapse(values: pd.DataFrame, entrez: pd.Series, universe: pd.Index) -> pd.DataFrame:
    """One row per Entrez ID: the row with the highest mean over all samples, without labels."""
    entrez = entrez.reindex(values.index).fillna("").astype(str)
    keep = entrez.isin(universe) & values.notna().all(axis=1).to_numpy()
    values, entrez = values[keep.to_numpy()], entrez[keep.to_numpy()]
    order = values.mean(axis=1).to_numpy().argsort(kind="stable")[::-1]
    values = values.iloc[order].set_axis(entrez.iloc[order].to_numpy(), axis=0)
    return values[~values.index.duplicated()].sort_index()


def annotation_entrez(path: Path) -> pd.Series:
    """GEO platform annotation as probe -> Entrez ID. Probes with several genes are dropped."""
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        header = next(i for i, line in enumerate(handle) if line.startswith("ID\t"))
    table = pd.read_csv(
        path, sep="\t", skiprows=header, dtype=str, keep_default_na=False, quoting=3,
        usecols=["ID", "Gene ID"],
    )
    table = table[table["Gene ID"].str.fullmatch(r"\d+")]
    return table.set_index("ID")["Gene ID"]


def platform_table_entrez(path: Path) -> pd.Series:
    """Full GEO platform record (GPL17077) as probe -> Entrez ID."""
    with open(path, encoding="utf-8", errors="replace") as handle:
        header = next(i for i, line in enumerate(handle) if line.startswith("ID\tSPOT_ID"))
    table = pd.read_csv(
        path, sep="\t", skiprows=header, dtype=str, keep_default_na=False, quoting=3,
        usecols=["ID", "LOCUSLINK_ID"],
    )
    table = table[table["LOCUSLINK_ID"].str.fullmatch(r"\d+")]
    return table.set_index("ID")["LOCUSLINK_ID"]


def ensembl_entrez(path: Path) -> pd.Series:
    """NCBI gene_info as Ensembl gene -> Entrez ID. Ensembl IDs with several genes are dropped."""
    table = pd.read_csv(path, sep="\t", dtype=str, usecols=["GeneID", "dbXrefs"])
    table["ensembl"] = table["dbXrefs"].str.findall(r"Ensembl:(ENSG\d+)")
    table = table.explode("ensembl").dropna(subset=["ensembl"])
    table = table[~table["ensembl"].duplicated(keep=False)]
    return table.set_index("ensembl")["GeneID"]


# ---- Readers ----
def series_matrix(path: Path) -> pd.DataFrame:
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as handle:
        start = next(i for i, line in enumerate(handle) if line.startswith('"ID_REF"'))
    table = pd.read_csv(path, sep="\t", skiprows=start, index_col=0, low_memory=False)
    table = table[~table.index.astype(str).str.startswith("!")]
    table.index = table.index.astype(str)
    table = table.apply(pd.to_numeric, errors="coerce")
    if table.max(axis=None) > 100:
        table = np.log2(table.clip(lower=0) + 1)
    return table


def rsem_tar(path: Path, columns: list[str]) -> pd.DataFrame:
    """log2(TPM + 1) from RSEM gene tables, indexed by Ensembl ID without version."""
    data = {}
    with tarfile.open(path) as archive:
        for column in columns:
            member = archive.extractfile(f"{column}.genes.results.gz")
            table = pd.read_csv(gzip.open(member), sep="\t", usecols=["gene_id", "TPM"])
            gene = table["gene_id"].str.extract(r"^(ENSG\d+)", expand=False)
            data[column] = table["TPM"].groupby(gene.to_numpy()).sum()
    return np.log2(pd.DataFrame(data) + 1)


def workbook(path: Path) -> pd.DataFrame:
    """log2(FPKM + 1) from a GSE76987 workbook, indexed by Ensembl ID."""
    table = pd.read_excel(path)
    table = table.set_index(table.columns[0])
    table = table[[c for c in table.columns if str(c).startswith("FPKM ")]]
    table.columns = table.columns.str.removeprefix("FPKM ")
    return np.log2(table.apply(pd.to_numeric, errors="coerce") + 1)


# ---- Per-sample scores: only ranks inside one sample are used ----
def percentile(expression: pd.DataFrame) -> pd.DataFrame:
    return expression.rank(pct=True)


def signed_score(ranks: pd.DataFrame, signature: pd.Series) -> tuple[pd.Series, dict]:
    """Mean percentile, reversed for genes expected to fall. Missing genes are left out."""
    present = [gene for gene in signature.index if gene in ranks.index]
    sign = signature[present]
    values = ranks.loc[present]
    score = values.where(sign > 0, 1 - values).mean()
    coverage = {
        "genes": len(signature), "measured": len(present),
        "coverage": len(present) / len(signature),
        "coverage_ok": len(present) >= MIN_COVERAGE * len(signature),
    }
    return score, coverage


# ---- Donor-level inference ----
def auc(score: np.ndarray, label: np.ndarray) -> float:
    positives = label.sum()
    ranks = rankdata(score)[label == 1].sum()
    return float((ranks - positives * (positives + 1) / 2) / (positives * (len(label) - positives)))


def bootstrap_auc(case: np.ndarray, control: np.ndarray, rng: np.random.Generator,
                  draws: int) -> np.ndarray:
    """AUC in each of `draws` resamples, with cases and controls resampled separately."""
    values = np.column_stack([
        case[rng.integers(0, len(case), (draws, len(case)))],
        control[rng.integers(0, len(control), (draws, len(control)))],
    ])
    ranks = rankdata(values, axis=1)[:, : len(case)].sum(axis=1)
    return (ranks - len(case) * (len(case) + 1) / 2) / (len(case) * len(control))


def auc_test(score: np.ndarray, label: np.ndarray, seed: int, draws: int) -> dict:
    """AUC with a class-stratified donor bootstrap and a two-sided label permutation test."""
    rng = np.random.default_rng(seed)
    observed = auc(score, label)
    cases, controls = np.where(label == 1)[0], np.where(label == 0)[0]
    boot = bootstrap_auc(score[cases], score[controls], rng, draws)
    ranks = rankdata(score)
    order = rng.random((draws, len(score))).argsort(axis=1)[:, : len(cases)]
    offset = len(cases) * (len(cases) + 1) / 2
    null = (ranks[order].sum(axis=1) - offset) / (len(cases) * len(controls))
    extreme = np.abs(null - 0.5) >= abs(observed - 0.5) - 1e-12
    low, high = np.quantile(boot, [0.025, 0.975])
    return {
        "n_case": len(cases), "n_control": len(controls), "auc": observed, "ci_low": float(low),
        "ci_high": float(high), "p_two_sided": float((1 + extreme.sum()) / (draws + 1)),
    }


def stratified_auc_test(parts: list[tuple[np.ndarray, np.ndarray]], seed: int, draws: int) -> dict:
    """Pair-weighted AUC over studies; cases are only ever compared with their own controls."""
    rng = np.random.default_rng(seed)
    weight = np.array([y.sum() * (1 - y).sum() for _, y in parts], float)
    weight /= weight.sum()

    def combined(labels: list[np.ndarray]) -> float:
        scores = [s for s, _ in parts]
        return float(sum(w * auc(s, y) for w, s, y in zip(weight, scores, labels, strict=True)))

    observed = combined([y for _, y in parts])
    null = np.array([combined([rng.permutation(y) for _, y in parts]) for _ in range(draws)])
    boot = weight @ np.stack([bootstrap_auc(s[y == 1], s[y == 0], rng, draws) for s, y in parts])
    low, high = np.quantile(boot, [0.025, 0.975])
    extreme = np.abs(null - 0.5) >= abs(observed - 0.5) - 1e-12
    return {
        "n_case": int(sum(y.sum() for _, y in parts)),
        "n_control": int(sum((1 - y).sum() for _, y in parts)), "auc": observed,
        "ci_low": float(low), "ci_high": float(high),
        "p_two_sided": float((1 + extreme.sum()) / (draws + 1)),
    }


def paired_test(difference: np.ndarray, seed: int, draws: int) -> dict:
    """One value per patient: patient bootstrap and a two-sided sign-flip test."""
    rng = np.random.default_rng(seed)
    n, observed = len(difference), difference.mean()
    boot = difference[rng.integers(0, n, (draws, n))].mean(axis=1)
    flips = rng.choice([-1.0, 1.0], (draws, n)) @ difference / n
    extreme = np.abs(flips) >= abs(observed) - 1e-15
    low, high = np.quantile(boot, [0.025, 0.975])
    return {
        "n_pairs": n, "mean_difference": float(observed), "ci_low": float(low),
        "ci_high": float(high), "effect_dz": float(observed / difference.std(ddof=1)),
        "fraction_positive": float((difference > 0).mean()),
        "p_two_sided": float((1 + extreme.sum()) / (draws + 1)),
    }


def random_signatures(ranks: pd.DataFrame, direction: pd.Series, size: int, count: int,
                      seed: int) -> np.ndarray:
    """Scores (signature x sample) of random gene sets that carry their own locked direction."""
    rng = np.random.default_rng(seed)
    sign = np.sign(direction.reindex(ranks.index)).to_numpy()
    values = ranks.to_numpy()
    signed = np.where(sign[:, None] > 0, values, 1 - values)
    return np.stack([
        signed[rng.choice(len(signed), size, replace=False)].mean(axis=0) for _ in range(count)
    ])


def moderated_t(matrix: np.ndarray, label: np.ndarray | None = None) -> np.ndarray:
    """Gene-wise t with the median standard error added to steady small variances.

    With `label`, a two-group comparison; without it, `matrix` holds one difference per patient.
    """
    if label is None:
        effect = matrix.mean(axis=1)
        error = matrix.std(axis=1, ddof=1) / np.sqrt(matrix.shape[1])
    else:
        case, control = matrix[:, label == 1], matrix[:, label == 0]
        effect = case.mean(axis=1) - control.mean(axis=1)
        pooled = (
            case.var(axis=1, ddof=1) * (case.shape[1] - 1)
            + control.var(axis=1, ddof=1) * (control.shape[1] - 1)
        ) / (matrix.shape[1] - 2)
        error = np.sqrt(pooled * (1 / case.shape[1] + 1 / control.shape[1]))
    return effect / (error + np.median(error))


def least_squares(outcome: np.ndarray, design: np.ndarray) -> pd.DataFrame:
    """Ordinary least squares: estimate, 95% interval and two-sided P for every column."""
    coefficient, _, rank, _ = np.linalg.lstsq(design, outcome, rcond=None)
    if rank < design.shape[1]:
        raise ValueError("The design matrix is rank deficient")
    freedom = len(outcome) - rank
    residual = outcome - design @ coefficient
    covariance = np.linalg.inv(design.T @ design) * (residual @ residual) / freedom
    error = np.sqrt(np.diag(covariance))
    margin = student_t.ppf(0.975, freedom) * error
    return pd.DataFrame({
        "estimate": coefficient, "ci_low": coefficient - margin, "ci_high": coefficient + margin,
        "p": 2 * student_t.sf(np.abs(coefficient / error), freedom),
    })


def spearman(a: np.ndarray, b: np.ndarray) -> float:
    return float(np.corrcoef(rankdata(a), rankdata(b))[0, 1])


def holm(p_values: list[float]) -> list[float]:
    order = np.argsort(p_values)
    adjusted, running = np.empty(len(p_values)), 0.0
    for position, index in enumerate(order):
        running = max(running, min(1.0, p_values[index] * (len(p_values) - position)))
        adjusted[index] = running
    return adjusted.tolist()


def benjamini_hochberg(p_values: np.ndarray) -> np.ndarray:
    p_values = np.asarray(p_values, float)
    order = np.argsort(p_values)
    ranked = p_values[order] * len(p_values) / np.arange(1, len(p_values) + 1)
    adjusted = np.empty(len(p_values))
    adjusted[order] = np.minimum(np.minimum.accumulate(ranked[::-1])[::-1], 1)
    return adjusted
