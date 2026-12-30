"""Phase IV analysis: locked scores in collection-matched and within-patient cohorts.

Usage:
  python experiments/phase_iv/run_analysis.py CACHE_DIR --dry-run   # values replaced by noise
  python experiments/phase_iv/run_analysis.py CACHE_DIR             # needs a valid FREEZE.json

The metadata gate runs first. No comparison is scored unless the gate allows it, except the ones
declared in advance as demonstrations of the collection-method alias.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import warnings
from pathlib import Path

import core
import numpy as np
import pandas as pd
import yaml
from joblib import Parallel, delayed
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC

ROOT = core.ROOT
HERE = Path(__file__).resolve().parent
OUTPUT = ROOT / "results/phase_iv"
PANEL = ["CLC", "DYNC1H1", "FOS", "VIP", "SNORA12"]
TRANSPORT_PANEL = ["CEMIP", "ETV4"]
ARRAY_ANNOTATION = {
    "GSE97689": "GPL6244.annot.gz", "GSE23194": "GPL570.annot.gz", "GSE20916": "GPL570.annot.gz",
    "GSE23011": "GPL6883.annot.gz", "GSE106582": "GPL10558.annot.gz",
}


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_freeze(cache: Path) -> None:
    freeze = json.loads((OUTPUT / "FREEZE.json").read_text(encoding="utf-8"))
    for name, digest in freeze["repository_files"].items():
        if sha256(ROOT / name) != digest:
            raise ValueError(f"{name} changed after the freeze")
    for name, digest in freeze["input_files"].items():
        if sha256(cache / name) != digest:
            raise ValueError(f"input {name} differs from the frozen download")


class Data:
    """Loads one cohort at a time as Entrez x sample expression, ordered like the manifest."""

    def __init__(self, cache: Path, dry_run: bool):
        self.cache, self.dry_run = cache, dry_run
        self.manifest = pd.read_csv(
            ROOT / "data/metadata/phase_iv_sample_manifest.csv", dtype=str, keep_default_na=False
        )
        self.reference = core.reference_genes()
        self.loaded: dict[str, pd.DataFrame] = {}

    def expression(self, accession: str) -> pd.DataFrame:
        if accession in self.loaded:
            return self.loaded[accession]
        samples = self.manifest[self.manifest["accession"].eq(accession)]
        columns = samples["column"].tolist()
        if accession == "GSE315715":
            values = core.rsem_tar(self.cache / "GSE315715_RAW.tar", columns)
            entrez = core.ensembl_entrez(self.cache / "Homo_sapiens.gene_info.gz")
        elif accession == "GSE76987":
            parts = [
                core.workbook(self.cache / f"GSE76987_{side}ColonProcessed.xlsx")
                for side in ("Right", "Left")
            ]
            values = parts[0].join(parts[1], how="inner", rsuffix="_left")
            entrez = core.ensembl_entrez(self.cache / "Homo_sapiens.gene_info.gz")
        else:
            values = core.series_matrix(self.cache / f"{accession}_series_matrix.txt.gz")
            entrez = (
                core.platform_table_entrez(self.cache / "GPL17077.txt")
                if accession == "GSE90627"
                else core.annotation_entrez(self.cache / ARRAY_ANNOTATION[accession])
            )
        missing = set(columns) - set(values.columns)
        if missing:
            raise ValueError(f"{accession}: no matrix column for {sorted(missing)}")
        values = values[columns].set_axis(samples["geo_accession"].to_numpy(), axis=1)
        if self.dry_run:
            seed = int(accession.removeprefix("GSE"))
            noise = np.random.default_rng(seed).normal(size=values.shape)
            values = pd.DataFrame(noise, index=values.index, columns=values.columns)
        self.loaded[accession] = core.collapse(values, entrez, self.reference.index)
        return self.loaded[accession]

    def groups(self, spec: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
        table = self.manifest[self.manifest["accession"].eq(spec["accession"])]
        if "site" in spec:
            table = table[table["site"].eq(spec["site"])]
        if "exclude_subgroup" in spec:
            table = table[table["subgroup"].ne(spec["exclude_subgroup"])]
        return table[table["group"].eq(spec["case"])], table[table["group"].eq(spec["control"])]


def build_signatures(reference: pd.DataFrame, config: dict) -> dict[str, tuple[pd.Series, str]]:
    """Name -> (signed Entrez list, reference column that gives random sets their direction)."""
    by_symbol = reference.reset_index().drop_duplicates("gene_symbol").set_index("gene_symbol")

    def from_symbols(symbols: list[str]) -> pd.Series:
        rows = by_symbol.reindex([s for s in symbols if s in by_symbol.index])
        return pd.Series(np.sign(rows["field_t"]).to_numpy(), index=rows["entrez_id"])

    tier1 = pd.read_csv(ROOT / "results/tables/final_high_confidence_field_signature.csv")
    stress = pd.read_csv(ROOT / "config/immediate_early_stress_genes.tsv", sep="\t")
    depth = pd.read_csv(ROOT / "config/sampling_depth_genes.tsv", sep="\t")
    handling = set(stress["gene_symbol"]) | set(depth["gene_symbol"])
    rule = config["signatures"]["tumor_direction"]
    strong = reference[
        reference["tumor_fdr"].lt(rule["max_fdr"])
        & reference["tumor_log2fc"].abs().ge(rule["min_abs_log2fc"])
    ]
    top = pd.concat([
        strong.nlargest(rule["per_side"], "tumor_t"), strong.nsmallest(rule["per_side"], "tumor_t")
    ])
    tumor = np.sign(top["tumor_t"])
    clean = tumor[~top["gene_symbol"].isin(handling).to_numpy()]
    return {
        "tier1_field": (from_symbols(tier1["gene_symbol"].tolist()), "field_t"),
        "tumor_direction": (tumor, "tumor_t"),
        "historical_five_gene": (from_symbols(PANEL), "field_t"),
        "stress_genes": (from_symbols(stress["gene_symbol"].tolist()), "field_t"),
        "sampling_depth_genes": (from_symbols(depth["gene_symbol"].tolist()), "field_t"),
        "tier1_without_handling": (
            from_symbols([g for g in tier1["gene_symbol"] if g not in handling]), "field_t"
        ),
        "tumor_direction_without_handling": (clean, "tumor_t"),
    }


def donor_table(cases: pd.DataFrame, controls: pd.DataFrame) -> pd.DataFrame:
    table = pd.concat([cases.assign(label=1), controls.assign(label=0)])
    return table.set_index("geo_accession")


def donor_means(values: pd.Series, table: pd.DataFrame) -> pd.DataFrame:
    """One value per donor and label, so repeated samples never count twice."""
    frame = table.assign(value=values.reindex(table.index))
    return frame.groupby(["donor", "label"], sort=True)["value"].mean().reset_index()


def paired_differences(values: pd.Series, table: pd.DataFrame) -> pd.Series:
    wide = donor_means(values, table).pivot(index="donor", columns="label", values="value")
    return (wide[1] - wide[0]).dropna()


def marker_scores(ranks: pd.DataFrame, data: Data, config: dict) -> pd.DataFrame:
    lookup = data.reference.reset_index().drop_duplicates("gene_symbol")
    lookup = lookup.set_index("gene_symbol")["entrez_id"]
    out = {}
    for name, symbols in config["markers"].items():
        genes = [lookup[s] for s in symbols if s in lookup.index and lookup[s] in ranks.index]
        out[name] = ranks.loc[genes].mean() if genes else pd.Series(np.nan, index=ranks.columns)
    return pd.DataFrame(out)


def compare(name: str, spec: dict, signature: tuple[pd.Series, str], data: Data,
            config: dict) -> tuple[dict, pd.DataFrame]:
    """One comparison and one signature: donor-level estimate, interval, null and sensitivity."""
    ranks = core.percentile(data.expression(spec["accession"]))
    table = donor_table(*data.groups(spec))
    score, coverage = core.signed_score(ranks[table.index], signature[0])
    donors = donor_means(score, table)
    seed, draws, count = config["seed"], config["draws"], config["random_signatures"]
    random = core.random_signatures(
        ranks[table.index], data.reference[signature[1]], coverage["measured"], count, seed
    )
    markers = marker_scores(ranks[table.index], data, config)[config["composition_covariates"]]
    markers = markers.dropna(axis=1, how="all")
    if spec.get("paired"):
        difference = paired_differences(score, table)
        result = core.paired_test(difference.to_numpy(), seed, draws)
        null = random[:, table["label"].eq(1)].mean(axis=1)
        null -= random[:, table["label"].eq(0)].mean(axis=1)
        result["random_p95"] = float(np.quantile(null, 0.95))
        result["fraction_random_at_or_above"] = float(np.mean(null >= difference.mean()))
        covariates = pd.DataFrame({c: paired_differences(markers[c], table) for c in markers})
        design = np.column_stack([np.ones(len(difference)), covariates.to_numpy()])
        adjusted = core.least_squares(difference.to_numpy(), design).iloc[0]
    else:
        label = donors["label"].to_numpy()
        result = core.auc_test(donors["value"].to_numpy(), label, seed, draws)
        # Columns of `means` follow `donors`: one mean per donor and label.
        keys = pd.MultiIndex.from_frame(table[["donor", "label"]])
        member = np.stack([keys == key for key in zip(donors["donor"], label, strict=True)], axis=1)
        means = random @ member / member.sum(axis=0)
        null = [core.auc(row, label) for row in means]
        result["random_p95"] = float(np.quantile(null, 0.95))
        result["fraction_random_at_or_above"] = float(np.mean(np.array(null) >= result["auc"]))
        result["average_precision"] = float(average_precision_score(label, donors["value"]))
        result["prevalence"] = float(label.mean())
        by_label = donors.groupby("label")["value"].mean()
        result["mean_difference"] = float(by_label[1] - by_label[0])
        design = np.column_stack(
            [np.ones(len(label)), label]
            + [donor_means(markers[c], table)["value"] for c in markers]
        ).astype(float)
        adjusted = core.least_squares(donors["value"].to_numpy(), design).iloc[1]
        ages = table.drop_duplicates("donor").set_index("donor")["age"]
        ages = pd.to_numeric(ages.reindex(donors["donor"]), errors="coerce").to_numpy(float)
        if np.isfinite(ages).all():
            design = np.column_stack([np.ones(len(label)), label, ages])
            by_age = core.least_squares(donors["value"].to_numpy(), design).iloc[1]
            result["age_only_auc"] = core.auc(ages, label)
            result["age_adjusted_effect"] = float(by_age["estimate"])
            result["age_adjusted_p"] = float(by_age["p"])
    result["composition_adjusted_effect"] = float(adjusted["estimate"])
    result["composition_adjusted_p"] = float(adjusted["p"])
    return {**result, **coverage}, donors.assign(comparison=name)


def gate_all(data: Data, config: dict) -> pd.DataFrame:
    rows = []
    for name, spec in config["comparisons"].items():
        gate = core.acquisition_gate(*data.groups(spec), paired=spec.get("paired", False))
        scored = gate["status"] in config["allowed_status"] or (
            spec["role"] == "aliased_demonstration" and gate["status"] == "ALIASED"
        )
        rows.append({
            "comparison": name, "accession": spec["accession"], "role": spec["role"],
            "endpoint": spec["endpoint"], **gate, "scored": scored,
        })
    return pd.DataFrame(rows)


def score_everything(data: Data, config: dict, gate: pd.DataFrame, signatures: dict) -> tuple:
    rows, donors = [], []
    for name in gate.loc[gate["scored"], "comparison"]:
        spec = config["comparisons"][name]
        for label, signature in signatures.items():
            result, table = compare(name, spec, signature, data, config)
            rows.append({"comparison": name, "role": spec["role"], "signature": label, **result})
            donors.append(table.assign(signature=label))
    for label in signatures:
        parts = []
        for name, spec in config["comparisons"].items():
            if spec.get("stratum") == "prior_crc" and gate.set_index("comparison").scored[name]:
                table = next(
                    d for d in donors
                    if d["comparison"].iat[0] == name and d["signature"].iat[0] == label
                )
                parts.append((table["value"].to_numpy(), table["label"].to_numpy()))
        if parts:
            result = core.stratified_auc_test(parts, config["seed"], config["draws"])
            rows.append({
                "comparison": "prior_crc_vs_healthy_pooled", "role": "primary",
                "signature": label, **result,
            })
    results = pd.DataFrame(rows)
    family = (
        results["role"].eq("primary")
        & results["signature"].isin(["tier1_field", "tumor_direction"])
        & ~results["comparison"].isin(
            ["prior_crc_vs_healthy_affymetrix", "prior_crc_vs_healthy_illumina"])
    )
    results["primary_family"] = family
    results.loc[family, "p_holm"] = core.holm(results.loc[family, "p_two_sided"].tolist())
    return results, pd.concat(donors, ignore_index=True)


def distance_signature(data: Data, config: dict) -> tuple[pd.Series, pd.Series]:
    """Genes that change most next to the tumour in GSE97689, averaged over crypt fractions."""
    spec = config["comparisons"]["near_vs_far_crypts"]
    difference = gene_differences(data, spec)
    t = pd.Series(core.moderated_t(difference.to_numpy()), index=difference.index)
    size = config["signatures"]["distance"]["per_side"]
    top = pd.concat([t.nlargest(size), t.nsmallest(size)])
    return np.sign(top), t


def gene_differences(data: Data, spec: dict) -> pd.DataFrame:
    expression = data.expression(spec["accession"])
    table = donor_table(*data.groups(spec))
    means = {
        label: expression[part.index].T.groupby(part["donor"]).mean().T
        for label, part in table.groupby("label")
    }
    return means[1] - means[0][means[1].columns]


def distance_trend(data: Data, signatures: dict) -> pd.DataFrame:
    """Closeness to the tumour with one intercept per patient.

    Every patient has every position, so patient fixed effects give the same within-patient
    estimate as a random patient intercept.
    """
    rows = []
    for accession in ("GSE97689", "GSE90627"):
        ranks = core.percentile(data.expression(accession))
        table = data.manifest[
            data.manifest["accession"].eq(accession) & data.manifest["group"].ne("tumor")
        ].set_index("geo_accession")
        closeness = table["group"].map({"near": 1, "far": 0, "n1": 2, "n5": 1, "proximal": 0})
        design = pd.DataFrame({"closeness": closeness.astype(float)})
        if accession == "GSE97689":
            design["bottom_fraction"] = table["fraction"].eq("bottom").astype(float)
            design["closeness_x_bottom"] = design["closeness"] * design["bottom_fraction"]
        terms = list(design.columns)
        design = design.join(pd.get_dummies(table["donor"], dtype=float))
        for name, (signature, _) in signatures.items():
            score, coverage = core.signed_score(ranks[table.index], signature)
            outcome = ((score - score.mean()) / score.std()).to_numpy()
            fit = core.least_squares(outcome, design.to_numpy()).iloc[: len(terms)]
            rows.append(fit.assign(
                accession=accession, signature=name, term=terms, coverage=coverage["coverage"]
            ))
    order = ["accession", "signature", "term", "estimate", "ci_low", "ci_high", "p", "coverage"]
    return pd.concat(rows)[order]


CONTRASTS = [
    "near_vs_far_crypts", "near_vs_far_rectum", "adenoma_adjacent_vs_healthy",
    "polyp_uninvolved_vs_healthy",
]


def concordance(data: Data, config: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Genome-wide agreement of contrasts. The null keeps gene-gene correlation intact."""
    draws = config["concordance_draws"]
    contrasts = {}
    for name in CONTRASTS:
        spec = config["comparisons"][name]
        if spec.get("paired"):
            contrasts[name] = (gene_differences(data, spec), None)
        else:
            table = donor_table(*data.groups(spec))
            contrasts[name] = (data.expression(spec["accession"])[table.index],
                               table["label"].to_numpy())
    observed = {
        name: pd.Series(core.moderated_t(m.to_numpy(), y), index=m.index)
        for name, (m, y) in contrasts.items()
    }
    targets = {
        "gse44076_adjacent_vs_healthy_ALIASED": data.reference["field_t"],
        "gse44076_tumor_vs_adjacent": data.reference["tumor_t"],
        **observed,
    }
    pairs = [(name, target) for name in CONTRASTS for target in list(targets)[:2]]
    pairs += [("near_vs_far_rectum", "near_vs_far_crypts"),
              ("polyp_uninvolved_vs_healthy", "adenoma_adjacent_vs_healthy")]

    def one(number: int, name: str, target: str) -> dict:
        rng = np.random.default_rng([config["seed"], number])
        matrix, label = contrasts[name]
        genes = matrix.index.intersection(targets[target].index)
        values, other = matrix.loc[genes].to_numpy(), targets[target][genes].to_numpy()
        rho = core.spearman(core.moderated_t(values, label), other)
        null = []
        for _ in range(draws):
            if label is None:
                t = core.moderated_t(values * rng.choice([-1.0, 1.0], values.shape[1]))
            else:
                t = core.moderated_t(values, rng.permutation(label))
            null.append(core.spearman(t, other))
        null = np.abs(null)
        return {
            "contrast": name, "compared_with": target, "genes": len(genes), "spearman": rho,
            "null_abs_p95": float(np.quantile(null, 0.95)),
            "p_two_sided": float((1 + (null >= abs(rho)).sum()) / (draws + 1)),
        }

    table = pd.DataFrame(Parallel(n_jobs=-1)(
        delayed(one)(number, *pair) for number, pair in enumerate(pairs)
    ))
    table["fdr"] = core.benjamini_hochberg(table["p_two_sided"])
    return table, pd.DataFrame(observed)


def hallmark_sets(genes: pd.Index) -> dict[str, list[str]]:
    table = pd.read_csv(ROOT / "config/msigdb_hallmark_v7.5.1.csv", dtype=str)
    table = table[table["entrez_id"].isin(genes)]
    return {
        name: part["entrez_id"].drop_duplicates().tolist()
        for name, part in table.groupby("gene_set")
    }


def hallmark_scores(ranks: pd.DataFrame, genes: pd.Index) -> pd.DataFrame:
    return pd.DataFrame({k: ranks.loc[v].mean() for k, v in hallmark_sets(genes).items()})


def pathways(data: Data, config: dict) -> pd.DataFrame:
    rows = []
    for name in CONTRASTS:
        spec = config["comparisons"][name]
        ranks = core.percentile(data.expression(spec["accession"]))
        table = donor_table(*data.groups(spec))
        scores = hallmark_scores(ranks[table.index], ranks.index)
        for pathway in scores:
            if spec.get("paired"):
                difference = paired_differences(scores[pathway], table).to_numpy()
                test = core.paired_test(difference, config["seed"], config["draws"])
                effect = test["effect_dz"]
            else:
                donors = donor_means(scores[pathway], table)
                values, label = donors["value"].to_numpy(), donors["label"].to_numpy()
                test = core.auc_test(values, label, config["seed"], config["draws"])
                case, control = values[label == 1], values[label == 0]
                effect = (case.mean() - control.mean()) / np.sqrt(
                    ((len(case) - 1) * case.var(ddof=1) + (len(control) - 1) * control.var(ddof=1))
                    / (len(values) - 2)
                )
            rows.append({
                "contrast": name, "pathway": pathway, "effect_sd": float(effect),
                "p": test["p_two_sided"],
            })
    table = pd.DataFrame(rows)
    table["fdr"] = table.groupby("contrast")["p"].transform(core.benjamini_hochberg)
    sets = hallmark_sets(data.reference.index)
    for column in ("field_t", "tumor_t"):
        mean = {k: data.reference.loc[v, column].mean() for k, v in sets.items()}
        table[f"gse44076_mean_{column}"] = table["pathway"].map(mean)
    return table


# ---- Classifier for the separate adenoma/polyp endpoint ----
class VarianceFilter:
    """Keeps the most variable training genes. Fitted inside each training fold only."""

    def __init__(self, count: int):
        self.count = count

    def fit(self, x: np.ndarray, y: np.ndarray | None = None) -> VarianceFilter:
        order = np.argsort(x.var(axis=0), kind="stable")[::-1]
        self.keep_ = np.sort(order[: self.count])
        return self

    def transform(self, x: np.ndarray) -> np.ndarray:
        return x[:, self.keep_]

    def fit_transform(self, x: np.ndarray, y: np.ndarray | None = None) -> np.ndarray:
        return self.fit(x, y).transform(x)


def make_model(kind: str, c: float, config: dict):
    filter_genes = VarianceFilter(config["classifier"]["top_variance_genes"])
    if kind == "ridge_hallmark":
        return make_pipeline(
            StandardScaler(), LogisticRegression(C=c, class_weight="balanced", max_iter=5000)
        )
    if kind == "elastic_net_genes":
        return make_pipeline(filter_genes, StandardScaler(), LogisticRegression(
            C=c, l1_ratio=0.5, solver="saga", class_weight="balanced", max_iter=300,
            random_state=config["seed"],
        ))
    return make_pipeline(
        filter_genes, StandardScaler(),
        LinearSVC(C=c, class_weight="balanced", max_iter=5000, random_state=config["seed"]),
    )


def choose_c(kind: str, x: np.ndarray, y: np.ndarray, config: dict) -> float:
    rule = config["classifier"]
    folds = list(StratifiedKFold(
        rule["inner_folds"], shuffle=True, random_state=config["seed"]).split(x, y))
    scores = []
    for c in rule["c_grid"]:
        held_out = np.empty(len(y))
        for train, test in folds:
            model = make_model(kind, c, config).fit(x[train], y[train])
            held_out[test] = model.decision_function(x[test])
        scores.append(core.auc(held_out, y))
    return rule["c_grid"][int(np.argmax(scores))]


def nested_cv(kind: str, x: np.ndarray, y: np.ndarray, config: dict, repeats: int) -> tuple:
    """Mean outer AUC, and each donor's held-out decision value averaged over repeats."""
    rule = config["classifier"]

    def one(repeat: int) -> np.ndarray:
        warnings.simplefilter("ignore", ConvergenceWarning)
        folds = StratifiedKFold(
            rule["outer_folds"], shuffle=True, random_state=config["seed"] + repeat)
        decision = np.empty(len(y))
        for train, test in folds.split(x, y):
            c = choose_c(kind, x[train], y[train], config)
            model = make_model(kind, c, config).fit(x[train], y[train])
            decision[test] = model.decision_function(x[test])
        return decision

    decisions = Parallel(n_jobs=-1 if repeats > 1 else 1)(
        delayed(one)(repeat) for repeat in range(repeats)
    )
    return float(np.mean([core.auc(d, y) for d in decisions])), np.mean(decisions, axis=0)


def classifier(data: Data, config: dict) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Train and select in GSE76987, then score GSE315715 once with everything locked."""
    rule = config["classifier"]
    warnings.simplefilter("ignore", ConvergenceWarning)
    sets, frames = {}, {}
    for role in ("train", "test"):
        spec = config["comparisons"][rule[role]]
        frames[role] = donor_table(*data.groups(spec)).sort_values("donor")
        if frames[role]["donor"].duplicated().any():
            raise ValueError("The classifier needs exactly one sample per donor")
        sets[role] = data.expression(spec["accession"])[frames[role].index]
    genes = sets["train"].index.intersection(sets["test"].index)
    y = {role: frames[role]["label"].to_numpy() for role in sets}
    features = {}
    for role, values in sets.items():
        ranks = core.percentile(values.loc[genes])
        features[role, "genes"] = ranks.T.to_numpy()
        features[role, "hallmark"] = hallmark_scores(ranks, genes).to_numpy()
    rows, predictions = [], []
    for kind in rule["candidates"]:
        block = "hallmark" if kind == "ridge_hallmark" else "genes"
        x_train, x_test = features["train", block], features["test", block]
        cv_auc, held_out = nested_cv(kind, x_train, y["train"], config, rule["outer_repeats"])
        interval = core.auc_test(held_out, y["train"], config["seed"], config["draws"])
        thresholds = np.unique(held_out)
        youden = [
            ((held_out >= t) & (y["train"] == 1)).sum() / y["train"].sum()
            + ((held_out < t) & (y["train"] == 0)).sum() / (y["train"] == 0).sum()
            for t in thresholds
        ]
        threshold = float(thresholds[int(np.argmax(youden))])
        calibration = LogisticRegression(C=1e6).fit(held_out[:, None], y["train"])
        c = choose_c(kind, x_train, y["train"], config)
        model = make_model(kind, c, config).fit(x_train, y["train"])
        decision = model.decision_function(x_test)
        probability = calibration.predict_proba(decision[:, None])[:, 1]
        test = core.auc_test(decision, y["test"], config["seed"], config["draws"])
        called = decision >= threshold
        sensitivity = called[y["test"] == 1].mean()
        specificity = (~called[y["test"] == 0]).mean()
        rows.append({
            "model": kind, "chosen_c": c, "features": x_train.shape[1],
            "train_case": int(y["train"].sum()), "train_control": int((1 - y["train"]).sum()),
            "cv_auc_mean": cv_auc, "cv_auc_of_mean_prediction": interval["auc"],
            "cv_ci_low": interval["ci_low"], "cv_ci_high": interval["ci_high"],
            "test_case": test["n_case"], "test_control": test["n_control"],
            "test_auc": test["auc"], "test_ci_low": test["ci_low"],
            "test_ci_high": test["ci_high"], "test_p": test["p_two_sided"],
            "test_average_precision": float(average_precision_score(y["test"], decision)),
            "test_prevalence": float(y["test"].mean()), "locked_threshold": threshold,
            "test_sensitivity": float(sensitivity), "test_specificity": float(specificity),
            "test_balanced_accuracy": float((sensitivity + specificity) / 2),
            "test_brier": float(brier_score_loss(y["test"], probability)),
            "brier_of_prevalence": float(y["test"].mean() * (1 - y["test"].mean())),
            "test_mean_probability": float(probability.mean()),
        })
        for role, value in (("train_held_out", held_out), ("external_test", decision)):
            frame = frames["train" if role.startswith("train") else "test"]
            predictions.append(pd.DataFrame({
                "model": kind, "set": role, "accession": frame["accession"].to_numpy(),
                "geo_accession": frame.index, "donor": frame["donor"].to_numpy(),
                "label": frame["label"].to_numpy(), "decision": value,
                "probability": calibration.predict_proba(value[:, None])[:, 1],
            }))
    table = pd.DataFrame(rows)
    table["selected"] = table.index == int(table["cv_auc_mean"].round(6).idxmax())
    chosen = table.loc[table["selected"], "model"].iat[0]
    block = "hallmark" if chosen == "ridge_hallmark" else "genes"
    rng = np.random.default_rng(config["seed"])
    shuffled = [rng.permutation(y["train"]) for _ in range(rule["permutations"])]
    null = [result[0] for result in Parallel(n_jobs=-1)(
        delayed(nested_cv)(chosen, features["train", block], labels, config, 1)
        for labels in shuffled
    )]
    single = nested_cv(chosen, features["train", block], y["train"], config, 1)[0]
    table.loc[table["selected"], "cv_permutation_p"] = float(
        (1 + (np.array(null) >= single).sum()) / (len(null) + 1)
    )
    demographics = frames["test"]
    for column, value in (
        ("age_only_test_auc", pd.to_numeric(demographics["age"]).to_numpy(float)),
        ("sex_only_test_auc", demographics["sex"].eq("M").to_numpy(float)),
    ):
        table[column] = core.auc(value, y["test"])
    return table, pd.concat(predictions, ignore_index=True)


def task_c_portable(data: Data, config: dict, signature: pd.Series) -> tuple:
    """Separate technical benchmark: locked rank score on an unused tumour/normal cohort."""
    metadata = pd.read_csv(ROOT / "results/tables/supplementary_sample_metadata.csv", dtype=str)
    values = core.series_matrix(data.cache / "GSE44076_series_matrix.txt.gz")
    mapping = pd.read_csv(
        ROOT / "data/metadata/GSE44076_probe_gene_mapping_raw_cel_rma.csv", dtype=str
    )
    mapping = mapping[mapping["mapping_status"].eq("mapped_unique")].dropna(subset=["entrez_id"])
    entrez = mapping.drop_duplicates("probe_id").set_index("probe_id")["entrez_id"]
    entrez = entrez.str.replace(r"\.0$", "", regex=True)
    metadata = metadata[
        metadata["geo_accession"].isin(values.columns)
        & metadata["inclusion_status"].eq("included")
        & metadata["tissue_class"].isin(["tumor", "adjacent_normal"])
    ]
    values = values[metadata["geo_accession"]]
    if data.dry_run:
        noise = np.random.default_rng(1).normal(size=values.shape)
        values = pd.DataFrame(noise, index=values.index, columns=values.columns)
    development = core.percentile(core.collapse(values, entrez, data.reference.index))
    label = metadata["tissue_class"].eq("tumor").to_numpy(int)
    external = core.percentile(data.expression("GSE106582"))
    table = data.manifest[data.manifest["accession"].eq("GSE106582")].set_index("geo_accession")
    truth = table["group"].eq("tumor").to_numpy(int)
    lookup = data.reference.reset_index().drop_duplicates("gene_symbol").set_index("gene_symbol")
    panel = pd.Series(1.0, index=lookup.loc[TRANSPORT_PANEL, "entrez_id"])
    rng = np.random.default_rng(config["seed"])
    patients = table["donor"].unique()
    rows_of = {p: np.where(table["donor"].eq(p))[0] for p in patients}
    rows, scores = [], []
    for name, genes in (("tumor_direction", signature), ("cemip_etv4_transport_panel", panel)):
        inside, _ = core.signed_score(development, genes)
        score, coverage = core.signed_score(external, genes)
        cut = np.unique(inside)
        youden = [
            (inside[label == 1] >= t).mean() + (inside[label == 0] < t).mean() for t in cut
        ]
        threshold = float(cut[int(np.argmax(youden))])
        values_, called = score.to_numpy(), score.to_numpy() >= threshold
        boot = []
        for _ in range(config["draws"] // 5):
            index = np.concatenate([rows_of[p] for p in rng.choice(patients, len(patients))])
            boot.append([
                core.auc(values_[index], truth[index]),
                called[index][truth[index] == 1].mean(), (~called[index])[truth[index] == 0].mean(),
            ])
        low, high = np.quantile(boot, [0.025, 0.975], axis=0)
        estimate = [core.auc(values_, truth), called[truth == 1].mean(),
                    (~called[truth == 0]).mean()]
        row = {
            "score": name, "tumor": int(truth.sum()), "normal": int((1 - truth).sum()),
            "patients": len(patients), "development_auc": core.auc(inside.to_numpy(), label),
            "locked_threshold": threshold, **coverage,
        }
        for i, metric in enumerate(("auc", "sensitivity", "specificity")):
            row |= {metric: float(estimate[i]), f"{metric}_low": low[i], f"{metric}_high": high[i]}
        rows.append(row)
        scores.append(pd.DataFrame({
            "score": name, "geo_accession": table.index, "donor": table["donor"].to_numpy(),
            "tumor": truth, "value": values_, "called_tumor": called,
        }))
    return pd.DataFrame(rows), pd.concat(scores, ignore_index=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    arguments = parser.parse_args()
    config = yaml.safe_load((HERE / "config.yaml").read_text(encoding="utf-8"))
    if arguments.dry_run and arguments.output == OUTPUT:
        parser.error("--dry-run needs a separate --output directory")
    if not arguments.dry_run:
        verify_freeze(arguments.cache)
    arguments.output.mkdir(parents=True, exist_ok=True)

    def save(table: pd.DataFrame, name: str) -> None:
        table.to_csv(arguments.output / f"{name}.csv", index=False, float_format="%.6g")

    data = Data(arguments.cache, arguments.dry_run)
    gate = gate_all(data, config)
    save(gate, "acquisition_gate")
    signatures = build_signatures(data.reference, config)
    results, donors = score_everything(data, config, gate, signatures)

    # The distance signature is learnt in GSE97689, so it is never scored there.
    signature, _ = distance_signature(data, config)
    elsewhere = gate[gate["accession"].ne("GSE97689")]
    distance, distance_donors = score_everything(
        data, config, elsewhere, {"distance_from_gse97689": (signature, "field_t")}
    )
    save(pd.concat([results, distance], ignore_index=True), "comparison_results")
    save(pd.concat([donors, distance_donors], ignore_index=True), "donor_scores")
    symbols = data.reference["gene_symbol"]
    members = pd.concat([
        pd.DataFrame({"signature": n, "entrez_id": s.index, "gene_symbol": symbols[s.index],
                      "direction": s.to_numpy().astype(int)})
        for n, s in [*((k, v[0]) for k, v in signatures.items()),
                     ("distance_from_gse97689", signature)]
    ])
    save(members, "signature_genes")
    save(distance_trend(data, signatures), "distance_trend")
    table, contrasts = concordance(data, config)
    save(table, "genome_wide_concordance")
    contrasts = contrasts.join(data.reference[["gene_symbol", "field_t", "tumor_t"]])
    contrasts.round(4).rename_axis("entrez_id").to_csv(
        arguments.output / "gene_contrasts.csv.gz",
        compression={"method": "gzip", "mtime": 0},
    )
    save(pathways(data, config), "hallmark_contrasts")
    table, predictions = classifier(data, config)
    save(table, "classifier_metrics")
    save(predictions, "classifier_predictions")
    table, scores = task_c_portable(data, config, signatures["tumor_direction"][0])
    save(table, "task_c_portable_metrics")
    save(scores, "task_c_portable_scores")
    print(f"Finished. Tables are in {arguments.output}")


if __name__ == "__main__":
    main()
