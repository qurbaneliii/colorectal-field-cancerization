from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.build_artifact_manifest import (
    MANIFEST,
    RUN_INVENTORY,
    artifact_manifest,
    run_inventory,
)
from scripts.run_nested_permutation_test import read_result
from scripts.verify_external_results import verify
from src.modeling.small_sample import perfect_auc_interval

TABLES = ROOT / "results/tables"
METRICS = ROOT / "results/metrics"
MANUSCRIPT = ROOT / "manuscript"
REPORTS = ROOT / "reports"


def read(name: str, root: Path = TABLES) -> pd.DataFrame:
    return pd.read_csv(root / name)


def number(value: object, digits: int = 3) -> str:
    return f"{float(value):.{digits}f}"


def interval(frame: pd.DataFrame, metric: str) -> str:
    row = frame.loc[frame["metric"].eq(metric)].iloc[0]
    if row["ci_lower"] == row["ci_upper"]:
        raise ValueError(f"The {metric} bootstrap has no width; report counts and exact intervals")
    return f"{number(row['median'])} ({number(row['ci_lower'])}-{number(row['ci_upper'])})"


def external_interval(frame: pd.DataFrame, metric: str) -> str:
    row = frame.loc[frame["metric"].eq(metric)].iloc[0]
    return f"{number(row['ci_lower'])}–{number(row['ci_upper'])}"


def write(name: str, value: str) -> None:
    (MANUSCRIPT / name).write_text(value.strip() + "\n", encoding="utf-8")


def number_citations(
    sections: dict[str, str], order: list[str], references: dict[str, str]
) -> dict[str, str]:
    """Replace [@key] markers by numbers in order of first use and add the reference list."""
    numbers: dict[str, int] = {}

    def replace(match: re.Match) -> str:
        keys = re.findall(r"@(\w+)", match.group(0))
        cited = sorted(numbers.setdefault(key, len(numbers) + 1) for key in keys)
        return f"[{', '.join(map(str, cited))}]"

    numbered = {
        name: re.sub(r"\[@[^\]]+\]", replace, sections[name])
        for name in order if name != "references.md"
    }
    if set(numbers) != set(references):
        raise ValueError(f"Unmatched citations: {sorted(set(numbers) ^ set(references))}")
    listing = "\n".join(f"{numbers[key]}. {references[key]}" for key in numbers)
    return {**numbered, "references.md": f"# References\n\n{listing}\n"}


def main() -> None:
    os.chdir(ROOT)
    verify(ROOT)
    MANUSCRIPT.mkdir(exist_ok=True)
    REPORTS.mkdir(exist_ok=True)

    qc = read("table_2_raw_cel_qc_summary.csv").set_index("accession")
    de = read("table_3_unadjusted_and_adjusted_de_summary.csv")
    high = read("final_high_confidence_field_signature.csv")
    provisional = read("provisional_field_associated_genes.csv")
    composition = read("tissue_composition_group_comparison.csv")
    task_b_signature = read("task_b_final_signature.csv")
    task_c_signature = read("final_compact_signature.csv")
    compact = read("nested_compact_panel_summary.csv")
    permutations = read("group_preserving_permutation_tests.csv", METRICS)
    task_b_confounding = read("task_b_confounding_sensitivity.csv").set_index("scenario")
    ablations = read("current_geo_task_b_ablations.csv", ROOT / "results/ai_audit").set_index(
        "scenario"
    )
    proxies = read("task_b_acquisition_proxy_baselines.csv").set_index("predictor")
    proxy_scores = read("acquisition_proxy_scores_by_tissue.csv").set_index("marker_set")
    signature_models = read("field_signature_acquisition_sensitivity.csv").set_index("model")
    single_genes = read("task_c_single_gene_baselines.csv")
    exact = read("nested_panel_exact_recall_intervals.csv").set_index(["task", "tissue_class"])
    plates = read("gse44076_array_plates.csv", ROOT / "data/metadata")
    transport_card = json.loads(
        (ROOT / "models/task_c_cross_platform_transport_model_card.json").read_text(encoding="utf-8")
    )
    common_count = int(transport_card["common_gene_universe_count"])
    threshold = read("task_c_primary_threshold_selection.csv")
    threshold_row = threshold.loc[threshold["selected"]].iloc[0]
    external = read("external_validation_metrics.csv", METRICS)
    external_primary = external.loc[external["is_primary"]].iloc[0]
    transport_sensitivity = read(
        "current_geo_task_c_raw_vs_deposited.csv", ROOT / "results/ai_audit"
    )
    raw_reference = transport_sensitivity.loc[
        transport_sensitivity["analysis_provenance"].eq("raw_cel_rma")
        & transport_sensitivity["threshold_policy"].eq("primary_gse44076_locked")
    ].iloc[0]
    deposited_reference = transport_sensitivity.loc[
        transport_sensitivity["analysis_provenance"].eq("geo_deposited_series_matrix")
        & transport_sensitivity["threshold_policy"].eq("raw_reference_cutoff")
    ].iloc[0]
    if raw_reference["threshold"] != deposited_reference["threshold"]:
        raise ValueError("The Task C expression sensitivity requires a shared reference cutoff")
    expression_sensitivity = f"""In the separately pinned current-GEO expression sensitivity, the same
panel, probe mapping and evaluation patients were used for both expression
routes. At the common {number(raw_reference['threshold'], 2)} cutoff, specificity
was {number(raw_reference['specificity'])} with raw-CEL RMA and
{number(deposited_reference['specificity'])} with GEO-deposited expression.
ROC-AUC was {number(raw_reference['roc_auc'])} and
{number(deposited_reference['roc_auc'])}, respectively. The calibration intercept
and slope were {number(raw_reference['calibration_intercept'])} and
{number(raw_reference['calibration_slope'])} for raw RMA, and
{number(deposited_reference['calibration_intercept'])} and
{number(deposited_reference['calibration_slope'])} for deposited expression.
The comparison changes the expression route in both cohorts and cannot isolate
a single normalization step. The cutoff was fixed using GSE44076."""
    external_default = external.set_index(
        ["representation", "evaluation_set", "threshold_policy"]
    ).loc[("within_sample_percentile_rank", "canonical_patient_tissue", "default_0_5")]
    normals = int(external_primary["normal_colon_arrays"])
    normals_correct = round(external_primary["specificity"] * normals)
    external_operating_point = (
        f"specificity {number(external_primary['specificity'])} ({normals_correct} of {normals} normal "
        f"samples), calibration slope {number(external_primary['calibration_slope'], 2)} and intercept "
        f"{number(external_primary['calibration_intercept'], 2)}"
    )
    external_ci = read("external_validation_bootstrap_ci.csv", METRICS)
    external_ci = external_ci.loc[
        external_ci["representation"].eq("within_sample_percentile_rank")
        & external_ci["evaluation_set"].eq("canonical_patient_tissue")
        & external_ci["threshold_policy"].eq("primary_gse44076_locked")
    ]
    nested_ci = read("nested_panel_oof_bootstrap_ci.csv", METRICS)
    task_b_ci = nested_ci.loc[nested_ci["task"].eq("task_b_field_effect")]
    task_c_ci = nested_ci.loc[nested_ci["task"].eq("task_c_tumor_vs_adjacent")]
    task_a_ci = read("patient_group_bootstrap_confidence_intervals.csv", METRICS)
    task_a_ci = task_a_ci.loc[
        task_a_ci["task"].eq("task_a_three_class")
        & task_a_ci["model"].eq("elastic_net")
    ]
    stress = read("immediate_early_stress_gene_audit.csv")
    stress_free = read("high_confidence_field_signature_without_stress_genes.csv")
    de_concordance = read("covariate_adjusted_de_concordance.csv").set_index(
        "adjusted_model"
    )
    raw_vs_deposited = read("raw_vs_deposited_de_concordance.csv").set_index(
        "comparison"
    )
    external_structure = read("external_patient_tissue_structure.csv")
    permutation_by_task = permutations.set_index("task")
    smallest_p = permutation_by_task["minimum_attainable_p_value"].max()
    if permutation_by_task["permutation_p_value"].gt(smallest_p).any():
        raise ValueError("The permutation text assumes that every p value is the attainable minimum")
    permutation_iterations = int(permutation_by_task["iterations"].min())

    def permutation_text(task: str) -> str:
        row = permutation_by_task.loc[task]
        return (
            f"{number(row['observed_mean_macro_f1'])} observed against a null mean of "
            f"{number(row['null_mean'])} (95th percentile {number(row['null_95_percentile'])})"
        )
    nested_permutation = {
        task: read_result(ROOT / "results/nested_permutation", task)
        for task in ("task_b_field_effect", "task_c_tumor_vs_adjacent")
    }
    if any(row["permutation_p_value"] > row["minimum_attainable_p_value"] for row in nested_permutation.values()):
        raise ValueError("The nested permutation text assumes that no permuted score reached the observed score")
    nested_p = nested_permutation["task_b_field_effect"]["permutation_p_value"]
    nested_iterations = nested_permutation["task_b_field_effect"]["planned_permutations"]

    def nested_permutation_text(task: str) -> str:
        row = nested_permutation[task]
        return (
            f"{number(row['observed_mean_macro_f1'])} observed against a null mean of "
            f"{number(row['null_mean'])} (95th percentile {number(row['null_95_percentile'])}, "
            f"highest {number(row['null_maximum'])})"
        )
    matched = json.loads((ROOT / "results/gse161023/results.json").read_text(encoding="utf-8"))
    matched_panel, matched_tier1 = matched["primary"], matched["tier1_direction"]
    matched_adults = matched["primary_without_17_year_old"]

    def auc_ci(row: dict) -> str:
        return (
            f"{number(row['auc'])} (95% bootstrap interval "
            f"{number(row['ci_low'])}-{number(row['ci_high'])})"
        )

    def de_count(model: str, comparison: str) -> int:
        row = de.loc[de["model"].eq(model) & de["comparison"].eq(comparison)].iloc[0]
        return int(row["fdr_lt_0_05_abs_log2fc_ge_0_5"])

    task_b_genes = task_b_signature["gene_symbol"].astype(str).tolist()
    task_c_genes = task_c_signature["gene_symbol"].astype(str).tolist()
    common_task_c = task_c_signature.loc[
        task_c_signature["present_on_gpl96"], "gene_symbol"
    ].astype(str).tolist()
    task_c_stability = "; ".join(
        f"{row.gene_symbol}: {row.panel_label.removesuffix("_gene").replace("_", " ")}, selection frequency "
        f"{float(row.selection_frequency):.3f}, sign consistency "
        f"{float(row.sign_consistency):.3f}"
        for row in task_c_signature.itertuples()
    )
    tested_genes = int(de["tested_genes"].max())
    strict_count = int(task_b_signature["strictly_stable_gene"].sum())
    unstable = task_b_signature.loc[
        ~task_b_signature["strictly_stable_gene"].astype(bool), "gene_symbol"
    ].astype(str).tolist()
    stability_sentence = (
        f"{strict_count} of {len(task_b_genes)} panel genes met strict stability"
        + (f"; {', '.join(unstable)} did not and is labeled exploratory." if unstable else ".")
    )
    stress_genes = set(stress["gene_symbol"])
    panel_stress = [gene for gene in task_b_genes if gene in stress_genes]
    stress_tier2 = sorted(stress_genes & set(provisional["gene_symbol"]))

    def proxy(name: str) -> str:
        row = proxies.loc[name]
        return f"macro-F1 {number(row['f1_macro'])}, ROC-AUC {number(row['roc_auc'])}"

    def exact_text(task: str, label: str) -> str:
        row = exact.loc[(task, label)]
        return (
            f"{int(row['correct'])}/{int(row['patients'])} "
            f"(exact 95% CI {number(row['ci_lower'])}-{number(row['ci_upper'])})"
        )

    adjusted = task_b_confounding.loc["composition_and_demographic_residualized"]
    interval_scope = (
        "These intervals treat the fitted models as fixed. They do not cover confounding by "
        "collection method or transport to a new cohort."
    )

    depth_retained = int(
        signature_models.loc["age_sex_composition_depth", "high_confidence_retained"]
    )
    handling_retained = int(
        signature_models.loc["age_sex_composition_depth_stress", "high_confidence_retained"]
    )
    better = int(single_genes["external_roc_auc"].ge(external_primary["roc_auc"]).sum())

    task_b_nested = compact.loc[
        compact["task"].eq("task_b_field_effect")
        & compact["panel_size"].eq("nested_selected_policy")
    ].iloc[0]
    task_c_nested = compact.loc[
        compact["task"].eq("task_c_tumor_vs_adjacent")
        & compact["panel_size"].eq("nested_selected_policy")
    ].iloc[0]
    robust_count = int(high["composition_robust"].sum())
    sensitive_count = len(high) - robust_count
    stress_flagged = int(stress["in_high_confidence_field_signature"].sum())
    external_patients = int(external_primary["unique_patients"])
    external_arrays = int(external_primary["arrays"])
    external_both = int(
        read("external_patient_tissue_structure.csv")["has_both_tissues"].sum()
    )

    phase = ROOT / "results/phase_iv"
    compared = read("comparison_results.csv", phase).set_index(["comparison", "signature"])
    position = read("posthoc/position_adjusted.csv", phase).set_index(["comparison", "signature"])
    handling = read("posthoc/handling_adjusted.csv", phase).set_index(["comparison", "adjusted_for"])
    admixture = read("posthoc/tumour_admixture.csv", phase).set_index("part")
    identity = read("posthoc/sample_identity.csv", phase).set_index("accession")
    segments = read("posthoc/bowel_position.csv", phase).set_index(["accession", "signature"])
    steps = read("posthoc/distance_steps.csv", phase)
    steps = steps[steps["signature"].eq("tumor_direction")].set_index("step")
    left_right = segments.loc[("GSE76987", "tumor_direction")]
    concordance = read("genome_wide_concordance.csv", phase).set_index(["contrast", "compared_with"])
    agreement = concordance.loc[("near_vs_far_rectum", "near_vs_far_crypts")]
    classifiers = read("classifier_metrics.csv", phase).set_index("model")
    chosen = classifiers.loc[classifiers["selected"]].iloc[0]
    portable = read("task_c_portable_metrics.csv", phase).set_index("score").loc["tumor_direction"]

    development = read("VERIFY-PM-01/development_intervals.csv", ROOT / "results")
    development = development[
        development["task"].eq("task_b_field_effect") & development["metric"].eq("roc_auc")
    ].set_index("method")
    transport = read("VERIFY-PM-01/transport_intervals.csv", ROOT / "results")
    transport = transport[transport["metric"].eq("specificity")].set_index("method")
    single_array = transport.loc["fresh_frozen_L2"]
    plate_auc = read("TASK-B-GAP-03/plate_heldout.csv", ROOT / "results")["roc_auc"]
    published = read("IKUTA-DEG-03/direction_concordance.csv", ROOT / "results")
    published = published.loc[published["role"].eq("primary")].iloc[0]
    published_genes = read("IKUTA-DEG-03/primary_shared_genes.csv", ROOT / "results")
    published_tier1 = len(set(high["gene_symbol"]) & set(published_genes["gene"]))

    def score(comparison: str, signature: str) -> pd.Series:
        return compared.loc[(comparison, signature)]

    near = score("near_vs_far_crypts", "tumor_direction")
    near_stress = score("near_vs_far_crypts", "stress_genes")
    rectum = score("near_vs_far_rectum", "tumor_direction")
    rectum_tier1 = score("near_vs_far_rectum", "tier1_field")
    near_n, rectum_n = int(near["n_pairs"]), int(rectum["n_pairs"])
    near_up = round(near["fraction_positive"] * near_n)
    rectum_up = round(rectum["fraction_positive"] * rectum_n)
    held_near = position.loc[("near_vs_far_crypts", "tumor_direction")]
    held_rectum = position.loc[("near_vs_far_rectum", "tumor_direction")]
    held_tier1 = position.loc[("near_vs_far_rectum", "tier1_field")]
    both = "stress_genes + position_genes"
    both_near = handling.loc[("near_vs_far_crypts", both)]
    both_rectum = handling.loc[("near_vs_far_rectum", both)]

    def pval(value: float) -> str:
        return "<0.001" if value < 0.001 else number(value)

    def ptext(value: float) -> str:
        return f"P {pval(value)}" if value < 0.001 else f"P = {pval(value)}"

    def signed(value: float) -> str:
        return f"{float(value):+.3f}"

    def percent(value: float) -> str:
        return f"{100 * float(value):.0f}%"

    def span(row: pd.Series, prefix: str) -> str:
        low, high = row[f"{prefix}low"], row[f"{prefix}high"]
        joiner = " to " if low < 0 or "adjusted" in prefix or pd.notna(row.get("n_pairs")) else "-"
        return f"{number(low)}{joiner}{number(high)}"

    def auc_span(comparison: str, signature: str) -> str:
        row = score(comparison, signature)
        return f"{number(row['auc'])}, 95% interval {span(row, 'ci_')}"

    def counts(comparison: str, joiner: str = " / ") -> str:
        row = score(comparison, "tier1_field")
        return f"{int(row['n_case'])}{joiner}{int(row['n_control'])}"

    perfect = score("crc_adjacent_vs_healthy_gse315715", "stress_genes")
    if perfect["auc"] != 1:
        raise ValueError("The exact ROC-AUC interval applies only to complete separation")
    perfect_pairs = int(min(perfect["n_case"], perfect["n_control"]))
    demographic_f1 = number(task_b_confounding.loc["demographic_only", "f1_macro"])
    interval_note = (
        "Intervals are percentiles of donor, patient or class-stratified bootstraps, or exact (Clopper-Pearson) where a bootstrap "
        "has no width because the group contains no mixed result."
    )
    perfect_stress = "-".join(
        number(limit) for limit in perfect_auc_interval(int(perfect["n_case"]), int(perfect["n_control"]))
    )

    def primary_table() -> list[tuple]:
        labels = [
            ("near_vs_far_crypts", "Next to tumor vs at least 20 cm, GSE97689"),
            ("adenoma_adjacent_vs_healthy", "Adenoma-adjacent vs healthy, GSE315715"),
            ("polyp_uninvolved_vs_healthy", "Polyp patients vs polyp-free, GSE76987"),
            ("prior_crc_vs_healthy_pooled", "Previous CRC vs asymptomatic, GSE23194 and GSE23011"),
        ]
        rows = []
        for comparison, label in labels:
            for signature, name in (("tumor_direction", "Tumor direction"), ("tier1_field", "Tier 1")):
                row = score(comparison, signature)
                if pd.notna(row["n_pairs"]):
                    size = f"{int(row['n_pairs'])} pairs"
                    effect = f"Shift {signed(row['mean_difference'])} ({span(row, 'ci_')})"
                else:
                    size = counts(comparison)
                    effect = f"ROC-AUC {number(row['auc'])} ({span(row, 'ci_')})"
                verdict = "**Supported**" if row["p_holm"] < 0.05 else "Not shown"
                rows.append((label, name, size, effect, row, verdict))
        return rows

    title_page = (ROOT / "config/manuscript/title_page.md").read_text(encoding="utf-8")

    abstract = f"""# Abstract

## Background

Normal-looking mucosa near a colorectal cancer is reported to carry a molecular "field" signal. Many public
comparisons take cancer-patient mucosa from surgical specimens and healthy mucosa from biopsies, so
disease and collection method cannot be told apart. We asked how much of the signal remains when
collection method and bowel position are considered.

## Methods

We reanalyzed GSE44076 (50 healthy donors, 98 patients) and measured how well collection-related genes
alone separate healthy from adjacent mucosa. We then tested two rank-based signatures in four public
comparisons that collection method could not explain. Eight primary tests were fixed before scoring, but the
study was not preregistered.

## Results

In GSE44076 a five-gene panel separated the groups almost perfectly (macro-F1 {number(task_b_nested['outer_fold_macro_f1_mean'])}, or {number(adjusted['f1_macro'])}
after adjustment for cell composition and demographics), but {len(stress)} handling-stress genes did
nearly as well ({number(proxies.loc['handling_stress_genes', 'f1_macro'])}). In GSE161023 the panel gave a ROC-AUC of {number(matched_panel['auc'])}
({number(matched_panel['ci_low'])} to {number(matched_panel['ci_high'])}) with only seven controls without colorectal cancer, which is inconclusive. One of eight primary tests met
its criteria: mucosa next to the tumor was shifted toward the tumor profile in {near_up} of {near_n} patients
(GSE97689). With bowel position held constant the shift was {signed(held_near['adjusted'])} ({span(held_near, 'adjusted_ci_')}) there, but
{signed(held_rectum['adjusted'])} ({span(held_rectum, 'adjusted_ci_')}) in GSE90627. A secondary tumor classifier ranked samples well in GSE41258
(ROC-AUC {number(external_primary['roc_auc'])}), but its fixed threshold and probabilities did not transfer: {external_operating_point}.

## Conclusions

Collection method and bowel position can each produce what looks like a field signal. A gradient toward
the tumor profile remained in one cohort but was not independently confirmed. These data neither
establish nor exclude field cancerization and do not support a mucosal test for cancer. Studies need the
same collection method and matched bowel segments in both groups.
"""

    keywords = """# Keywords

colorectal cancer; field cancerization; adjacent-normal mucosa; confounding; specimen
collection; bowel segment; gene expression; reproducibility
"""

    introduction = """# Introduction

Field cancerization describes molecular change that extends beyond a visible neoplasm into
tissue that looks normal. Expression differences have been reported in colorectal mucosa around tumors
[@hawthorn; @sanz; @guo], and across cancers tissue next to a tumor differs from both healthy
tissue and tumor [@aran]. If the signal were specific to cancer, it could show how tumors
arise and where risk persists.

The comparison is hard to make cleanly. Healthy mucosa is often taken by biopsy during colonoscopy.
Mucosa from cancer patients is often cut from a surgical specimen, after anesthesia and a period
without blood supply, and may include deeper layers of the bowel wall. If every case is surgical and
every control is a biopsy, disease and collection method are the same variable, and no
statistical adjustment can separate them. A study of 424 patients reported in a preprint that sampling method,
sampling under anesthetic and bowel site all change expression in normal colorectal mucosa [@factors].

Bowel position is a second problem. The proximal and distal colon express different genes
[@vaughan; @ikuta]. A sample taken beside a tumor and one taken far from it also come from different places along
the bowel, so a gradient with distance from the tumor can partly be a gradient along the bowel.

GSE44076 is a widely available cohort with healthy, adjacent and tumor tissue [@sanz]. We first used it
to build a classifier of healthy versus adjacent mucosa, which performed almost perfectly in
internal validation. Every healthy sample was a colonoscopy biopsy and every adjacent sample a
surgical margin. That result led to the question of this paper: how much of the reported field signal in normal
colorectal mucosa remains when collection method and bowel position are taken into account?

We address it in four steps. We quantify how far collection-related genes explain the GSE44076
result. We search public archives for comparisons that collection method cannot explain. We test
two fixed signatures in the cohorts that qualify. Finally, we examine bowel position, stress genes and
stray tumor cells as explanations for what remains.
"""

    methods = f"""# Methods

## Study design and order of events

This is a retrospective secondary analysis of public, de-identified expression data. The work
had two stages, and the order matters for interpretation.

The first stage developed classifiers in GSE44076. Task B (healthy versus adjacent-normal) was its
primary endpoint, Task C was secondary (tumor versus adjacent-normal) and a three-class Task A was
supporting. This analysis was not preregistered. The near-perfect Task B result and its confounding were
known before the second stage was designed.

The second stage tested whether a field signal remains when collection method cannot explain it. Before
any new cohort was compared between groups, the protocol, code, settings, sample lists and SHA-256
hashes of all inputs were committed to the public repository. The analysis stops if any of them
changes. This fixes the plan but is not independent registration. Checks added after
the results were seen are called post hoc throughout.

## GSE44076 and the first-stage analysis

GSE44076 contains 246 HG-U219 arrays: mucosa from 50 healthy donors, and adjacent mucosa and
tumor from 98 patients [@sanz]. Healthy samples were colonoscopy biopsies. Samples called adjacent came from surgical
margins at least 10 cm from the tumor. Raw CEL files were processed by robust multi-array average [@rma]. Adjacent and
healthy mucosa were compared with limma [@limma], adjusted for age and sex, with Benjamini-Hochberg control of the
false discovery rate (FDR) [@bh]. Tier 1 field genes needed strong adjusted evidence and consistency across several
sensitivity analyses. Elastic Net classifiers [@glmnet] were evaluated by donor-grouped nested cross-validation, with
gene selection and tuning inside the training folds [@varma; @roberts], using scikit-learn [@sklearn]. Array normalization used the whole cohort.
Full details are in the supplementary methods.

Because whole-cohort normalization could leak information between folds, a later sensitivity analysis processed each
CEL file alone and normalized it against a reference built from the training donors of each fold. Models trained on stress
genes only, and on expression after regression on ten cell-type scores, were evaluated in the same folds. Array plates were read from
the CEL headers and each plate was held out in turn.

To measure how much collection method could contribute, the same outer folds were used to classify
healthy versus adjacent mucosa from {len(stress)} immediate-early and stress genes [@tullai], from 16 markers of smooth muscle and
enteric nerve that indicate sampling depth, from single panel genes, and from 200 random five-gene panels.

## Check of the locked panel in GSE161023

GSE161023 contains array profiles of normal mucosa from patients with and without
colorectal cancer [@vaughan]. The five-gene panel was scored without refitting in right-colon samples. The public
record does not give the collection method for each sample, so matching was assumed. The non-cancer
group is defined only by the absence of colorectal cancer and may include people with adenoma,
other benign disease or previous cancer. Left-colon samples were not scored, for the same reason.

## Search for eligible cohorts

We searched GEO, ArrayExpress/BioStudies and ENA/SRA project records on 29 December 2026, using study descriptions and
sample metadata only. Of 8,046 separate GEO records returned, 2,024 series designs were screened by
script after filtering for human expression data. The ArrayExpress results of the broad query were screened only in part
(1,500 of 4,401). Papers and sample records were read for the shortlist. The registry lists 39
entries with their collection method, site, donors, overlap and reason for inclusion or exclusion.

A comparison could support a claim only if cases and controls came from one study, the collection
method was recorded and identical in both groups, no donor was in both groups unless the comparison was
paired, and each group had at least four donors. Collection method was never inferred from group or
bowel side. A paired comparison whose method was not stated could be scored but was labeled unverified. Two
comparisons that fail the method rule were scored only to show what the confounding does (Table 1).

## Signatures and scores

Two signatures were tested.

- **Tier 1 field signature:** the {len(high)} genes from GSE44076 adjacent versus healthy mucosa. Its source comparison is confounded by collection method.
- **Tumor-direction signature:** the 100 most increased and 100 most decreased genes in GSE44076 tumor versus adjacent mucosa (FDR <0.05 and at least twofold change). Both groups were surgical, so a difference between surgery and biopsy cannot have created it.

Each sample was scored on its own. Genes were ranked within the sample, and the score is the mean
percentile of the signature genes, reversed for genes expected to decrease. Nothing was fitted to
an external cohort. Genes were matched by Entrez identifier, and the brightest probe was used where several
measured one gene. Coverage below 80% of a signature was flagged. The five-gene panel, the stress genes and the depth genes
were scored in the same way as secondary results.

## Primary tests

The primary family was eight two-sided tests: two signatures in four comparisons, with Holm
adjustment. The comparisons were mucosa next to the tumor versus at least 20 cm away in the
same patient (GSE97689 [@hongcrypt]), adenoma-adjacent versus healthy colon mucosa (GSE315715 [@balounova]), uninvolved mucosa of polyp
patients versus polyp-free controls (GSE76987 [@kanth]), and mucosa after curative resection of colorectal cancer versus
asymptomatic controls (GSE23194 and GSE23011, combined within study). Only the first concerns mucosa from patients
with active cancer.

Unpaired comparisons used ROC-AUC, a donor bootstrap interval (an exact interval when separation was complete) and label permutation. Paired
comparisons used the mean within-patient difference, after averaging the two crypt fractions in GSE97689, with a patient bootstrap and sign-flip test
(10,000 draws each). A result was called supported only if the adjusted P value was below 0.05, the direction was as
expected, the interval excluded no effect and the value exceeded the 95th percentile of 1,000
random signatures of the same size. Otherwise it was called not shown, which does not mean absent. GSE90627, with samples 1 cm and
5 cm from a rectal tumor and at the proximal resection end [@guo], was secondary because the five-gene panel had
already been scored in it.

Genome-wide agreement between contrasts was measured by rank correlation with sign-flip or
permutation nulls that keep gene correlation. Fifty Hallmark pathways [@hallmark] were tested with FDR control.

## Post hoc checks of the within-patient gradient

After the primary results were seen we examined other explanations. Genes that mark the lower
bowel (HOXB13, HOXD8 to HOXD13 and PRAC1, where measured) gave each patient a near-minus-far difference in position. The
tumor-direction difference was regressed on it, and the intercept estimates the shift expected with no
difference in position. The same was done for the stress genes, and for both together. We also compared left and
right colon in polyp-free people, compared successive distances in GSE90627, removed the tumor
profile gene by gene to test for stray tumor cells, and checked sample identity with sex-linked genes.

## Classifier for a related endpoint

Because no cohort allowed a cancer-versus-healthy classifier, we tested whether cross-validated performance transfers for a
different endpoint, mucosa from people with adenomas or polyps. Three models were
trained in GSE76987 (15 versus 10 donors): ridge regression on Hallmark scores, Elastic Net on genes and a linear
support vector machine on genes. The one with the highest mean ROC-AUC in 20 repeats of five-fold nested cross-validation was selected.
GSE315715 colon samples (8 versus 10) were then scored once at the threshold fixed in training.

## Tumor-detection benchmarks

Tumor versus normal mucosa is a separate question and was kept as a technical benchmark. A two-gene
model and threshold fixed in GSE44076 were evaluated in GSE41258 [@sheffer] ({external_arrays} arrays from {external_patients} patients). GSE41258 had been analyzed in an
earlier version of this work, so this is not a first look. The tumor-direction score, with its
threshold fixed in GSE44076, was applied to GSE106582, which had not been used before.

## Statistical analysis

The unit of analysis was the donor or patient. Where a patient gave both tumor and normal samples (GSE41258 and GSE106582), each
sample was scored and patients were resampled as clusters. The primary tests were two-sided with a significance level of 0.05 after
Holm adjustment. Gene and pathway analyses controlled the FDR. All other P values are descriptive and not adjusted for the
number of tests. Permutation tests of classifiers counted shuffled runs that scored at least as high as the
observed one. Intervals are 95% percentile bootstrap intervals over donors or patients, with two exceptions: those called exact are Clopper-Pearson
intervals, and those of regression-adjusted shifts are least-squares intervals from the t distribution.
All eligible public samples were used, and no sample size was calculated in advance. The locked environment uses Python 3.12 with
scikit-learn 1.8.0 and SciPy 1.17.1, and R 4.5.1 with limma 3.64.3, oligo 1.71.7 and affy 1.86.0.

## Reproducibility and reporting

Software versions are locked, seeds and settings are in configuration files, and result values in the
text are read from stored result tables when the manuscript is built. Search counts and
cohort descriptions come from the registry. Reporting follows TRIPOD+AI where it applies to a study that proposes no model for use [@tripodai, @tripodaierratum].
"""

    table_one = f"""**Table 1. Cohorts used and how their samples were collected.**

| Cohort | Comparison | Donors | Collection, cases / controls | Role |
|---|---|---|---|---|
| GSE44076 | CRC-adjacent vs healthy | 98 / 50 | Surgery / colonoscopy | First stage; confounded |
| GSE161023, right colon | CRC vs no CRC | {matched_panel['n_crc']} / {matched_panel['n_control']} | Not recorded per sample | Exploratory check |
| GSE97689 | Next to tumor vs at least 20 cm away | {near_n} pairs | Not stated; same patient | Primary |
| GSE315715, adenoma arm | Adenoma-adjacent vs healthy | {counts('adenoma_adjacent_vs_healthy')} | Colonoscopy / colonoscopy | Primary; not cancer |
| GSE76987, right colon | Polyp patients vs polyp-free | {counts('polyp_uninvolved_vs_healthy')} | Colonoscopy / colonoscopy | Primary; not cancer |
| GSE23194 and GSE23011 | Previous CRC vs asymptomatic | {counts('prior_crc_vs_healthy_pooled')} | Endoscopy / endoscopy | Primary; after resection |
| GSE90627 | 1 cm from tumor vs resection end | {rectum_n} pairs | Surgery / surgery | Secondary; used before |
| GSE315715, CRC arm | CRC-adjacent vs healthy | {counts('crc_adjacent_vs_healthy_gse315715')} | Surgery / colonoscopy | Shows confounding only |
| GSE20916 | CRC-patient normal vs healthy | {counts('crc_adjacent_vs_healthy_gse20916')} | Surgery / colonoscopy | Shows confounding only |
| GSE41258 | Tumor vs normal colon | {external_patients} patients | Surgery / surgery | Tumor benchmark |
| GSE106582 | Tumor vs mucosa | {int(portable['patients'])} patients | Surgery / surgery | Tumor benchmark |

CRC, colorectal cancer."""

    primary_rows = "\n".join(
        f"| {label} | {signature_label} | {size} | {effect} | {pval(row['p_two_sided'])} | {pval(row['p_holm'])} | {verdict} |"
        for label, signature_label, size, effect, row, verdict in primary_table()
    )
    table_two = f"""**Table 2. The eight primary tests.**

| Comparison | Signature | Donors | Effect (95% interval) | P | Holm P | Result |
|---|---|---|---|---|---|---|
{primary_rows}

Shift is the mean near-minus-far difference in percentile units from 0 to 1."""

    model_labels = {
        "linear_svm_genes": "Linear SVM, genes (selected)",
        "elastic_net_genes": "Elastic Net, genes",
        "ridge_hallmark": "Ridge, Hallmark scores",
    }
    model_rows = "\n".join(
        f"| {model_labels[name]} | {number(row['cv_auc_mean'])} | {number(row['test_auc'])} "
        f"({span(row, 'test_ci_')}) | {number(row['test_sensitivity'])} | {number(row['test_specificity'])} | {number(row['test_brier'])} |"
        for name, row in classifiers.sort_values("cv_auc_mean", ascending=False).iterrows()
    )
    table_three = f"""**Table 3. Adenoma/polyp classifiers: training cohort versus new cohort.**

| Model | Cross-validated ROC-AUC, GSE76987 | External ROC-AUC (95% interval), GSE315715 | Sensitivity | Specificity | Brier score |
|---|---|---|---|---|---|
{model_rows}
| Age alone | - | {number(chosen['age_only_test_auc'])} | - | - | - |

Only the selected model counts as the result. Predicting the prevalence for everyone gives a Brier score of {number(chosen['brier_of_prevalence'])}."""

    results = f"""# Results

## Disease and collection method are inseparable in GSE44076

After adjustment for age and sex, {de_count('U1_age_sex_adjusted', 'adjacent_vs_healthy'):,} genes differed between adjacent and healthy
mucosa, and {len(high)} met the Tier 1 criteria. The nested classification policy reached macro-F1
{number(task_b_nested['outer_fold_macro_f1_mean'])}, with correct calls for {exact_text('task_b_field_effect', 'adjacent_normal')} of
adjacent and {exact_text('task_b_field_effect', 'healthy')} of healthy samples. {interval_scope} With the final
panel held fixed, macro-F1 fell to {number(adjusted['f1_macro'])} after adjustment for estimated cell composition, age, sex and location. The final panel was {', '.join(task_b_genes)}.

Genes related to collection did almost as well (Figure 1). The {len(stress)} stress genes alone gave {proxy('handling_stress_genes')};
the 16 depth genes gave {proxy('sampling_depth_genes')}; and VIP, which enteric neurons express, gave
{proxy('single_gene:VIP')} by itself. {', '.join(panel_stress)} belongs to that stress set and is one of the five panel genes. Random five-gene panels had
a median macro-F1 of {number(proxies.loc[proxies.index.str.contains('median'), 'f1_macro'].iloc[0])}, and one in twenty reached {number(proxies.loc[proxies.index.str.contains('95th'), 'f1_macro'].iloc[0])}. Age, sex and location gave {number(task_b_confounding.loc['demographic_only', 'f1_macro'])}. The stress score
was also higher in tumor, another surgical tissue, than in healthy mucosa (ROC-AUC {number(proxy_scores.loc['handling_stress', 'auc_tumor_vs_healthy'])}).

Of the Tier 1 genes, {robust_count} of {len(high)} remained significant after adjustment for estimated cell composition, and {depth_retained} after
depth markers were added. A panel chosen without stress or cell-type marker genes still gave macro-F1
{number(ablations.loc['fold_selected_without_markers_or_stress', 'f1_macro'])}. Collection-related genes are therefore enough to separate the groups but not the only genes that do. Because every
healthy sample was a biopsy and every adjacent sample was surgical, the separation
cannot be attributed to field cancerization.

Neither whole-cohort normalization nor array plate explains the separation. With each array normalized against training donors only,
ROC-AUC was {number(development.loc['frozen', 'estimate'])} for selected genes and {number(development.loc['stress_only', 'estimate'])} for stress genes alone. It fell to
{number(development.loc['residualized', 'estimate'])} ({number(development.loc['residualized', 'lower'])}-{number(development.loc['residualized', 'upper'])}) after each gene was regressed on cell-type scores. With each of the {len(plate_auc)} array
plates held out in turn, the lowest ROC-AUC was {number(plate_auc.min())}.

In GSE161023 right-colon mucosa the panel signal was {matched_panel['verdict']}: ROC-AUC {auc_ci(matched_panel)} for {matched_panel['n_crc']} patients with
and {matched_panel['n_control']} without colorectal cancer. With {matched_panel['n_control']} controls and an unverified collection method, this is
neither validation nor evidence that a field effect is absent.

## No open cohort allows the matched comparison

None of the open cohorts we identified compared normal mucosa from patients with active colorectal cancer and from
healthy donors collected by the same recorded method. GSE161023 may contain such samples, but its public record does not
give collection method or detailed diagnosis for each sample. JGAD000785 has endoscopic biopsies from both
groups [@ikuta], but access is controlled and we did not request it. We therefore trained no classifier of
cancer-patient versus healthy mucosa in the second stage. Table 1 lists the cohorts used.

The published gene lists of that study allow only a check of direction. For advanced cancer against healthy donors in the left colorectum,
{int(published['shared_genes'])} listed genes were also measured in GSE44076, and {percent(published['concordance'])} changed in the same direction, against {percent(published['expected_concordance'])} expected
by chance (P = {pval(published['fisher_p'])}). {'None' if published_tier1 == 0 else published_tier1} of the {len(high)} Tier 1 genes was listed. The lists contain only large differences, so this is inconclusive.

{table_one}

## Unmatched collection gives large and inconsistent differences

In two further cohorts with surgical cases and colonoscopy controls, the same scores behaved erratically
(Figure 2). In GSE315715 the stress genes separated {counts('crc_adjacent_vs_healthy_gse315715', ' cancer patients from ')} healthy donors
completely (ROC-AUC {number(perfect['auc'])}, exact 95% interval {perfect_stress}). The five-gene panel gave {number(score('crc_adjacent_vs_healthy_gse315715', 'historical_five_gene')['auc'])} there but {number(score('crc_adjacent_vs_healthy_gse20916', 'historical_five_gene')['auc'])} in GSE20916 [@skrzypczak, @skrzypczakerratum].
The tumor-direction signature was reversed in the first cohort ({number(score('crc_adjacent_vs_healthy_gse315715', 'tumor_direction')['auc'])}) and strongly positive in the second
({number(score('crc_adjacent_vs_healthy_gse20916', 'tumor_direction')['auc'])}). In GSE315715 the 95th percentile for random sets of {len(stress)} genes was {number(score('crc_adjacent_vs_healthy_gse315715', 'stress_genes')['random_p95'])}, so a high value
is weak evidence for any particular gene set. These groups are small and age also differed (ROC-AUC of age alone {number(score('crc_adjacent_vs_healthy_gse315715', 'stress_genes')['age_only_auc'])} and {number(score('crc_adjacent_vs_healthy_gse20916', 'stress_genes')['age_only_auc'])}).

The stress genes are not a pure marker of surgery. They were also higher in adenoma-adjacent than in healthy mucosa
when both were colonoscopy biopsies (ROC-AUC {auc_span('adenoma_adjacent_vs_healthy', 'stress_genes')}).

## Seven of eight primary tests did not show a field signal

{table_two}

The Tier 1 field signature was not shown in any primary comparison (Table 2). Its highest value was in adenoma-adjacent mucosa, where
age alone gave ROC-AUC {number(score('adenoma_adjacent_vs_healthy', 'tier1_field')['age_only_auc'])} and the age-adjusted difference had {ptext(score('adenoma_adjacent_vs_healthy', 'tier1_field')['age_adjusted_p'])}. With 8 to 16 donors per group
these comparisons could reliably detect only large effects, so moderate ones remain possible.

## Mucosa next to the tumor is shifted toward the tumor profile

The tumor-direction signature was supported in GSE97689. The score was higher next to the tumor than at least 20 cm away in
{near_up} of {near_n} patients (mean shift {signed(near['mean_difference'])}, 95% interval {span(near, 'ci_')}; Holm {ptext(near['p_holm'])}). The shift remained after adjustment for stromal, immune and crypt-base
markers ({signed(near['composition_adjusted_effect'])}, {ptext(near['composition_adjusted_p'])}). In GSE90627 the shift from the resection end to 1 cm was {signed(rectum['mean_difference'])}
({span(rectum, 'ci_')}) and was positive in {rectum_up} of {rectum_n} patients (Figure 3A). The Tier 1 signature did not shift clearly in GSE97689 but rose in GSE90627
({signed(rectum_tier1['mean_difference'])}, P = {pval(rectum_tier1['p_two_sided'])}), where only {percent(rectum_tier1['coverage'])} of its genes were measured.

Across {int(agreement['genes']):,} genes the two cohorts agreed on what changes near the tumor (rank correlation {number(agreement['spearman'], 2)}, {ptext(agreement['p_two_sided'])}).
Of 50 Hallmark pathways, bile acid metabolism and Notch signaling were lower near the tumor in both
cohorts at FDR <0.05.

## Bowel position explains part of the gradient

Lower-bowel genes were higher in the near samples of both cohorts (shift {signed(held_near['position_shift'])} in GSE97689 and
{signed(held_rectum['position_shift'])} in GSE90627, both P <0.001). The near and far samples therefore differed in position along the
bowel as well as in distance from the tumor. Patients with a larger position difference also had a larger tumor-direction shift (Figure 3B).

With position held constant, the shift in GSE97689 fell from {signed(near['mean_difference'])} to {signed(held_near['adjusted'])} ({span(held_near, 'adjusted_ci_')}; {ptext(held_near['adjusted_p'])}). In GSE90627 it was
{signed(held_rectum['adjusted'])} ({span(held_rectum, 'adjusted_ci_')}; {ptext(held_rectum['adjusted_p'])}), so the apparent replication disappeared.
The Tier 1 shift in GSE90627 also disappeared ({signed(held_tier1['adjusted'])}; P = {pval(held_tier1['adjusted_p'])}). Almost every patient in GSE90627 had a large position
difference, and that estimate relies on extrapolation.

Stress genes were also higher near the tumor in GSE97689 ({signed(near_stress['mean_difference'])}, {ptext(near_stress['p_two_sided'])}). Adjusting for them alone reduced the shift only slightly in
either cohort ({signed(handling.loc[('near_vs_far_crypts', 'stress_genes'), 'adjusted'])} and {signed(handling.loc[('near_vs_far_rectum', 'stress_genes'), 'adjusted'])}). Adjusting for stress and position together left {signed(both_near['adjusted'])}
({span(both_near, 'adjusted_ci_')}; {ptext(both_near['adjusted_p'])}) in GSE97689 and {signed(both_rectum['adjusted'])} ({span(both_rectum, 'adjusted_ci_')}) in GSE90627 (Figure 3C).

Other checks supported caution about position but did not point to sample errors or stray tumor cells as the
main cause. In 10 polyp-free people the tumor-direction score was lower in the left than in the right colon in all 10
({ptext(left_right['p_two_sided'])}), so normal segments differ in this score. In GSE90627 the score also rose
from the resection end to 5 cm ({signed(steps.loc['n5 minus proximal', 'mean_difference'])}) and from 5 cm to 1 cm ({signed(steps.loc['n1 minus n5', 'mean_difference'])}), as either distance or position would predict. After the tumor profile was removed gene by gene, GSE90627 still correlated with GSE97689 ({number(admixture.loc['tumour profile removed', 'spearman_with_gse97689'], 2)}, {ptext(admixture.loc['tumour profile removed', 'p_two_sided'])}).
Sex-linked genes were consistent within every patient in both cohorts.

## High cross-validated performance did not transfer

For the adenoma/polyp endpoint, the selected model had a cross-validated ROC-AUC of {number(chosen['cv_auc_mean'])} (permutation {ptext(chosen['cv_permutation_p'])})
but only {number(chosen['test_auc'])} ({span(chosen, 'test_ci_')}) in the new cohort, where it called no case positive at its fixed threshold (Table 3).
Ridge regression on pathway scores did better in the new cohort, but the selection rule had not chosen it. Preferring it now would
mean choosing a model by its test result, so we treat it as a hypothesis.

{table_three}

## Tumor detection is a different and easier question

Task C was secondary. In GSE41258 the locked two-gene model's ROC-AUC was {number(external_primary['roc_auc'])} ({external_interval(external_ci, 'roc_auc')}), with
macro-F1 {number(external_primary['f1_macro'])}, balanced accuracy {number(external_primary['balanced_accuracy'])}, sensitivity {number(external_primary['sensitivity'])}
and specificity {number(external_primary['specificity'])} ({normals_correct}/{normals}; 95% CI {external_interval(external_ci, 'specificity')}) at the GSE44076-locked threshold of {number(threshold_row['threshold'], 2)}, which is the primary result.
The probabilities were also miscalibrated, with slope {number(external_primary['calibration_slope'], 2)} and intercept {number(external_primary['calibration_intercept'], 2)} (ideal values 1 and 0).
Ranking therefore transferred, but the operating point did not. In GSE106582 ({int(portable['tumor'])} tumor and
{int(portable['normal'])} mucosa samples) the tumor-direction score gave ROC-AUC {number(portable['auc'])} ({span(portable, 'auc_')}), sensitivity {number(portable['sensitivity'])}
and specificity {number(portable['specificity'])}. The score and cohort differ, so the second result does not improve on the first.
Two sensitivity analyses of GSE41258 do not replace the primary result. A threshold of 0.5 gave specificity {number(external_default['specificity'])}. Normalizing each
array alone, with an L2-penalized model of the same two genes at the locked threshold, gave
{number(single_array['estimate'])} ({number(single_array['lower'])}-{number(single_array['upper'])}). The operating point therefore depends on processing and model as well as on the genes. Both cohorts show that tumor tissue is easy to
recognize. Neither concerns normal-looking mucosa, and GSE41258 cannot
independently validate healthy-versus-adjacent differences.
"""

    discussion = f"""# Discussion

Two features of how tissue is collected can each produce an apparent field signal in public colorectal
data. In GSE44076, collection method is identical to disease status, and stress genes alone nearly
reproduced a classifier with almost perfect internal performance. In the within-patient comparisons, distance from the tumor is
entangled with position along the bowel, and adjusting for position removed the signal in one of
two cohorts. What remains is a gradient toward the tumor profile in GSE97689 that these checks did not explain and that no
independent cohort confirms.

## Relation to earlier work

The confounding is not specific to one dataset. A study of early-onset colorectal cancer reported seven genes raised in patient
mucosa, including FOS, FOSB, EGR1 and VIP [@hongearly]. FOS and VIP are also in our
panel. In that dataset, GSE4107, the public record describes patient samples as surgical and control samples
as colonoscopy biopsies. FOS and EGR1 respond within minutes to stimulation [@tullai], and VIP
marks nerve tissue. Two independent studies with the same design can agree on
the same genes because they share the same collection difference.

This does not show that field effects are absent. A study that took endoscopic biopsies from both healthy people and patients
reported expression differences in normal mucosa of patients with colorectal cancer [@ikuta]. Its design
avoids the main problem described here. Its individual-level data are under controlled access, so we could not test our signatures in it.

Single-cell data do not remove the problem by themselves. When healthy and tumor-adjacent cells are taken from separate
studies, as in a recent comparison that combined several datasets [@raude], study, collection method and disease status can again coincide.

## The within-patient gradient

Comparing two samples from one patient removes differences between people, including age, sex and
genotype. It does not remove differences between places. PRAC1 was the gene that differed most between proximal and distal mucosa
in GSE161023 [@vaughan], and lower-bowel genes rose toward the tumor in both of our cohorts. For a
rectal tumor this is expected, because the proximal resection end usually lies in the colon.

The adjustment has limits in both directions. The marker genes measure position imperfectly, so
some position effect may remain in GSE97689. If a tumor changed the marker genes themselves, the
adjustment would remove real signal. In GSE90627 few patients had near and far samples from similar positions, so the
estimate there is imprecise and does not show that the gradient is absent. The bowel segments in GSE97689 are not in the public
record, and knowing them would resolve much of this uncertainty.

The checks for stress genes and stray tumor cells do not explain the gradient alone. The combined
adjustment left a small shift in GSE97689 with an interval close to zero. We regard it as a lead for a designed study,
not as a demonstrated field effect.

## Lessons for prediction studies

Internal validation protects against overfitting to samples. It does not protect against a label that
means something else. The GSE44076 classifier passed grouped nested cross-validation, bootstrap analysis and
a permutation test of the whole nested procedure, because the label was collection method as much as disease. The adenoma/polyp
classifier shows a second failure: ROC-AUC fell from {number(chosen['cv_auc_mean'])} to {number(chosen['test_auc'])} in a new cohort, and
the interval includes no discrimination. Age alone reached {number(chosen['age_only_test_auc'])} there.

Three inexpensive checks would expose many such problems. Authors can report collection method for each group,
score stress and depth genes as a baseline, and compare results with random gene sets of the same
size.

## What a decisive study needs

A convincing test needs healthy donors and patients with active, untreated cancer sampled by the same
method in the same bowel segment, with collection-to-preservation time and distance from the tumor recorded.
Within patients, near and far samples should come from the same segment, or
healthy donors should be sampled at the same pairs of positions to measure the normal gradient. The number of healthy
donors matters most: with 17 controls and 53 cases, the standard error of an ROC-AUC near 0.5 is about 0.08. Existing collections
could contribute if per-sample collection method and diagnosis were released.
"""

    limitations = f"""# Limitations

**The question changed after the first result.** This study began as a classifier study. The confounding question
was posed after the near-perfect result was known, and no plan was registered. The second-stage protocol
was fixed before scoring, but by the same author who knew the earlier results.

**The primary tests cover related, not identical, questions.** Three of the four comparisons concern adenoma, polyps or
previous cancer. None compares active cancer with healthy donors.

**Groups are small.** Unpaired comparisons had 8 to 16 donors per group, and "not shown" must not be read as "absent".
Age differed between groups in GSE315715 and was not available per sample in GSE76987, GSE23194 or GSE23011. Patient numbers in GSE76987 suggest that the
two groups may have been enrolled at different times.

**Key metadata are missing.** Collection method, bowel segment and treatment are not in the public record of GSE97689.
GSE161023 does not record collection method per sample. Neoadjuvant treatment is not recorded for GSE90627.

**The position analysis is post hoc.** It uses marker genes in place of recorded anatomy and assumes a
linear relation. The deposited GSE90627 matrix is filtered: {percent(rectum['coverage'])} of the tumor-direction genes were measured, but only
{percent(rectum_tier1['coverage'])} of the Tier 1 genes and {percent(score('near_vs_far_rectum', 'stress_genes')['coverage'])} of the stress genes, both below our 80% limit. The Tier 1 result and the stress
adjustment in that cohort are therefore less certain.

**Marker sets are imperfect.** The stress and depth genes are curated lists and can also respond to biology. Bulk tissue
mixes epithelial, stromal and immune cells, and adjustment by marker genes is approximate.

**The search may have missed studies.** Screening relied on repository descriptions, and part of the ArrayExpress result was not
read.

**The tumor benchmarks have their own limits.** GSE41258 lacks one panel gene, had been analyzed before, and showed
low specificity at the fixed threshold. In GSE106582 the sex-linked genes did not fully match the recorded sex (ROC-AUC {number(identity.loc['GSE106582', 'auc_recorded_sex'])}), so a few records or samples may be wrong.

The findings are cross-sectional. They do not establish causation, progression over time or clinical use.
"""

    conclusion = f"""# Conclusion

Much of the apparent field signal in public colorectal data cannot be separated from how and where
tissue was collected. No open cohort we found supports a matched comparison of active cancer with healthy mucosa,
and the signature derived from the confounded comparison was not shown in any primary test. Mucosa next to the tumor was shifted toward the tumor profile in {near_up} of {near_n} patients, but bowel position
explained part of this and removed the apparent replication. The data neither establish nor exclude field cancerization and do
not support a diagnostic panel. Progress now depends on matched collection and recorded anatomy more than on
better classifiers.
"""

    availability = """# Data and code availability

All expression data are public in NCBI Gene Expression Omnibus (https://www.ncbi.nlm.nih.gov/geo/) under accessions GSE44076, GSE41258,
GSE161023, GSE97689, GSE90627, GSE315715, GSE76987, GSE23194, GSE23011, GSE20916 and
GSE106582. JGAD000785 requires an approved application and was not accessed. Hallmark gene sets are from
MSigDB 7.5.1 (CC BY 4.0).

Code, configuration, the cohort registry, the fixed protocol with its hashes, per-donor scores and result
tables are available at https://github.com/qurbaneliii/colorectal-field-cancerization. Raw
archives and large intermediate matrices are not stored in Git. The historical GSE44076 and GSE41258 archive files were
no longer available, so byte identity with the first run could not be confirmed; the current
archives are pinned separately in the reproduction audit.
"""

    author_contributions = (ROOT / "config/manuscript/author_contributions.md").read_text(encoding="utf-8")
    funding = (ROOT / "config/manuscript/funding.md").read_text(encoding="utf-8")
    conflicts = (ROOT / "config/manuscript/conflicts_of_interest.md").read_text(encoding="utf-8")
    acknowledgments = """# Acknowledgments

The author thanks the patients and investigators behind the public datasets used here, and
the maintainers of GEO, Bioconductor and the open-source scientific Python ecosystem.
"""

    references = {
        "hawthorn": (
            "Hawthorn L, Lan L, Mojica W. Evidence for field effect cancerization in colorectal cancer. Genomics. 2014;103(2-3):211-221. doi: 10.1016/j.ygeno.2013.11.003. PMID: 24316131."
        ),
        "sanz": (
            "Sanz-Pamplona R, Berenguer A, Cordero D, Molleví DG, Crous-Bou M, Sole X, et al. Aberrant gene expression in mucosa adjacent to tumor reveals a molecular crosstalk in colon cancer. Mol Cancer. 2014;13:46. doi: 10.1186/1476-4598-13-46. PMID: 24597571."
        ),
        "sheffer": (
            "Sheffer M, Bacolod MD, Zuk O, Giardina SF, Pincas H, Barany F, et al. Association of survival and disease progression with chromosomal instability: a genomic exploration of colorectal cancer. Proc Natl Acad Sci U S A. 2009;106(17):7131-7136. doi: 10.1073/pnas.0902232106. PMID: 19359472."
        ),
        "aran": (
            "Aran D, Camarda R, Odegaard J, Paik H, Oskotsky B, Krings G, et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. Nat Commun. 2017;8:1077. doi: 10.1038/s41467-017-01027-z. PMID: 29057876."
        ),
        "rma": (
            "Irizarry RA, Bolstad BM, Collin F, Cope LM, Hobbs B, Speed TP. Summaries of Affymetrix GeneChip probe level data. Nucleic Acids Res. 2003;31(4):e15. doi: 10.1093/nar/gng015. PMID: 12582260."
        ),
        "limma": (
            "Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43(7):e47. doi: 10.1093/nar/gkv007. PMID: 25605792."
        ),
        "bh": (
            "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289-300. doi: 10.1111/j.2517-6161.1995.tb02031.x."
        ),
        "glmnet": (
            "Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. J Stat Softw. 2010;33(1):1-22. doi: 10.18637/jss.v033.i01. PMID: 20808728."
        ),
        "sklearn": (
            "Pedregosa F, Varoquaux G, Gramfort A, Michel V, Thirion B, Grisel O, et al. Scikit-learn: machine learning in Python. J Mach Learn Res. 2011;12:2825-2830."
        ),
        "varma": (
            "Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics. 2006;7:91. doi: 10.1186/1471-2105-7-91. PMID: 16504092."
        ),
        "roberts": (
            "Roberts DR, Bahn V, Ciuti S, Boyce MS, Elith J, Guillera-Arroita G, et al. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. Ecography. 2017;40(8):913-929. doi: 10.1111/ecog.02881."
        ),
        "calibration": (
            "Van Calster B, Nieboer D, Vergouwe Y, De Cock B, Pencina MJ, Steyerberg EW. A calibration hierarchy for risk models was defined: from utopia to empirical data. J Clin Epidemiol. 2016;74:167-176. doi: 10.1016/j.jclinepi.2015.12.005. PMID: 26772608."
        ),
        "tripodai": (
            "Collins GS, Moons KGM, Dhiman P, Riley RD, Beam AL, Van Calster B, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. BMJ. 2024;385:e078378. doi: 10.1136/bmj-2023-078378. PMID: 38626948."
        ),
        "tripodaierratum": (
            "TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods [Correction]. BMJ. 2024;385:q902. doi: 10.1136/bmj.q902. PMID: 38636956."
        ),
        "aqm": (
            "Kauffmann A, Gentleman R, Huber W. arrayQualityMetrics—a Bioconductor package for quality assessment of microarray data. Bioinformatics. 2009;25(3):415-416. doi: 10.1093/bioinformatics/btn647. PMID: 19106121."
        ),
        "mcp": (
            "Becht E, Giraldo NA, Lacroix L, Buttard B, Elarouci N, Petitprez F, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biol. 2016;17:218. doi: 10.1186/s13059-016-1070-5. PMID: 27765066."
        ),
        "mcperratum": (
            "Becht E, Giraldo NA, Lacroix L, Buttard B, Elarouci N, Petitprez F, et al. Erratum to: Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biol. 2016;17(1):249. doi: 10.1186/s13059-016-1113-y. PMID: 27908289."
        ),
        "clusterprofiler": (
            "Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS. 2012;16(5):284-287. doi: 10.1089/omi.2011.0118. PMID: 22455463."
        ),
        "reactome": (
            "Jassal B, Matthews L, Viteri G, Gong C, Lorente P, Fabregat A, et al. The Reactome pathway knowledgebase. Nucleic Acids Res. 2020;48(D1):D498-D503. doi: 10.1093/nar/gkz1031. PMID: 31691815."
        ),
        "tullai": (
            "Tullai JW, Schaffer ME, Mullenbrock S, Sholder G, Kasif S, Cooper GM. Immediate-early and delayed primary response genes are distinct in function and genomic architecture. J Biol Chem. 2007;282(33):23981-23995. doi: 10.1074/jbc.M702044200. PMID: 17575275."
        ),
        "vaughan": (
            "Vaughan-Shaw PG, Timofeeva M, Ooi LY, Svinti V, Grimes G, Smillie C, et al. Differential genetic influences over colorectal cancer risk and gene expression in large bowel mucosa. Int J Cancer. 2021;149(5):1100-1108. doi: 10.1002/ijc.33616. PMID: 33937989."
        ),
        "factors": (
            "Vaughan-Shaw P, Ooi L, Timofeeva M, Grimes G, Din F, Farrington S, et al. Factors influencing patterns of gene expression in large bowel mucosa. bioRxiv [Preprint]. 2022. doi: 10.1101/2022.08.30.505238."
        ),
        "guo": (
            "Guo H, Zeng W, Feng L, Yu X, Li P, Zhang K, et al. Integrated transcriptomic analysis of distance-related field cancerization in rectal cancer patients. Oncotarget. 2017;8(37):61107-61117. doi: 10.18632/oncotarget.17864. PMID: 28977850."
        ),
        "hongcrypt": (
            "Hong Y, Liew SC, Thean LF, Tang CL, Cheah PY. Human colorectal cancer initiation is bidirectional, and cell growth, metabolic genes and transporter genes are early drivers of tumorigenesis. Cancer Lett. 2018;431:213-218. doi: 10.1016/j.canlet.2018.06.005. PMID: 29885515."
        ),
        "hongearly": (
            "Hong Y, Ho KS, Eu KW, Cheah PY. A susceptibility gene set for early onset colorectal cancer that integrates diverse signaling pathways: implication for tumorigenesis. Clin Cancer Res. 2007;13(4):1107-1114. doi: 10.1158/1078-0432.CCR-06-1633. PMID: 17317818."
        ),
        "balounova": (
            "Balounova K, Uttarilli A, Horak J, Makajevova V, Sojka L, Simsa J, et al. CEMIP1 and TACSTD2 as circulating mRNA biomarkers for early detection and tumor burden assessment in colorectal neoplasia. Mol Med. 2026;32(1):241. doi: 10.1186/s10020-026-01537-x. PMID: 42350952."
        ),
        "kanth": (
            "Kanth P, Bronner MP, Boucher KM, Burt RW, Neklason DW, Hagedorn CH, et al. Gene signature in sessile serrated polyps identifies colon cancer subtype. Cancer Prev Res (Phila). 2016;9(6):456-465. doi: 10.1158/1940-6207.CAPR-15-0363. PMID: 27026680."
        ),
        "skrzypczak": (
            "Skrzypczak M, Goryca K, Rubel T, Paziewska A, Mikula M, Jarosz D, et al. Modeling oncogenic signaling in colon tumors by multidirectional analyses of microarray data directed for maximization of analytical reliability. PLoS One. 2010;5(10):e13091. doi: 10.1371/journal.pone.0013091. PMID: 20957034."
        ),
        "skrzypczakerratum": (
            "Skrzypczak M, Goryca K, Rubel T, Paziewska A, Mikula M, Jarosz D, et al. Correction: Modeling oncogenic signaling in colon tumors by multidirectional analyses of microarray data directed for maximization of analytical reliability. PLoS One. 2010;5(12). doi: 10.1371/annotation/8c585739-a354-4fc9-a7d0-d5ae26fa06ca."
        ),
        "ikuta": (
            "Ikuta S, Saito Y, Takata S, Nakatani Y, Nagatomo I, Shiba S, et al. Variability in non-tumor areas of colorectal cancer patients as revealed by endoscopic intestinal step biopsies. Mol Cancer. 2024;23(1):249. doi: 10.1186/s12943-024-02159-9. PMID: 39511621."
        ),
        "raude": (
            "Raude P, Batmaz OM, Sundaram SM, Parpoulas C, Wang X, Aggrey Fynn J, et al. Challenging the control through a single-cell perspective on normal adjacent tissue in colorectal cancer. iScience. 2026;29(6):115671. doi: 10.1016/j.isci.2026.115671. PMID: 42325264."
        ),
        "hallmark": (
            "Liberzon A, Birger C, Thorvaldsdóttir H, Ghandi M, Mesirov JP, Tamayo P. The Molecular Signatures Database (MSigDB) hallmark gene set collection. Cell Syst. 2015;1(6):417-425. doi: 10.1016/j.cels.2015.12.004. PMID: 26771021."
        ),
    }

    figure_legends = f"""# Figure legends

**Figure 1. Collection-related genes nearly reproduce the classifier in GSE44076.** Macro-F1 for separating surgical-margin mucosa of
98 cancer patients from colonoscopy biopsies of 50 healthy donors, using the same donor-grouped outer
folds. The top row is the mean over outer folds of the nested selection policy; the other rows pool the held-out
predictions. The axis starts at 0.5. File: `confounding_internal_proxies`.

**Figure 2. Scores behave differently when collection method is matched.** ROC-AUC with 95% donor bootstrap intervals for four scores in five
comparisons. Orange squares: all cases surgical and all controls from colonoscopy, so the value cannot be attributed to
disease. Blue circles: same recorded method in both groups. The vertical dashed line marks no discrimination.
The stress genes completely separated the {counts('crc_adjacent_vs_healthy_gse315715', ' cancer and ')} healthy samples of GSE315715. A bootstrap then has zero width, because every
resample is also separated, so the dashed bar shows an exact interval instead ({perfect_stress}): the Clopper-Pearson interval for
{perfect_pairs} of {perfect_pairs} case-control pairs that share no sample. It uses only those pairs and is conservative.
Numbers of cases and controls are given in the row labels. File: `confounding_method_contrast`.

**Figure 3. The within-patient gradient and bowel position.** (A) Difference in tumor-direction score between mucosa near the
tumor and far from it, one point per patient; bars show means. (B) The same difference against the difference in
lower-bowel genes, with least-squares lines. (C) Mean shift before adjustment, and the expected shift when the
near-far difference in stress genes, bowel position or both is zero, with 95% intervals (bootstrap before adjustment, least squares after). Near and far are next to the tumor and at least 20 cm away in
GSE97689, and 1 cm away and the proximal resection end in GSE90627. Panels B and C are post hoc. File: `confounding_gradient_position`.

## Supplementary figures

**Figure S1. First-stage objectives and dataset roles.** GSE44076 (246 HG-U219 arrays;
50 healthy, 98 adjacent-normal, 98 tumor) was used for first-stage Task B development,
supporting Task A, and Task C development; GSE41258 supplies {external_arrays}
eligible HG-U133A patient-tissue arrays for secondary tumor-normal evaluation.
Arrows distinguish inference, internal validation, and external transfer; no
error bars or statistical tests are used. Abbreviations: CV, cross-validation. File: `study_objectives_and_dataset_roles`.

**Figure S2. Sample inclusion flow.** Audited GEO arrays, tissue classes, paired
structure, exclusions, and the {external_patients}-patient external estimand are
shown. Counts follow CEL/metadata reconciliation; no inferential test or interval
is displayed. File: `sample_count_flowchart`.

**Figure S3. Raw-array quality control.** Arrays flagged by arrayQualityMetrics (AQM) and by the custom
checks, then boxplots, relative log expression and MA plots (first six arrays) for each cohort, and NUSE for GPL96. All
are based on CEL files processed by RMA within each cohort. Samples required
two severe independent custom failures for exclusion; PCA separation alone did
not qualify. NUSE, normalized unscaled standard error; RLE, relative log expression.
Files: `raw_array_qc_summary`, `GSE44076_post_rma_boxplot`, `GSE41258_post_rma_boxplot`, `GSE44076_rle`, `GSE41258_rle`, `GSE44076_ma_diagnostic`, `GSE41258_ma_diagnostic`, `GSE41258_nuse`.

**Figure S4. Pre- and post-RMA signal distributions.** Semi-transparent density
curves represent every array in GSE44076 (n=246) and GSE41258 (n=390), before and
after cohort-specific RMA. Curves are descriptive; no hypothesis test or error
bar is used. RMA, robust multi-array average.
Files: `GSE44076_pre_rma_density_all_arrays`, `GSE44076_post_rma_density_all_arrays`, `GSE41258_pre_rma_density_all_arrays`, `GSE41258_post_rma_density_all_arrays`.

**Figure S5. PCA, correlation, and clustering.** Unsupervised views use RMA
gene-expression values; the PCA plots are colored by audited tissue class. PCA was a
diagnostic and not an exclusion criterion; no confidence intervals are shown.
Files: `GSE44076_pca`, `GSE41258_pca`, `GSE44076_sample_correlation`, `GSE41258_sample_correlation`, `GSE44076_hierarchical_clustering`, `GSE41258_hierarchical_clustering`.

**Figure S6. Adjacent-normal versus healthy differential expression.** Volcano
plots show U0 tissue-only and U1 age/sex-adjusted limma estimates for {tested_genes:,} genes
from 98 adjacent-normal and 50 healthy samples. Dashed lines mark BH FDR 0.05 and
absolute log2 fold change 0.5; red points satisfy both. BH, Benjamini-Hochberg.
Files: `unadjusted_adjacent_vs_healthy_volcano`, `adjusted_adjacent_vs_healthy_volcano`.

**Figure S7. Unadjusted-adjusted concordance.** Each point is one gene; axes show
U0 and U1 log2 fold changes from the same 148 GSE44076 samples. The diagonal is
identity. The reported Pearson coefficient is descriptive; no error bars are used.
File: `unadjusted_vs_adjusted_field_logfc`.

**Figure S8. Paired tumor versus adjacent-normal differential expression.** limma
patient fixed effects compare 98 complete pairs (196 arrays). Thresholds are BH
FDR 0.05 and absolute log2 fold change 0.5; no longitudinal interpretation is made.
File: `paired_tumor_vs_adjacent_volcano`.

**Figure S9. High-confidence field signature and gene distributions.** Heatmap
and representative distributions use GSE44076 RMA expression across 50 healthy,
98 adjacent-normal, and 98 tumor arrays. Tier 1 status comes from the configured
multi-evidence rule, not clustering; group summaries are cross-sectional.
Files: `final_field_signature_heatmap`, `top_field_gene_group_distributions`.

**Figure S10. Tissue composition and evidence tiers.** MCP-counter 1.2.0 scores
for eight immune and two stromal populations are compared between 50 healthy and
98 adjacent-normal samples by the recorded two-group test with BH correction.
Boxplots show medians and interquartile ranges; whiskers follow the standard
1.5-IQR definition. Tier bars count genes after U0/U1/U2, QC, subgroup,
preprocessing, trajectory, and composition checks.
Files: `tissue_composition_by_group`, `field_gene_evidence_tier_summary`.

**Figure S11. Pathway enrichment.** Nonredundant GO Biological Process and
Reactome terms are shown for high-confidence and composition-stratified field
sets. Bar length is -log10 BH FDR. Over-representation used the tested mapped
gene universe; ranked panels are explicitly labeled separately.
File: `high_confidence_field_enrichment`.

**Figure S12. Overview of the classification results.** ROC-AUC, sensitivity and specificity with 95% intervals. Filled circles are
held-out folds in GSE44076 and open diamonds are other cohorts. Task A shows the macro-average of one class against the rest.
Task B in GSE44076 and GSE4107 is confounded: healthy samples were biopsies and adjacent samples were surgical. Matched collection in
GSE161023 is assumed, not recorded. Scores and cutoffs differ between rows, so the rows are not a ranking. {interval_note}
File: `evaluation_overview`.

**Figure S13. Held-out folds of every model.** Each point is the macro-F1 of one of 15 held-out folds (three repeats of
five donor-grouped folds) in GSE44076; bars are means. The folds share donors across repeats, so their spread is not a confidence
interval. Shading marks Task B, whose class is also the collection method. File: `evaluation_models_by_fold`.

**Figure S14. Task B under each confounding check.** Large markers are pooled held-out results and small points are single folds.
All rows remain confounded by collection method, because every healthy sample was a biopsy and every adjacent sample was surgical.
The dashed line is a model given demographics and no genes (macro-F1 {demographic_f1}). Intervals for sensitivity and specificity are
exact (Clopper-Pearson) and treat the panel as fixed; none is given for macro-F1. File: `evaluation_task_b_confounding`.

**Figure S15. Task B scores in three cohorts.** One point per person; bars are medians. (A) Held-out probabilities in GSE44076.
(B) A four-gene refit in GSE4107. (C) A mean of within-sample ranks in GSE161023, for which no cutoff was set. A and B compare
biopsies with surgical samples and are confounded by collection method. The three scores are different quantities, so their levels cannot be
compared between panels. {interval_note} File: `evaluation_task_b_transfer`.

**Figure S16. Compact-panel selection for Tasks B and C.** Points show mean untouched
outer-fold macro-F1 and bars show outer-fold standard deviation for candidate
panel sizes. Panel size was selected only inside grouped inner CV using the
configured performance and Brier-loss tolerances. Files: `task_b_panel_size_performance`, `task_c_panel_size_performance`.

**Figure S17. Feature stability in Task C.** Feature frequency divides
by all 15 repeat-fold opportunities; strict stability requires frequency >=0.65
and sign consistency >=0.80. File: `stable_feature_coefficient_plot_task_c`.

**Figure S18. Task C in GSE41258.** The two-gene rank model with its cutoff locked in GSE44076, in {external_arrays} samples
from {external_patients} patients. (A) ROC curve. (B) Precision-recall curve; the dashed line is the share of tumors. (C) Observed tumor fraction in
ten equal-width score bins, with exact intervals and the number of samples; the intervals ignore that some patients gave two samples.
(D) All scores. (E) Calls at the locked cutoff. Other intervals are 95% patient-cluster bootstrap intervals from 1,000 draws. File: `evaluation_task_c_external`.

**Figure S19. Sensitivity and specificity at every cutoff.** The same model in held-out GSE44076 samples (A) and in GSE41258 (B).
Markers show the cutoff of {number(threshold_row['threshold'], 2)}, locked in GSE44076, with 95% intervals. GSE41258 was not used to choose a cutoff,
and no better cutoff is proposed from it. File: `evaluation_threshold_transfer`.

**Figure S20. Nested permutation test.** Mean macro-F1 of the held-out folds after the labels were shuffled 1,000 times and the whole
nested selection was repeated. The line is the result with true labels. P = 0.000999 is the smallest value that 1,000 permutations can give.
For Task B the test shows that the classes differ, not why: collection method differs with them. File: `evaluation_permutation_null`.

**Figure S21. External patient-structure and signature-intersection sensitivity.**
The primary analysis (one array per patient and tissue) is compared with all arrays and with one array per
patient, all at the locked threshold of 0.41. The intersection identifies {', '.join(common_task_c)}
as present on GPL96 and {task_c_genes[0]} as missing. No external result influenced
gene, representation, panel-size, or threshold selection. Files: `external_patient_structure_sensitivity`, `signature_intersection`.
"""

    supplementary = f"""# Supplementary materials

This supplement gives the full methods and results of the first-stage analysis. In it, "field"
gene tiers are names for a surgical-versus-biopsy contrast and do not imply that a field effect was shown.
Figures S1 to S21 accompany it.

## Supplementary methods

### Cohort definitions

This retrospective secondary analysis used public Affymetrix data. GSE44076 on
GPL13667 contained 246 audited arrays: 50 healthy-donor mucosa, 98
adjacent-normal mucosa, and 98 tumors from the same 98 cancer patients [@sanz].
Healthy donors received unique donor IDs; paired tumor and adjacent samples
shared patient IDs. GSE41258 on GPL96 contained 390 deposited arrays [@sheffer]. The
external endpoint retained one canonical sample per patient and tissue after
excluding non-primary lesions and designated technical replicates, yielding
{external_arrays} arrays from {external_patients} patients ({int(external_primary['normal_colon_arrays'])}
normal-colon and {int(external_primary['primary_tumor_arrays'])} primary-tumor
arrays); {external_both} patients contributed both tissues. No cross-platform
normalization or pooled fitting was performed.

### Raw-data audit, preprocessing, and quality control

CEL membership was reconciled to GEO accessions and platform CDFs before
analysis. GSE44076 was processed with the `oligo` route appropriate to HG-U219;
GSE41258 used the `affy` route appropriate to HG-U133A. Each cohort was
background corrected, quantile normalized, and summarized independently using
robust multi-array average [@rma]. Probe sets were mapped to gene symbols using
platform-specific annotation; ambiguous mappings and collapse rules are retained
in supplementary mapping tables.

Quality assessment comprised pre/post-RMA all-array density distributions,
boxplots, relative log expression, MA diagnostics, PCA, sample correlations,
hierarchical clustering, robust sample median/IQR diagnostics, and executed
arrayQualityMetrics reports [@aqm]. For GPL96, probe-level models supplied NUSE;
no surrogate NUSE was generated for the oligo platform. A sample could be
excluded only after at least two independent severe custom technical failures;
PCA separation alone was never sufficient. Borderline arrays remained in the
primary analysis and were removed only in a labeled sensitivity analysis.

### Differential expression and field-gene evidence

Gene-wise linear models were fit with limma empirical Bayes moderation [@limma]. For
adjacent-normal versus healthy tissue, U0 included tissue only, U1 included
tissue, continuous age, and sex, and U2 additionally included left/right
location. Stage was not added because it is structurally undefined for healthy
donors. The paired tumor-versus-adjacent model used patient fixed effects and a
tissue coefficient. All design matrices and coefficient names were audited for
full rank. P values were adjusted by the Benjamini-Hochberg procedure [@bh]; the
main reporting threshold was FDR <0.05 and absolute log2 fold change >=0.5.

Tier 1 high-confidence field genes required strong U1 evidence (FDR <0.01 and
absolute adjusted log2 fold change >=1), consistent U0/U1 direction, U2 support,
at least 80% sample-direction consistency, deposited-matrix support, QC-exclusion
robustness, consistent direction in adequately represented age/sex/location
strata, and a field-compatible three-group trajectory. Tier 2 genes were labeled
provisional. Model coefficients did not define biological evidence tiers.

### Composition, stress, and enrichment sensitivity

MCP-counter 1.2.0 estimated eight immune and two stromal population scores from
human gene symbols [@mcp, @mcperratum]. The U3 sensitivity model added two composition principal
components learned from these scores. Genes retaining significance and direction
were called composition robust; attenuation was reported rather than interpreted
as proof of cell-intrinsic or cell-extrinsic causality. A 24-gene literature-based
immediate-early/stress set [@tullai] was audited against measured symbols and removed
in a sensitivity enrichment analysis.

GO Biological Process and Reactome analyses used `clusterProfiler` [@clusterprofiler] and the
Reactome knowledgebase [@reactome]. Over-representation analyses used the tested mapped
gene universe, direction-specific gene sets, and BH correction. Ranked analyses
used signed limma statistics. Redundant GO terms were reduced by semantic
similarity; every output records the set, direction, database, universe, and
analysis type.

### Post hoc acquisition-proxy analysis

After the primary results were known, we tested whether plausible markers of
specimen collection carry the Task B signal. Fixed-feature logistic models used
the same grouped outer splits. Predictors were the 24 stress genes, 16 smooth-muscle
and enteric-neural markers of bowel-wall depth, each panel gene alone, and 200
random panels of equal size. Marker scores were also compared with tumor, which is
a surgical specimen. Tier 1 genes were re-tested after adding depth and stress scores
to the composition model by ordinary least squares. For Task C, single genes were
ranked on GSE44076 and scored once on GSE41258. These analyses were exploratory,
and no model or threshold was changed because of them. Array plates were read
from the CEL headers.

### Exploratory matched-collection check

GSE161023 [@vaughan] contains Illumina HumanHT-12 v4 profiles of normal mucosa from patients with
and without colorectal cancer. A written plan fixed the samples, score, statistic
and decision rule after the GSE44076 results were known and, by the author's account,
before any GSE161023 expression value was opened. It was not registered. Open details were fixed and hashed before the CRC
comparison. Only right-colon samples with known cancer status were used, because a
related preprint describes sampling by surgical stripping of resected specimens or by rectal
biopsy [@factors]. Collection method is not recorded per sample, so matching is
assumed. The score was the mean within-sample percentile rank of the locked panel
genes, signed by their GSE44076 direction, with no refitting and no threshold.
A signal required a stratified bootstrap interval above 0.5 and an ROC-AUC above the 95th
percentile of 1,000 random panels. Tier 1 directions were compared with labels permuted within batch
after adjustment for age, sex, and batch.

### Predictive modeling and internal validation

In the first stage, Task B (healthy versus adjacent-normal) was the primary predictive endpoint;
Task C (tumor versus adjacent-normal) was secondary; Task A was supporting.
Elastic Net logistic regression [@glmnet] was designated as the primary interpretable model,
with calibrated linear SVM and random forest comparators. All scaling, variance
filtering, univariate selection, residualization, hyperparameter tuning, feature
ranking, and compact-panel selection occurred within training partitions for
the nested CV analyses. RMA normalized and summarized each entire cohort before
splitting. Internal estimates therefore describe cohort-processed expression
and do not estimate performance after frozen-reference preprocessing of a new
array. For the SVM comparator, variance filtering, supervised selection and
scaling were refitted separately inside each group-disjoint calibration training
partition. Sigmoid calibration used the corresponding held-out groups. Every
fitted classifier weighted the classes inversely to their size.

Internal performance used three deterministic repetitions of five-fold outer
cross-validation with donor/patient groups kept intact. Four-fold grouped inner
cross-validation selected hyperparameters and panel size from candidates 3, 5,
10, 15, and 20 plus the fold-specific nonzero model. The smallest panel within
the configured macro-F1 tolerance, balanced-accuracy floor, and Brier-loss limit
was selected. Outer-fold means and variability describe model-building-policy
performance; patient/donor bootstrap intervals of sample-aggregated repeated OOF
predictions describe a separate estimand. These intervals are conditional on the
fitted models. They have no width when no error occurs, so counts with exact
Clopper-Pearson 95% intervals are given for per-class recall, with each donor counted once.
No interval covers confounding or transport to a new cohort. Calibration was assessed with curves,
Brier score, log loss, intercept, and slope where estimable [@calibration].

Stability used all repeat-fold opportunities in its denominator. A gene was
strictly stable only with selection frequency >=0.65 and sign consistency >=0.80;
compact-consensus and exploratory labels were reported separately. Null tests
were task-specific: Task A held healthy labels fixed while permuting the
tumor/adjacent component, Task B permuted group-level healthy/adjacent labels,
and Task C exchanged tumor/adjacent labels within patients. Each used 1,000
permutations of one model: an Elastic Net on one set of five outer folds, with
the most frequent hyperparameters from the observed-label nested analysis. Folds
and hyperparameters were not chosen again for permuted labels, and no compact
panel was selected. These p values therefore do not test the nested panel
policy, and reusing choices made with the observed labels can make them too small.
A second test for Tasks B and C therefore repeated the whole nested policy for each of
{nested_iterations:,} permutations: outer folds, tuning, gene ranking, panel-size selection and
refitting. Its number of permutations was fixed before the run.

### Locked Task C threshold and external evaluation

The Task C panel and probability threshold were derived without GSE41258 labels.
Within-sample percentile ranks were computed over the label-independent common
gene universe. Repeated grouped GSE44076 OOF probabilities used a signature and
hyperparameters previously selected on all development samples. Scores were
averaged across repeats by sample. The development threshold maximized balanced
accuracy on these same scores, with ties
resolved toward 0.5 and then the lower threshold. Because {task_c_genes[0]} was
absent from GPL96, the exact three-gene serialized primary model was not directly
transportable. A distinct two-gene refit using {', '.join(common_task_c)} and
GSE44076 outcomes was serialized and labeled as a transport refit. External
labels were used for evaluation of the locked model and threshold.

This analysis was not preregistered. GSE41258 had already been analyzed in an
earlier version of this work, with one array per patient and a threshold of 0.5.
The current external estimand, threshold rule, panel-size candidates, and Tier 1
rule were set after those results existed. The primary estimand used
all canonical patient-tissue rows and patient-cluster bootstrap intervals (1,000
replicates); one-array-per-patient and threshold 0.5 were sensitivities.

## Supplementary results

### Cohort and raw-CEL audit

All 246 expected GSE44076 CEL files were reconciled to 50 healthy donors and 98
complete tumor-adjacent patient pairs. All 390 expected GSE41258 CEL files were
reconciled to metadata and GPL96. The external primary analysis included
{external_arrays} canonical patient-tissue arrays from {external_patients}
patients; the patient identifier, tissue role, and exclusions remain available
for every row.

### Raw-array quality control

All-array pre/post-RMA densities replaced the previous single-array diagnostic.
arrayQualityMetrics completed for both cohorts and produced
{int(qc.loc['GSE44076', 'aqm_report_files'])} and
{int(qc.loc['GSE41258', 'aqm_report_files'])} retained report files,
respectively. It flagged {int(qc.loc['GSE44076', 'aqm_flagged_any'])}/246 and
{int(qc.loc['GSE41258', 'aqm_flagged_any'])}/390 arrays on at least one criterion.
No array met two severe custom failure criteria, so no primary exclusion changed.
GSE41258 NUSE medians ranged from {number(qc.loc['GSE41258', 'nuse_minimum_median'])}
to {number(qc.loc['GSE41258', 'nuse_maximum_median'])}. The single custom-QC
borderline GSE44076 array was retained; excluding it changed U1 significant genes
from {de_count('U1_age_sex_adjusted', 'adjacent_vs_healthy'):,} to
{de_count('U1_age_sex_adjusted_qc_sensitivity', 'adjacent_vs_healthy'):,}, with
the full comparison in `results/tables/qc_exclusion_sensitivity.csv`.

### Differential expression and covariate sensitivity

At FDR <0.05 and absolute log2 fold change >=0.5, U0 identified
{de_count('U0_unadjusted', 'adjacent_vs_healthy'):,} adjacent-versus-healthy
genes, U1 identified {de_count('U1_age_sex_adjusted', 'adjacent_vs_healthy'):,},
and U2 identified {de_count('U2_age_sex_location_adjusted', 'adjacent_vs_healthy'):,}.
All designs were full rank. The patient-fixed-effect tumor-versus-adjacent
contrast identified {de_count('P_patient_fixed_effect', 'tumor_vs_adjacent'):,}
genes. These contrasts describe cross-sectional group differences and paired
tumor differences; they do not establish temporal progression.

Evidence integration yielded {len(high)} Tier 1 high-confidence and
{len(provisional):,} Tier 2 provisional field-associated genes. The complete
gene-level table preserves adjusted estimates, subgroup direction, preprocessing
agreement, QC sensitivity, trajectory, composition status, and evidence score.

### Tissue composition and stress sensitivity

{robust_count}/{len(high)} ({100 * robust_count / len(high):.1f}%) high-confidence
genes remained composition robust and {sensitive_count} were composition
sensitive. MCP-counter scores differed most strongly for fibroblasts
(adjusted adjacent-minus-healthy {number(composition.loc[composition['population'].eq('Fibroblasts'), 'adjusted_difference'].iloc[0])})
and endothelial cells ({number(composition.loc[composition['population'].eq('Endothelial cells'), 'adjusted_difference'].iloc[0])}),
with BH FDR values {float(composition.loc[composition['population'].eq('Fibroblasts'), 'adjusted_p_value'].iloc[0]):.2e}
and {float(composition.loc[composition['population'].eq('Endothelial cells'), 'adjusted_p_value'].iloc[0]):.2e}.
This attenuation indicates substantial microenvironmental contribution but does
not distinguish altered cell abundance from altered expression within cells.
The curated set contained {len(stress)} genes, {int(stress['present_in_tested_matrix'].sum())}
were measured, and {stress_flagged} overlapped Tier 1; {len(stress_free)} Tier 1
genes remained after removal. A further {len(stress_tier2)} were in Tier 2,
including {', '.join(gene for gene in panel_stress if gene in stress_tier2) or 'no panel gene'}.

MCP-counter does not measure smooth muscle or enteric nerve. Adding scores for
both to the age, sex, and composition model left {depth_retained}/{len(high)} Tier 1 genes
significant in the same direction, and adding the stress score left {handling_retained}/{len(high)}.
Array plate did not explain the contrast: {plates['plate_barcode'].nunique()} plates were balanced
across tissue classes, and {int(signature_models.loc['age_sex_plate', 'high_confidence_retained'])}/{len(high)} genes were
retained after plate adjustment.

### Biological enrichment

High-confidence upregulated genes were enriched for extracellular matrix
organization, ECM degradation, proteoglycans, collagen degradation, and
regulation of insulin-like growth-factor transport. Composition-robust and
composition-sensitive subsets both retained ECM themes, supporting a mixed
epithelial/microenvironmental interpretation. Provisional downregulated genes
were enriched for fatty-acid, organic-acid, and small-molecule catabolism,
whereas provisional upregulated genes included angiogenesis and cell-substrate
adhesion. The three-gene Task C panel produced exploratory hyaluronan-related
terms; these small-set results are descriptive, not mechanistic evidence.

### Internal predictive performance

Task A was supporting. The Elastic Net donor/patient-bootstrap median and
interval were {interval(task_a_ci, 'f1_macro')} for aggregated OOF macro-F1 and
{interval(task_a_ci, 'roc_auc_ovr_macro')} for multiclass ROC-AUC.

Task B was primary in the first stage and is now a retired predictor, kept as a negative benchmark. The nested panel policy selected a median of
{int(task_b_nested['effective_gene_count_median'])} genes and produced mean
outer-fold macro-F1 {number(task_b_nested['outer_fold_macro_f1_mean'])} (fold SD
{number(task_b_nested['outer_fold_macro_f1_sd'])}). The final panel was
{', '.join(task_b_genes)}. After averaging the three repeats, so that each donor counts once, correct
calls were {exact_text('task_b_field_effect', 'adjacent_normal')} for adjacent-normal and
{exact_text('task_b_field_effect', 'healthy')} for healthy samples. ROC-AUC was also
{number(task_b_ci.set_index('metric').loc['roc_auc', 'median'])}. No bootstrap interval is given for these values, because resampling
error-free predictions cannot show any variation. Donor-bootstrap medians and
intervals were {interval(task_b_ci, 'brier_score')} for the Brier score and
{interval(task_b_ci, 'log_loss')} for log loss. {interval_scope}
With the final panel held fixed, macro-F1 was {number(adjusted['f1_macro'])} after composition and demographic adjustment.
{stability_sentence}

Simple acquisition proxies performed almost as well as the panel. The stress genes
alone gave {proxy('handling_stress_genes')}; depth markers gave
{proxy('sampling_depth_genes')}; VIP alone gave {proxy('single_gene:VIP')}; and FOS
alone gave {proxy('single_gene:FOS')}. Random five-gene panels had a median macro-F1 of
{number(proxies.loc[proxies.index.str.contains('median'), 'f1_macro'].iloc[0])}. The stress score was also higher in tumor than in healthy
mucosa (ROC-AUC {number(proxy_scores.loc['handling_stress', 'auc_tumor_vs_healthy'])}), which is expected if it follows surgery.
A panel reselected in each fold without stress or MCP-counter marker genes still
gave macro-F1 {number(ablations.loc['fold_selected_without_markers_or_stress', 'f1_macro'])}. These genes are therefore sufficient
for discrimination but not necessary.

The following sensitivities used the final panel, which was selected on all 148
donors, and are conditional on that selection. Task B remained strong after
age/sex/location residualization (macro-F1
{number(task_b_confounding.loc['age_sex_location_residualized', 'f1_macro'])}) and
in the age/sex-matched subset ({number(task_b_confounding.loc['age_sex_matched_fixed_panel', 'f1_macro'])}).
The demographics-only model reached macro-F1
{number(task_b_confounding.loc['demographic_only', 'f1_macro'])}. By contrast,
composition-plus-demographic residualization reduced macro-F1 to
{number(task_b_confounding.loc['composition_and_demographic_residualized', 'f1_macro'])}
(ROC-AUC {number(task_b_confounding.loc['composition_and_demographic_residualized', 'roc_auc'])}),
or {number(ablations.loc['fold_selected_residualized', 'f1_macro'])} when the panel was reselected inside each residualized fold,
which is a central limitation and is consistent with a substantial stromal or
immune contribution to the classifier signal.

Task C was secondary. The nested policy selected a median of
{int(task_c_nested['effective_gene_count_median'])} genes and mean outer-fold
macro-F1 was {number(task_c_nested['outer_fold_macro_f1_mean'])} (fold SD
{number(task_c_nested['outer_fold_macro_f1_sd'])}). The final panel was
{', '.join(task_c_genes)}. {task_c_stability}. Patient-bootstrap medians and
intervals for aggregated OOF predictions were ROC-AUC
{interval(task_c_ci, 'roc_auc')} and Brier score {interval(task_c_ci, 'brier_score')}. Correct calls were
{exact_text('task_c_tumor_vs_adjacent', 'tumor')} for tumor and {exact_text('task_c_tumor_vs_adjacent', 'adjacent_normal')} for adjacent-normal samples.

### Label permutation of a fixed-setting Elastic Net

This test used an Elastic Net with hyperparameters taken from the observed-label
analysis, not the compact panels above. Mean outer-fold macro-F1 was
{permutation_text('task_b_field_effect')} for Task B,
{permutation_text('task_c_tumor_vs_adjacent')} for Task C and
{permutation_text('task_a_three_class')} for Task A, whose null permuted only tumor and
adjacent labels. No permutation reached the observed score, so each p value is {number(smallest_p)}, the
smallest value that {permutation_iterations:,} permutations can give. For Task B this shows an association with the class label,
which is also the collection method.

### Label permutation of the full nested panel procedure

This test applies to the compact panels above. Mean outer-fold macro-F1 was
{nested_permutation_text('task_b_field_effect')} for Task B and
{nested_permutation_text('task_c_tumor_vs_adjacent')} for Task C.
No permutation reached the observed score, so each p value is {number(nested_p, 6)}, the smallest value that
{nested_iterations:,} permutations can give. The Task B label is also the collection method, so this result shows
an association with that label. It cannot separate cancer from collection and does not validate Task B.
Task A was not tested in this way.

### Locked threshold and external evaluation

The grouped GSE44076 rank-transport analysis, conditional on the full-development
signature and hyperparameters, selected threshold
{number(threshold_row['threshold'], 2)} with internal balanced accuracy
{number(threshold_row['balanced_accuracy'])}; GSE41258 labels were not accessed.
The common platform universe contained {common_count:,} genes, but only
{', '.join(common_task_c)} of the three panel genes were present on GPL96.
Accordingly, external results refer to the separately serialized two-gene
transport refit.

In the primary external {external_arrays}-array, {external_patients}-patient
estimand, ROC-AUC was {number(external_primary['roc_auc'])}, PR-AUC
{number(external_primary['pr_auc'])}, macro-F1 {number(external_primary['f1_macro'])},
balanced accuracy {number(external_primary['balanced_accuracy'])}, sensitivity
{number(external_primary['sensitivity'])}, specificity
{number(external_primary['specificity'])}, Brier score
{number(external_primary['brier_score'])}, and log loss
{number(external_primary['log_loss'])}. Patient-cluster 95% bootstrap intervals
were {external_interval(external_ci, 'roc_auc')} for ROC-AUC,
{external_interval(external_ci, 'f1_macro')} for macro-F1, and
{external_interval(external_ci, 'specificity')} for specificity. Calibration
intercept was {number(external_primary['calibration_intercept'])} and slope was
{number(external_primary['calibration_slope'])}. Thus ranking remained strong,
but the locked threshold produced incomplete specificity and non-ideal
calibration transport. Threshold 0.5 (specificity {number(external_default['specificity'])}), one array per patient and
single-array preprocessing (specificity {number(single_array['estimate'])}) are sensitivity
analyses and do not replace the primary estimand. GSE41258 was not used to choose a
threshold or to recalibrate the model. A protocol for doing so in a new cohort is in
`reports/task_c_recalibration_protocol.md`.

The two-gene model showed no clear advantage over single genes. Of the ten genes
that best separated GSE44076 tumors from adjacent tissue, {better} reached at least the
same external ROC-AUC. The others ranged down to
{number(single_genes['external_roc_auc'].min())}, so internal separation did not guarantee transfer.

### Exploratory matched-collection check of Task B

In GSE161023 right-colon mucosa, with matched collection assumed, the locked Task B
panel signal was {matched_panel['verdict']}. Between {matched_panel['n_crc']} patients with and {matched_panel['n_control']} without colorectal cancer, ROC-AUC was
{auc_ci(matched_panel)}, below the
random-panel 95th percentile of {number(matched_panel['random_p95'])}. Without a 17-year-old control it was
{auc_ci(matched_adults)}. The 24 stress genes gave
{auc_ci(matched['stress'])}. Of the Tier 1 genes, {matched_tier1['same_direction']}/{matched_tier1['measurable']}
changed in the GSE44076 direction (one-sided permutation p={number(matched_tier1['p_one_sided'])}).
With {matched_panel['n_control']} controls the check cannot exclude a moderate effect, so this result is neither
validation nor evidence that a field effect is absent.

### Expression-route sensitivity

{expression_sensitivity}

## Supplementary files

Supplementary data include complete sample metadata; exclusion logs; CEL archive
and platform audits; probe-to-gene mappings; full U0/U1/U2/QC and paired limma
results; evidence tiers; composition and stress sensitivity; GO/Reactome and
ranked enrichment outputs; feature stability; fold-level performance;
acquisition-proxy and single-gene baselines; the GSE161023 plan, scores and results;
the second-stage cohort registry, protocol, per-donor scores, comparison tables and post hoc checks; task-specific permutation tests; threshold provenance; external
patient-tissue structure, predictions, and patient-cluster bootstrap intervals;
model cards; and a SHA-256 artifact manifest. Fold assignments, internal
out-of-fold predictions, fold-level hyperparameters, serialized models, and raw
and intermediate matrices are not committed. The documented workflow recreates them.
"""

    sections = {
        "title_page.md": title_page,
        "abstract.md": abstract,
        "keywords.md": keywords,
        "introduction.md": introduction,
        "methods.md": methods,
        "results.md": results,
        "discussion.md": discussion,
        "limitations.md": limitations,
        "conclusion.md": conclusion,
        "data_and_code_availability.md": availability,
        "author_contributions.md": author_contributions,
        "funding.md": funding,
        "conflicts_of_interest.md": conflicts,
        "acknowledgments.md": acknowledgments,
        "figure_legends.md": figure_legends,
        "supplementary_materials.md": supplementary,
    }
    combined_order = [
        "title_page.md",
        "abstract.md",
        "keywords.md",
        "introduction.md",
        "methods.md",
        "results.md",
        "discussion.md",
        "limitations.md",
        "conclusion.md",
        "data_and_code_availability.md",
        "author_contributions.md",
        "funding.md",
        "conflicts_of_interest.md",
        "acknowledgments.md",
        "references.md",
        "figure_legends.md",
        "supplementary_materials.md",
    ]
    numbered = number_citations(sections, combined_order, references)
    for filename, value in numbered.items():
        write(filename, value)
    write(
        "manuscript.md",
        "\n\n".join((MANUSCRIPT / name).read_text(encoding="utf-8").strip() for name in combined_order),
    )

    biological_report = f"""# Biological interpretation report

## Evidence boundary

The primary biological contrast is adjacent-normal mucosa from cancer patients
versus colon mucosa from cancer-free donors. It produced {len(high)} Tier 1 and
{len(provisional):,} provisional candidate field-associated genes after separate
assessment of adjustment, sample consistency, preprocessing, QC, subgroup, and
trajectory evidence. These associations do not establish causation.

## Nonredundant themes

- Extracellular matrix and stromal remodeling: collagen turnover, ECM
  proteoglycans, degradation, cell-substrate adhesion, and IGF transport dominate
  the high-confidence upregulated signal.
- Vascular and angiogenic signaling: adjacent-normal tissue has higher
  endothelial and fibroblast MCP-counter scores and provisional upregulated genes
  include regulation of angiogenesis.
- Immune context: several immune population scores differ between groups, but
  bulk expression cannot distinguish abundance from within-cell activation.
- Metabolism: fatty-acid, carboxylic-acid, and small-molecule catabolism are
  concentrated in the provisional downregulated tier and are less robust than
  the main ECM signal.
- Composition: {robust_count}/{len(high)} Tier 1 genes retain U3 support;
  {sensitive_count} attenuate, so the field signature should not be described as
  purely epithelial.
- Immediate-early/stress response: {stress_flagged} Tier 1 genes overlap the
  curated set and {len(stress_free)} remain after removal; the dominant ECM themes
  persist, but preanalytical contribution cannot be excluded.
- Predictive versus biological genes: the Task B and Task C panels optimize
  training-only prediction under nested CV and are not substitutes for the
  evidence-tier gene set. Task C hyaluronan terms are exploratory because the
  panel contains only three genes.

Every enrichment row records whether it is over-representation or ranked,
direction, database, tested universe, mapped count, raw p value, and BH FDR in
`results/tables/supplementary_enrichment_results.csv`.
"""
    (REPORTS / "biological_interpretation_report.md").write_text(
        biological_report.strip() + "\n", encoding="utf-8"
    )

    scientific_report = f"""# Final scientific analysis report

## Executive summary

GSE44076 shows consistent transcriptomic differences between colonoscopy
biopsies of cancer-free colon and surgical samples of tumor-adjacent mucosa. Adjustment for
age, sex, location, preprocessing, one-sample QC sensitivity, and demographic
subgroups preserves most of the field signal. Composition adjustment retains
{robust_count}/{len(high)} high-confidence genes, showing that the result is not
wholly explained by estimated cell mixture while also preventing a purely
epithelial interpretation. Task B separates the groups internally, but class and
collection method are the same variable, the {len(stress)} stress genes alone reach
macro-F1 {number(proxies.loc['handling_stress_genes', 'f1_macro'])}, and the fixed panel falls to {number(adjusted['f1_macro'])} after composition and demographic adjustment. It has no independent healthy-versus-adjacent validation. Task C is a separate tumor-transition model:
its cross-platform evaluation shows strong discrimination (ROC-AUC {number(external_primary['roc_auc'])}) with incomplete
threshold and probability transport ({external_operating_point}). No clinical-readiness claim is made.

This report covers the first-stage GSE44076 analysis. The later tests in cohorts with matched
collection, which now lead the manuscript, are in `reports/phase_iv/`. They found no eligible cohort for Task B
and retired its five-gene panel as a predictor.

## Scientific objectives

The primary objective is healthy versus adjacent-normal field cancerization.
Task A supports three-state tissue discrimination. Task C is secondary and
supports tumor-versus-normal-colon cross-platform evaluation. GSE41258 cannot
validate the primary field-effect endpoint because it lacks cancer-free healthy
versus tumor-adjacent sampling.

## Cohorts

GSE44076 contains 246 HG-U219 arrays: 50 healthy, 98 adjacent-normal, and 98
tumor arrays, including 98 complete tumor-adjacent pairs. GSE41258 contains 390
audited HG-U133A arrays. Its locked external cohort contains {external_arrays}
canonical patient-tissue arrays from {external_patients} patients, including
{external_both} patients with both normal-colon and primary-tumor tissue.

## Data integrity

GSM identifiers are unique, every GSE44076 CEL maps to metadata, healthy donors
have distinct donor IDs, and all 98 tumor-adjacent pairs are complete. GSE41258
eligibility excludes non-colon tissues, metastases, polyps, unresolved tissues,
author-excluded arrays, and named technical-replicate variants. The canonical
external rule retains at most one array per patient and tissue; in this dataset
all {external_arrays} eligible arrays are already canonical.

## Raw preprocessing

GSE44076 was independently RMA-normalized with `oligo` and the HG-U219 design;
GSE41258 was independently RMA-normalized with `affy` after automatic HG-U133A
CDF confirmation. The resulting probe-set counts were 49,386 and 22,283,
respectively. Probe-to-gene mappings were filtered to unambiguous symbols and
multiple probe sets were aggregated by a deterministic median. Platforms were
never jointly normalized.

## Quality control

All-array pre/post-RMA densities, RLE, MA diagnostics, PCA, correlations,
hierarchical clustering, sample medians/IQRs, and non-finite checks were
executed. `arrayQualityMetrics` completed for both cohorts and affyPLM NUSE was
used only for GPL96. No GSE44076 array met the configured requirement of at
least two independent severe technical failures; biological PCA separation was
not an exclusion criterion.

## Covariate structure

Age and sex were associated with GSE44076 tissue class in the screening audit;
location was available and estimable. Stage was structurally inappropriate for
healthy-versus-adjacent adjustment and was excluded. U0 (`~ tissue`), U1
(`~ tissue + age + sex`), and U2 (`~ tissue + age + sex + location`) were all
full rank.

## Differential expression

At BH FDR <0.05 and absolute log2 fold change >=0.5, U0 identified
{de_count('U0_unadjusted', 'adjacent_vs_healthy'):,} adjacent-versus-healthy
genes. The paired patient-fixed-effect tumor-versus-adjacent analysis identified
{de_count('P_patient_fixed_effect', 'tumor_vs_adjacent'):,} genes. These are
association estimates from bulk tissue, not causal or longitudinal effects.

## Adjusted field-effect analysis

U1 identified {de_count('U1_age_sex_adjusted', 'adjacent_vs_healthy'):,} genes
and U2 identified {de_count('U2_age_sex_location_adjusted', 'adjacent_vs_healthy'):,}.
U0 versus U1 effect correlation was Pearson
{number(de_concordance.loc['U1_age_sex_adjusted', 'pearson_log2fc_correlation'])}
and Spearman
{number(de_concordance.loc['U1_age_sex_adjusted', 'spearman_log2fc_correlation'])};
{number(de_concordance.loc['U1_age_sex_adjusted', 'significant_gene_retention_fraction'])}
of U0 significant genes were retained. Per-gene effect differences, FDRs,
direction agreement, and significance retention are exported separately.

## Field-gene evidence tiers

Evidence integration produced {len(high)} high-confidence and
{len(provisional):,} provisional field-associated genes. The broad exploratory
screen is explicitly separate. Tiering uses adjusted statistical evidence,
effect size, sample-direction consistency, subgroup agreement, raw-versus-
deposited concordance, QC sensitivity, and trajectory; ML importance alone does
not define biological significance.

## Tissue-composition sensitivity

MCP-counter 1.2.0 was run on the independently normalized gene matrix using a
pinned human marker definition. Endothelial and fibroblast scores were higher
in adjacent-normal tissue, while several immune scores were lower. U3 adjusts
for age, sex, and two composition PCs; {robust_count}/{len(high)} Tier 1 genes
retained FDR, effect-size, and direction support. Task B composition sensitivity
also derives two PCs strictly within each outer-training fold. Because these
scores come from the same bulk expression data, this is an overadjustment-prone
sensitivity rather than causal cell-mixture decomposition.

## Stress-response sensitivity

{stress_flagged} high-confidence genes overlap the curated immediate-early/
stress list, and {len(stress_free)} high-confidence genes remain after flagging
them out. Genes were not automatically removed. Pathway summaries without the
flagged set preserve the dominant field themes, although preanalytical stress
cannot be excluded from this retrospective dataset.

## Functional enrichment

Adjusted and tier-specific GO Biological Process and Reactome analyses support
extracellular-matrix organization, collagen/proteoglycan turnover, stromal and
vascular remodeling, and more provisional immune/metabolic programs. Ranked
results include leading-edge membership. Redundant terms are pruned for summary
figures; full BH-adjusted results and tested-set provenance remain available.

## Task A

Task A is supporting three-state discrimination. The Elastic Net
donor/patient-bootstrap median and interval for aggregated OOF macro-F1 were
{interval(task_a_ci, 'f1_macro')}. The fully nested compact-panel policy
produced mean outer-fold macro-F1
{number(compact.loc[compact['task'].eq('task_a_three_class') & compact['panel_size'].eq('nested_selected_policy'), 'outer_fold_macro_f1_mean'].iloc[0])}.
It is not the study's primary endpoint.

## Task B

Task B was the primary predictive endpoint of the first stage. Because its label is also the
collection method, it is now a retired predictor, kept as a negative benchmark. Grouped repeated nested CV keeps all
feature filtering, selection, scaling, hyperparameter search, calibration, and
panel-size choice within the relevant training boundary. The nested-policy mean
outer-fold macro-F1 was {number(task_b_nested['outer_fold_macro_f1_mean'])}, against
{number(adjusted['f1_macro'])} for the fixed panel after composition and demographic adjustment.
Correct calls, counting each donor once, were {exact_text('task_b_field_effect', 'adjacent_normal')} for
adjacent-normal and {exact_text('task_b_field_effect', 'healthy')} for healthy samples. Near-perfect
performance is treated as a reason for additional confounding scrutiny, not as
proof that confounding is absent.

## Task B confounding analysis

The demographic-only baseline achieved macro-F1
{number(task_b_confounding.loc['demographic_only', 'f1_macro'])}. The fixed
five-gene sensitivity was {number(task_b_confounding.loc['age_sex_location_residualized', 'f1_macro'])}
after fold-local demographic residualization and
{number(task_b_confounding.loc['composition_and_demographic_residualized', 'f1_macro'])}
after demographics plus two fold-local composition PCs. The age/sex-matched
subset achieved {number(task_b_confounding.loc['age_sex_matched_fixed_panel', 'f1_macro'])}.
Reselecting the panel inside each residualized fold gave {number(ablations.loc['fold_selected_residualized', 'f1_macro'])}.
Stress genes alone gave {number(proxies.loc['handling_stress_genes', 'f1_macro'])} and depth markers {number(proxies.loc['sampling_depth_genes', 'f1_macro'])}. The fixed-panel
sensitivities are conditional on a panel chosen from all donors; the primary
performance estimate remains the nested-policy outer result.

## Task B final signature

The final full-development Elastic Net panel is {', '.join(task_b_genes)}.
Per-gene selection frequency, sign consistency, coefficient direction, median
coefficient, repeat coverage, and biological tier are reported in the signature
table. It is internally validated only, retrospective, and not clinically ready.

## Task C

Task C models tumor versus adjacent-normal in GSE44076. The fully nested policy
achieved mean outer-fold macro-F1
{number(task_c_nested['outer_fold_macro_f1_mean'])}. Task C remains secondary to
the field-effect question.

## Task C final signature

The locked three-gene panel is {', '.join(task_c_genes)}. Each gene meets the
configured strict stability frequency and sign-consistency thresholds. Only
{', '.join(common_task_c)} occur on GPL96; FOXQ1 is absent and is not silently
imputed.

## Threshold locking

The transport threshold {number(threshold_row['threshold'], 2)} maximized the
configured balanced-accuracy criterion on patient-aggregated repeated grouped
GSE44076 OOF rank probabilities. Ties were resolved toward 0.5 and then the
lower threshold. GSE41258 labels were never accessed for this choice; 0.5 is
reported only as a sensitivity.

## External cohort structure

The external primary set contains {external_arrays} arrays from
{external_patients} patients: {int(external_primary['normal_colon_arrays'])}
normal-colon and {int(external_primary['primary_tumor_arrays'])} primary-tumor
arrays. {int(external_structure['has_both_tissues'].sum())} patients contribute
both tissues. Patient-cluster bootstrap resamples patients and retains all
canonical tissue observations for each sampled patient.

## External validation

The exact three-gene primary model was not applied unchanged. The signature
specification, Elastic Net family, rank representation, hyperparameter strategy,
and threshold were locked in GSE44076; a distinct transport model was refitted
there using CEMIP and ETV4 and then evaluated without tuning on GSE41258. Point
estimates were ROC-AUC {number(external_primary['roc_auc'])}, PR-AUC
{number(external_primary['pr_auc'])}, macro-F1
{number(external_primary['f1_macro'])}, balanced accuracy
{number(external_primary['balanced_accuracy'])}, sensitivity
{number(external_primary['sensitivity'])}, specificity
{number(external_primary['specificity'])}, Brier score
{number(external_primary['brier_score'])}, and log loss
{number(external_primary['log_loss'])}.

## Calibration

External calibration intercept was
{number(external_primary['calibration_intercept'])} and slope was
{number(external_primary['calibration_slope'])}. Perfect sensitivity coexists
with specificity {number(external_primary['specificity'])}; therefore the result
is strong discrimination with incomplete threshold/probability transport, not
clinical excellence. The {number(threshold_row['threshold'], 2)} threshold stays primary. The
[recalibration protocol](task_c_recalibration_protocol.md) needs a new, untouched cohort and is NOT RUN.

## Permutation tests

The tested model was an Elastic Net on one set of outer folds, with hyperparameters
reused from the observed-label nested analysis. It was not the nested compact-panel
policy. Task A used its conditional null, Task B the global donor-level label null, and
Task C paired within-patient exchangeability. Mean macro-F1 was {permutation_text('task_a_three_class')} for Task A,
{permutation_text('task_b_field_effect')} for Task B and
{permutation_text('task_c_tumor_vs_adjacent')} for Task C. Every p value was
{number(smallest_p, 6)}, the minimum attainable with {permutation_iterations:,} permutations.

A second test repeated tuning, ranking and panel-size selection for every permutation, following the
[nested permutation protocol](nested_permutation_protocol.md). It is COMPLETE for Tasks B and C and NOT RUN for
Task A. Mean macro-F1 was {nested_permutation_text('task_b_field_effect')} for Task B and
{nested_permutation_text('task_c_tumor_vs_adjacent')} for Task C. Both p values were
{number(nested_p, 6)}, the minimum attainable. In Task B the label is also the collection method, so the result does
not validate a field effect. Scores: [`results/nested_permutation/`](../results/nested_permutation/README.md).

## Uncertainty

Mean outer-fold scores, repeat variability, aggregated repeated OOF scores,
group-bootstrap intervals, and external patient-cluster intervals are distinct
estimands. A bootstrap of the error-free Task B predictions has no width and is not
reported; exact per-class intervals are given instead. {interval_scope}
External ROC-AUC was
{number(external_primary['roc_auc'])} ({external_interval(external_ci, 'roc_auc')})
and macro-F1 was {number(external_primary['f1_macro'])}
({external_interval(external_ci, 'f1_macro')}), with {external_operating_point}.

## Raw-vs-deposited sensitivity

For adjacent versus healthy, raw-CEL and deposited-matrix log2 fold changes had
Pearson correlation
{number(raw_vs_deposited.loc['adjacent_vs_healthy', 'pearson_log2fc_correlation'])},
sign agreement
{number(raw_vs_deposited.loc['adjacent_vs_healthy', 'sign_agreement_fraction'])},
and {int(raw_vs_deposited.loc['adjacent_vs_healthy', 'significant_gene_overlap'])}
overlapping significant genes. Raw-CEL analysis remains primary; the deposited
matrix is a sensitivity, not a substitute provenance route.

{expression_sensitivity}

## Biological interpretation

The most defensible interpretation is a bulk-tissue field-associated program
with prominent ECM, stromal, and vascular components plus provisional immune,
metabolic, epithelial, and stress-response contributions. The evidence cannot
separate cell abundance from within-cell regulation or establish a longitudinal
healthy-to-adjacent-to-tumor mechanism. Biological and predictive gene sets are
compared explicitly rather than conflated.

## Limitations

The study is retrospective and single-cohort for Task B. Healthy and adjacent
samples differ demographically, bulk expression is composition-sensitive, and
processing metadata are incomplete. Acquisition-matched field-effect validation
remains outstanding: a check in GSE161023 with seven controls was inconclusive. GPL96 lacks one Task C gene, and external threshold and
calibration transport are imperfect. Prospective clinical utility remains
unevaluated. The
[raw-CEL audit](ai_audit/15_raw_reproduction_continuation.md) records archive
identities, execution evidence and remaining reproducibility gates.

## Final scientific conclusions

The healthy-versus-adjacent difference is strong within GSE44076 and survives
several technical and demographic checks. It cannot be attributed to field
cancerization, because collection method is aliased with class and handling or
depth markers nearly reproduce the classifier. Composition sensitivity and the
lack of independent validation add to this. Task B supports retrospective within-cohort research.
Task C supplies strong cross-platform ranking evidence but only moderate
threshold/probability transport. Publication readiness also depends on the
reproducibility gates and manuscript metadata tracked in the acceptance report.
"""
    (REPORTS / "final_analysis_report.md").write_text(
        scientific_report.strip() + "\n", encoding="utf-8"
    )

    readiness = """# Publication-readiness acceptance report

This report records acceptance gates, not scientific narrative. PASS requires an
executed, inspected, non-empty artifact; code presence alone is insufficient.

| Gate | Status | Executed evidence | Remaining action |
|---|---|---|---|
| A. Data integrity | PASS | Metadata/CEL audit, 246 GSE44076 arrays, 390 GSE41258 arrays, 98 complete pairs, canonical external patient-tissue table | None |
| B. Raw-array QC | PASS | All-array densities, custom diagnostics, two arrayQualityMetrics reports, GPL96 NUSE, exclusion sensitivity | None |
| C. Differential expression | PASS | Full-rank U0/U1/U2 and patient-fixed-effect limma outputs with BH FDR and provenance | None |
| D. Confounding and biology | PARTIAL | Second-stage tests in matched-collection and within-patient cohorts (`reports/phase_iv/`); demographic, subgroup, MCP-counter, stress, QC, preprocessing, trajectory, and tier-specific enrichment sensitivities | Collection method is aliased with Task B class, and stress or depth markers nearly match the panel. No analysis of this cohort can resolve this. The bowel-position model is in doubt: its direction, its marker genes and its dependence on single patients are open findings F1-F3 |
| E. Modeling and external boundaries | PASS | Grouped nested selection; Task B was the first-stage primary endpoint and is now a retired predictor and negative benchmark; Task C secondary; locked GSE44076 threshold; exact model versus transport-refit distinction | Independent Task B cohort remains unavailable |
| F. Uncertainty | PARTIAL | Separate fold and aggregated-OOF estimands, 1,000 group bootstraps, task-specific 1,000-permutation tests of a fixed-setting Elastic Net and, for Tasks B and C, of the full nested policy, calibration | The P value of the adenoma classifier ignores model selection (F6), and the position-adjusted shift depends on one patient (F3) |
| G. Reproducibility | PARTIAL | Locked Python/R files and a checksummed result inventory. On 1 January 2027 a [full raw-data run](https://github.com/qurbaneliii/colorectal-field-cancerization/actions/runs/53132685860) of commit `a550ceb` passed all 22 stages and 233 tests, including those that need the raw data, and reproduced the reported results. Later commits do not change the analysis | The run used the archives that GEO serves now. They differ from the archives of the first analysis, which are no longer available, so that difference stays unexplained ([raw-CEL audit](ai_audit/15_raw_reproduction_continuation.md)) |
| H. Manuscript content | PARTIAL | Complete sections built around confounding, 3 main tables, 3 main figures, 21 supplementary figure sets, numbered references. `make submission-package` builds the PLOS ONE files and a completed TRIPOD+AI checklist | The text omits counter-evidence (F4) and two directly relevant papers (F5), and its account of bowel position depends on F1-F3 |
| I. Authorship and declarations | PARTIAL | The manuscript records the sole author, independent affiliation, correspondence, author contributions, funding, and competing interests | An ethics statement and a disclosure of AI use are drafted in `config/plos_one/`. The author must confirm or complete every passage marked there; the final build stops while one remains |
| J. Independent Task B validation | BLOCKED | GSE44076 case status is aliased with acquisition protocol. The cohort registry lists no eligible open cohort | Obtain approved Type I JGAD000785 access and verify cohort eligibility, sampling distance, and sites |

Overall decision: **not ready: F1-F5 open**. The findings register (`docs/FINDINGS.md`) gives the
evidence for each finding. This replaces the verdict of 1 January 2027 that only the author's
declarations were missing. Gate J is a limit of the available data, and gate G stays partial only
because of the first analysis's archives.
"""
    (REPORTS / "publication_readiness_final.md").write_text(
        readiness.strip() + "\n", encoding="utf-8"
    )

    run_inventory(ROOT).to_csv(ROOT / RUN_INVENTORY, index=False)
    manifest = artifact_manifest(ROOT)
    manifest.to_csv(ROOT / MANIFEST, index=False)
    if manifest.empty:
        raise AssertionError("Artifact manifest is empty")
    if "[REF]" in (MANUSCRIPT / "manuscript.md").read_text(encoding="utf-8"):
        raise AssertionError("Citation placeholder remains in manuscript")
    print(
        json.dumps(
            {
                "manuscript_sections": len(sections) + 1,
                "high_confidence_genes": len(high),
                "provisional_genes": len(provisional),
                "task_b_panel": task_b_genes,
                "task_c_panel": task_c_genes,
                "manifest_artifacts": len(manifest),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
