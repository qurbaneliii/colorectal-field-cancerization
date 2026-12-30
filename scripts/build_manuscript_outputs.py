from __future__ import annotations

import json
import os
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
from scripts.verify_external_results import verify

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
    return f"{number(row['median'])} ({number(row['ci_lower'])}-{number(row['ci_upper'])})"


def external_interval(frame: pd.DataFrame, metric: str) -> str:
    row = frame.loc[frame["metric"].eq(metric)].iloc[0]
    return f"{number(row['ci_lower'])}–{number(row['ci_upper'])}"


def write(name: str, value: str) -> None:
    (MANUSCRIPT / name).write_text(value.strip() + "\n", encoding="utf-8")


def main() -> None:
    os.chdir(ROOT)
    verify(ROOT)
    MANUSCRIPT.mkdir(exist_ok=True)
    REPORTS.mkdir(exist_ok=True)

    cohort = read("table_1_cohort_characteristics.csv")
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
        f"{row.gene_symbol}: {row.panel_label}, selection frequency "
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

    title_page = """# Transcriptomic field associations in colorectal cancer with patient-grouped validation

Qurbanəli Feyzullayev

Independent researcher

Corresponding author: Qurbanəli Feyzullayev, qurbanelifeyzullayev@gmail.com

Article type: Original research

Running title: Colorectal transcriptomic field cancerization
"""

    abstract = f"""# Abstract

## Background

Histologically non-neoplastic mucosa adjacent to colorectal cancer may differ
from colon mucosa of cancer-free donors, but molecular field-effect studies are
vulnerable to demographic imbalance, tissue-composition confounding, patient
leakage, and overstatement of tumor-normal transfer as field validation.

## Methods

We reprocessed raw CEL files from GSE44076 ({int(cohort.loc[cohort['accession'].eq('GSE44076'), 'arrays'].sum())}
arrays: 50 healthy, 98 adjacent-normal, and 98 paired tumor) by robust multi-array
average and analyzed adjacent-normal versus healthy expression with unadjusted,
age/sex-adjusted, and age/sex/location-adjusted limma models. Candidate genes were
tiered by adjusted evidence, direction consistency, preprocessing concordance,
quality-control sensitivity, demographic strata, and expression trajectory.
MCP-counter and a curated immediate-early/stress set assessed microenvironmental
and preanalytical sensitivity. Elastic Net panels were evaluated with three
repeats of five-fold donor/patient-grouped nested cross-validation. A two-gene
tumor-versus-adjacent transport refit and cutoff were locked using GSE44076 and
evaluated on GSE41258 with patient-cluster bootstrap uncertainty.

## Results

Age/sex adjustment identified {de_count('U1_age_sex_adjusted', 'adjacent_vs_healthy'):,}
genes at Benjamini-Hochberg FDR <0.05 and absolute log2 fold change >=0.5;
{len(high)} formed the high-confidence field signature and {len(provisional):,}
were provisional. Of the high-confidence genes, {robust_count}/{len(high)}
retained direction and significance after composition-PC adjustment and
{stress_flagged} overlapped the curated stress set. The primary Task B panel was
{', '.join(task_b_genes)}; {', '.join(panel_stress)} belongs to that stress set. The donor-bootstrap medians and 95% intervals were
{interval(task_b_ci, 'roc_auc')} for out-of-fold ROC-AUC and
{interval(task_b_ci, 'brier_score')} for Brier score. The curated stress genes alone
separated the same groups almost as well ({proxy('handling_stress_genes')}). In right-colon
mucosa from GSE161023 ({matched_panel['n_crc']} cancer and {matched_panel['n_control']} cancer-free patients, matched collection
assumed), the locked panel signal was {matched_panel['verdict']}: ROC-AUC {auc_ci(matched_panel)}.
With so few controls this is inconclusive. Validation under
matched acquisition protocols remains outstanding. The secondary Task C panel was {', '.join(task_c_genes)}. Only
{', '.join(common_task_c)} were represented on GPL96, so the external analysis
used a separately labeled common-gene rank-transport refit, not direct transport
of the exact serialized model. In {external_arrays} canonical patient-tissue
arrays from {external_patients} patients, point estimates with 95% patient-cluster
intervals were ROC-AUC {number(external_primary['roc_auc'])}
({external_interval(external_ci, 'roc_auc')}), macro-F1 {number(external_primary['f1_macro'])}
({external_interval(external_ci, 'f1_macro')}), and specificity
{number(external_primary['specificity'])} ({external_interval(external_ci, 'specificity')})
at the GSE44076-locked threshold.

## Conclusions

The Task B panel discriminated the sampled GSE44076 mucosa cohorts. Healthy
samples were colonoscopy biopsies and adjacent samples were surgical margins, so
the result cannot be attributed to field cancerization. GSE41258 evaluates the separate Task C tumor-normal
endpoint. These retrospective findings support biomarker discovery. Clinical
utility and causal mechanisms remain unevaluated.
"""

    keywords = """# Keywords

colorectal cancer; field cancerization; adjacent-normal mucosa; microarray;
nested cross-validation; Elastic Net; tissue composition; external validation
"""

    introduction = """# Introduction

Field cancerization describes molecular alteration extending beyond a visible
neoplasm into apparently non-neoplastic tissue. Genomic and transcriptomic
differences have been demonstrated in colorectal mucosa surrounding tumors
[1], and GSE44076 was specifically generated to compare healthy-donor mucosa,
tumor-adjacent mucosa, and matched colorectal tumors [2]. Tumor-adjacent normal
tissue is therefore a biologically informative compartment rather than a
universally exchangeable healthy control [3]. Pan-cancer analyses likewise show
that adjacent tissue can contain inflammation, stromal response, and other
signals distinct from both healthy tissue and tumor [4].

Three questions must remain separate. The primary biological and predictive
question is whether healthy-donor mucosa differs from adjacent-normal mucosa
(Task B). A supporting three-class analysis asks whether healthy, adjacent, and
tumor tissue states can be discriminated (Task A), without interpreting group
means as a longitudinal sequence. A secondary question asks whether a
GSE44076-derived tumor-versus-adjacent classifier can transfer across Affymetrix
platforms to GSE41258 tumor and normal-colon specimens (Task C). GSE41258 cannot
independently validate healthy-versus-adjacent field cancerization because it
does not contain the required healthy and adjacent-normal endpoint definition.

Microarray biomarker discovery creates several opportunities for optimism:
normalization may be dataset-specific, multiple samples from one patient may
cross validation folds, feature and panel selection may use test outcomes, and
thresholds may be tuned on external labels. Nested cross-validation is required
when tuning is part of the model-building procedure [10], and grouped resampling
is necessary when observations share a patient or donor [11]. This study was
therefore designed around raw-data provenance, defined covariate and
composition sensitivity, training-only transformations, grouped nested
validation, task-specific permutation tests, and explicit separation of the
primary model from the cross-platform transport refit.

We aimed to identify candidate field-cancerization genes with graded evidence;
quantify demographic, tissue-composition, stress, and QC sensitivity; derive an
interpretable internally validated Task B classifier; and evaluate a distinct
Task C tumor-normal signal across platforms while preserving honest boundaries
on calibration, transport, and clinical readiness.
"""

    methods = f"""# Methods

## Study design and datasets

This retrospective secondary analysis used public Affymetrix data. GSE44076 on
GPL13667 contained 246 audited arrays: 50 healthy-donor mucosa, 98
adjacent-normal mucosa, and 98 tumors from the same 98 cancer patients [2].
Healthy donors received unique donor IDs; paired tumor and adjacent samples
shared patient IDs. GSE41258 on GPL96 contained 390 deposited arrays [3]. The
external endpoint retained one canonical sample per patient and tissue after
excluding non-primary lesions and designated technical replicates, yielding
{external_arrays} arrays from {external_patients} patients ({int(external_primary['normal_colon_arrays'])}
normal-colon and {int(external_primary['primary_tumor_arrays'])} primary-tumor
arrays); {external_both} patients contributed both tissues. No cross-platform
normalization or pooled fitting was performed.

## Raw-data audit, preprocessing, and quality control

CEL membership was reconciled to GEO accessions and platform CDFs before
analysis. GSE44076 was processed with the `oligo` route appropriate to HG-U219;
GSE41258 used the `affy` route appropriate to HG-U133A. Each cohort was
background corrected, quantile normalized, and summarized independently using
robust multi-array average [5]. Probe sets were mapped to gene symbols using
platform-specific annotation; ambiguous mappings and collapse rules are retained
in supplementary mapping tables.

Quality assessment comprised pre/post-RMA all-array density distributions,
boxplots, relative log expression, MA diagnostics, PCA, sample correlations,
hierarchical clustering, robust sample median/IQR diagnostics, and executed
arrayQualityMetrics reports [14]. For GPL96, probe-level models supplied NUSE;
no surrogate NUSE was generated for the oligo platform. A sample could be
excluded only after at least two independent severe custom technical failures;
PCA separation alone was never sufficient. Borderline arrays remained in the
primary analysis and were removed only in a labeled sensitivity analysis.

## Differential expression and field-gene evidence

Gene-wise linear models were fit with limma empirical Bayes moderation [6]. For
adjacent-normal versus healthy tissue, U0 included tissue only, U1 included
tissue, continuous age, and sex, and U2 additionally included left/right
location. Stage was not added because it is structurally undefined for healthy
donors. The paired tumor-versus-adjacent model used patient fixed effects and a
tissue coefficient. All design matrices and coefficient names were audited for
full rank. P values were adjusted by the Benjamini-Hochberg procedure [7]; the
main reporting threshold was FDR <0.05 and absolute log2 fold change >=0.5.

Tier 1 high-confidence field genes required strong U1 evidence (FDR <0.01 and
absolute adjusted log2 fold change >=1), consistent U0/U1 direction, U2 support,
at least 80% sample-direction consistency, deposited-matrix support, QC-exclusion
robustness, consistent direction in adequately represented age/sex/location
strata, and a field-compatible three-group trajectory. Tier 2 genes were labeled
provisional. Model coefficients did not define biological evidence tiers.

## Composition, stress, and enrichment sensitivity

MCP-counter 1.2.0 estimated eight immune and two stromal population scores from
human gene symbols [15]. The U3 sensitivity model added two composition principal
components learned from these scores. Genes retaining significance and direction
were called composition robust; attenuation was reported rather than interpreted
as proof of cell-intrinsic or cell-extrinsic causality. A 24-gene literature-based
immediate-early/stress set [18] was audited against measured symbols and removed
in a sensitivity enrichment analysis.

GO Biological Process and Reactome analyses used `clusterProfiler` [16] and the
Reactome knowledgebase [17]. Over-representation analyses used the tested mapped
gene universe, direction-specific gene sets, and BH correction. Ranked analyses
used signed limma statistics. Redundant GO terms were reduced by semantic
similarity; every output records the set, direction, database, universe, and
analysis type.

## Post hoc acquisition-proxy analysis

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

## Exploratory matched-collection check

GSE161023 [19] contains Illumina HumanHT-12 v4 profiles of normal mucosa from patients with
and without colorectal cancer. A written plan fixed the samples, score, statistic
and decision rule after the GSE44076 results were known and, by the author's account,
before any GSE161023 expression value was opened. It was not registered. Open details were fixed and hashed before the CRC
comparison. Only right-colon samples with known cancer status were used, because a
related preprint describes sampling by surgical stripping of resected specimens or by rectal
biopsy [20]. Collection method is not recorded per sample, so matching is
assumed. The score was the mean within-sample percentile rank of the locked panel
genes, signed by their GSE44076 direction, with no refitting and no threshold.
A signal required a stratified bootstrap interval above 0.5 and an ROC-AUC above the 95th
percentile of 1,000 random panels. Tier 1 directions were compared with labels permuted within batch
after adjustment for age, sex, and batch.

## Predictive modeling and internal validation

Task B (healthy versus adjacent-normal) was the primary predictive endpoint;
Task C (tumor versus adjacent-normal) was secondary; Task A was supporting.
Elastic Net logistic regression [8] was designated as the primary interpretable model,
with calibrated linear SVM and random forest comparators. All scaling, variance
filtering, univariate selection, residualization, hyperparameter tuning, feature
ranking, and compact-panel selection occurred within training partitions for
the nested CV analyses. RMA normalized and summarized each entire cohort before
splitting. Internal estimates therefore describe cohort-processed expression
and do not estimate performance after frozen-reference preprocessing of a new
array. For the SVM comparator, variance filtering, supervised selection and
scaling were refitted separately inside each group-disjoint calibration training
partition. Sigmoid calibration used the corresponding held-out groups.

Internal performance used three deterministic repetitions of five-fold outer
cross-validation with donor/patient groups kept intact. Four-fold grouped inner
cross-validation selected hyperparameters and panel size from candidates 3, 5,
10, 15, and 20 plus the fold-specific nonzero model. The smallest panel within
the configured macro-F1 tolerance, balanced-accuracy floor, and Brier-loss limit
was selected. Outer-fold means and variability describe model-building-policy
performance; patient/donor bootstrap intervals of sample-aggregated repeated OOF
predictions describe a separate estimand. These intervals are conditional on the
fitted predictions and have zero width when no error occurs, so exact binomial
intervals are given for per-class recall. Calibration was assessed with curves,
Brier score, log loss, intercept, and slope where estimable [12].

Stability used all repeat-fold opportunities in its denominator. A gene was
strictly stable only with selection frequency >=0.65 and sign consistency >=0.80;
compact-consensus and exploratory labels were reported separately. Null tests
were task-specific: Task A held healthy labels fixed while permuting the
tumor/adjacent component, Task B permuted group-level healthy/adjacent labels,
and Task C exchanged tumor/adjacent labels within patients. Each used 1,000
permutations. The original-label split assignments and modal hyperparameters
were held fixed. The resulting p values are conditional development diagnostics.

## Locked Task C threshold and external evaluation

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

## Reproducibility and reporting

Python and R dependencies were locked in `requirements-lock.txt`/`pyproject.toml`
and `renv.lock`, respectively. Seeds, grids, thresholds, panel sizes, bootstrap
counts, and permutation counts are centralized in `config/analysis.yaml`.
Reporting follows TRIPOD principles where applicable [13], while recognizing
that this is retrospective molecular biomarker discovery rather than a clinical
prediction-model validation study.
"""

    results = f"""# Results

## Cohort and raw-CEL audit

All 246 expected GSE44076 CEL files were reconciled to 50 healthy donors and 98
complete tumor-adjacent patient pairs. All 390 expected GSE41258 CEL files were
reconciled to metadata and GPL96. The external primary analysis included
{external_arrays} canonical patient-tissue arrays from {external_patients}
patients; the patient identifier, tissue role, and exclusions remain available
for every row.

## Raw-array quality control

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

## Differential expression and covariate sensitivity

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

## Tissue composition and stress sensitivity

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

## Biological enrichment

High-confidence upregulated genes were enriched for extracellular matrix
organization, ECM degradation, proteoglycans, collagen degradation, and
regulation of insulin-like growth-factor transport. Composition-robust and
composition-sensitive subsets both retained ECM themes, supporting a mixed
epithelial/microenvironmental interpretation. Provisional downregulated genes
were enriched for fatty-acid, organic-acid, and small-molecule catabolism,
whereas provisional upregulated genes included angiogenesis and cell-substrate
adhesion. The three-gene Task C panel produced exploratory hyaluronan-related
terms; these small-set results are descriptive, not mechanistic evidence.

## Internal predictive performance

Task A was supporting. The Elastic Net donor/patient-bootstrap median and
interval were {interval(task_a_ci, 'f1_macro')} for aggregated OOF macro-F1 and
{interval(task_a_ci, 'roc_auc_ovr_macro')} for multiclass ROC-AUC. Its conditional
permutation null tested tumor-versus-adjacent information and gave p=
{float(permutations.loc[permutations['task'].eq('task_a_three_class'), 'permutation_p_value'].iloc[0]):.4f}.

Task B was primary. The nested panel policy selected a median of
{int(task_b_nested['effective_gene_count_median'])} genes and produced mean
outer-fold macro-F1 {number(task_b_nested['outer_fold_macro_f1_mean'])} (fold SD
{number(task_b_nested['outer_fold_macro_f1_sd'])}). The final panel was
{', '.join(task_b_genes)}. Donor-bootstrap medians and intervals for aggregated
repeated OOF predictions were ROC-AUC {interval(task_b_ci, 'roc_auc')},
macro-F1 {interval(task_b_ci, 'f1_macro')},
Brier score {interval(task_b_ci, 'brier_score')}, and log loss
{interval(task_b_ci, 'log_loss')}. Correct calls were {exact_text('task_b_field_effect', 'adjacent_normal')}
for adjacent-normal and {exact_text('task_b_field_effect', 'healthy')} for healthy samples. The group-level permutation p value was
{float(permutations.loc[permutations['task'].eq('task_b_field_effect'), 'permutation_p_value'].iloc[0]):.4f}.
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
{interval(task_c_ci, 'roc_auc')} and Brier score {interval(task_c_ci, 'brier_score')}.
Paired-permutation p=
{float(permutations.loc[permutations['task'].eq('task_c_tumor_vs_adjacent'), 'permutation_p_value'].iloc[0]):.4f}.

## Locked threshold and external evaluation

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
calibration transport. Threshold 0.5 and one-array-per-patient results remain
labeled sensitivities rather than replacements for the primary estimand.

The two-gene model showed no clear advantage over single genes. Of the ten genes
that best separated GSE44076 tumors from adjacent tissue, {better} reached at least the
same external ROC-AUC. The others ranged down to
{number(single_genes['external_roc_auc'].min())}, so internal separation did not guarantee transfer.

## Exploratory matched-collection check of Task B

In GSE161023 right-colon mucosa, with matched collection assumed, the locked Task B
panel signal was {matched_panel['verdict']}. Between {matched_panel['n_crc']} patients with and {matched_panel['n_control']} without colorectal cancer, ROC-AUC was
{auc_ci(matched_panel)}, below the
random-panel 95th percentile of {number(matched_panel['random_p95'])}. Without a 17-year-old control it was
{auc_ci(matched_adults)}. The 24 stress genes gave
{auc_ci(matched['stress'])}. Of the Tier 1 genes, {matched_tier1['same_direction']}/{matched_tier1['measurable']}
changed in the GSE44076 direction (one-sided permutation p={number(matched_tier1['p_one_sided'])}).
With {matched_panel['n_control']} controls the check cannot exclude a moderate effect, so this result is neither
validation nor evidence that a field effect is absent.
"""

    discussion = f"""# Discussion

This analysis found consistent transcriptomic differences between surgical-margin
mucosa from cancer patients and biopsy mucosa from cancer-free donors. Adjustment
for recorded age and sex did not remove them: {de_count('U1_age_sex_adjusted', 'adjacent_vs_healthy'):,}
genes remained after age/sex adjustment, effect estimates were highly concordant
after adding tumor location, and {len(high)} genes met a deliberately stricter,
multicomponent high-confidence definition. These are candidate field-associated
genes, not proof that a tumor caused each alteration or that each alteration
pre-dated cancer.

The dominant enrichment pattern involved extracellular-matrix organization,
collagen and proteoglycan turnover, stromal activation, vascular development,
and angiogenic signaling. MCP-counter analysis materially qualifies that result:
fibroblast and endothelial scores were elevated in adjacent tissue, and only
{robust_count}/{len(high)} Tier 1 genes retained composition-adjusted support.
Both robust and sensitive sets still showed ECM themes, suggesting that the
bulk-tissue signal plausibly combines epithelial transcription with altered
microenvironmental abundance or state. Bulk arrays cannot separate those
components. The reduced Task B performance after composition-plus-demographic
residualization reinforces this concern and makes the near-perfect unadjusted
classification unsuitable as evidence of a clinically transportable epithelial
biomarker.

Metabolic attenuation was concentrated in the broader provisional tier,
including fatty-acid and organic-acid catabolism, while strong Tier 1 evidence
was more ECM-centered. This difference argues against treating every significant
gene as equivalently robust. Immediate-early and stress-response genes were a
small but visible part of the Tier 1 list. Removing the curated set left
{len(stress_free)} genes and preserved the main ECM interpretation, but sample
handling remains incompletely recorded and is a likely contributor.

The Task B panel ({', '.join(task_b_genes)}) directly addresses the paper's
healthy-versus-adjacent question. Grouped nested validation, training-only panel
selection, calibration assessment, bootstrap uncertainty, and a group-level
permutation null reduce common sources of leakage. Nonetheless, very high
within-cohort performance can reflect cohort recruitment, demographics, tissue
handling, anatomic sampling, and composition in addition to biological field
effects. Residualization and matching address demographics only. Every healthy
sample remains a biopsy and every adjacent sample remains surgical in each of
these analyses. {', '.join(panel_stress)} is an immediate-early gene, VIP is expressed by enteric
neurons, and stress or depth markers alone nearly matched the panel. Specimen
handling and sampling depth are therefore sufficient explanations for most of
the discrimination, although they do not exclude a field effect.
In a small check where collection was assumed to match, the panel did not separate patients with
and without cancer (ROC-AUC {number(matched_panel['auc'])}, {matched_panel['n_control']} controls). This fits an acquisition
explanation but does not prove one, because platform and patients also differed.
Independent healthy and adjacent-normal cohorts processed under harmonized
protocols are required before generalization can be claimed.

Task C answers a different question. Its tumor-versus-adjacent ranking
transferred strongly to GSE41258 tumor versus normal-colon tissue, but FOXQ1 was
absent on GPL96. The reported external evaluation therefore belongs to a
two-gene rank-transport refit, not the exact three-gene primary artifact. The
contrast between ROC-AUC {number(external_primary['roc_auc'])} and balanced
accuracy {number(external_primary['balanced_accuracy'])} illustrates why
threshold-free ranking and threshold-dependent classification must be reported
together. Perfect sensitivity with limited specificity at the locked threshold,
plus calibration intercept {number(external_primary['calibration_intercept'])}
and slope {number(external_primary['calibration_slope'])}, indicates incomplete
threshold and calibration transport despite strong discrimination.

{expression_sensitivity}

The study's main contribution is methodological alignment: biological
field genes, the primary Task B classifier, the supporting Task A model, and the
secondary Task C transfer model are no longer conflated. Prospective translation
would require independent field-effect cohorts, standardized sampling distance
and processing, cell-resolved validation, assay conversion, prespecified locked
models and thresholds, external calibration, clinical utility analysis, and
prospective evaluation in the intended population.
"""

    limitations = """# Limitations

This study is retrospective and uses two public microarray cohorts, plus a third for one
exploratory check. Healthy and
cancer-bearing participants were not randomized or prospectively matched, so
unmeasured demographic, clinical, anatomic, medication, and processing factors
may remain. Recorded covariates were incomplete, particularly in GSE41258.

Bulk tissue conflates epithelial, stromal, endothelial, and immune signals.
MCP-counter is a marker-based sensitivity method, not a cell-count gold standard,
and composition-PC residualization may remove biologically meaningful field
signals as well as confounding. The immediate-early/stress audit is limited by a
curated gene list and incomplete preanalytical metadata.

The primary Task B estimate comes from internal grouped validation. Controls
were recruited during colonoscopy and cancer-associated mucosa came from
surgical margins at least 10 cm from tumor. Class and acquisition are aliased,
so the observed discrimination cannot establish a cancer-specific field effect.
Genes that respond to handling and genes that mark deeper wall layers nearly
reproduce the panel's performance. RNA extraction batch is unknown.
See the independent audit for the external cohort-association sensitivity.
The GSE161023 check had seven controls, who had surgery for unrecorded reasons, a different array
platform, and no per-sample record of collection method. It is inconclusive.
The permutation tests reuse splits and hyperparameters derived from the
observed labels. Their p values describe conditional cohort diagnostics.

Task C uses a different normal comparator in GSE41258 and one of three primary
genes is absent on GPL96. Its two-gene transport refit is not the exact serialized
primary model. Strong ROC-AUC coexists with imperfect locked-threshold specificity
and calibration. Patient-cluster bootstrap accounts for repeated tissues but
does not correct dataset shift.

No analysis plan was registered. The external estimand, the threshold rule, and
the Tier 1 rule replaced earlier versions after a first GSE41258 analysis, so the
external evaluation is not a first look at that cohort.

The models are retrospective biomarker-discovery tools. They have not undergone
assay validation, decision-curve analysis, prospective calibration, clinical
impact testing, regulatory review, or evaluation for individual patient care.
No causal biological mechanism or longitudinal progression is inferred from
the three cross-sectional tissue groups.
"""

    conclusion = """# Conclusion

Raw-CEL reanalysis of GSE44076 identified tissue-group expression associations.
A five-gene panel distinguished the sampled healthy and adjacent mucosa in
internal grouped validation. Acquisition protocol and case status were aliased,
so the study cannot isolate a cancer-specific field effect. Handling-stress genes
alone separated the groups almost as well. Composition sensitivity implicates
stromal and vascular context in the cohort association.
A separate three-gene tumor-versus-adjacent model supported
cross-platform tumor-normal ranking in GSE41258 through a clearly labeled
two-gene transport refit, with incomplete threshold and calibration transport.
The repository supports retrospective biomarker discovery and reproducibility
assessment. Clinical validity and utility remain unevaluated.
"""

    availability = """# Data and code availability

GSE44076 and GSE41258 expression data and metadata are publicly available from
NCBI Gene Expression Omnibus at https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE44076
and https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41258. Analysis code,
configuration, machine-readable provenance, result tables, model cards, and
manuscript sources are available at
https://github.com/qurbaneliii/colorectal-field-cancerization. Multi-gigabyte raw
archives and generated intermediate matrices are intentionally excluded from
Git. The historical TAR hashes and separately pinned current GEO archives are
documented in the reproduction audit. The original historical archive bytes
were unavailable, leaving historical byte identity unresolved. JGAD000785
requires approved Type I data use and was not accessed for this study. GSE161023, used
for one exploratory check, is available at
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161023.
"""

    author_contributions = """# Author contributions

Qurbanəli Feyzullayev is the sole author. He conceived and designed the study,
curated and processed the publicly available data, developed the analysis
software, performed the analyses and validation, prepared the figures and
tables, and wrote and revised the manuscript. He approved this version for
public posting.
"""
    funding = """# Funding

The author self-funded this study. No external funding was received.
"""
    conflicts = """# Conflicts of interest

The author declares no competing interests.
"""
    acknowledgments = """# Acknowledgments

The author thanks the investigators who generated and publicly deposited
GSE44076 and GSE41258 and the maintainers of GEO, Bioconductor, and the open-source
scientific Python ecosystem.
"""

    references = """# References

1. Hawthorn L, Lan L, Mojica W. Evidence for field effect cancerization in colorectal cancer. Genomics. 2014;103(2-3):211-221. doi:10.1016/j.ygeno.2013.11.003. PMID:24316131.
2. Sanz-Pamplona R, Berenguer A, Cordero D, et al. Aberrant gene expression in mucosa adjacent to tumor reveals a molecular crosstalk in colon cancer. Molecular Cancer. 2014;13:46. doi:10.1186/1476-4598-13-46. PMID:24597571.
3. Sheffer M, Bacolod MD, Zuk O, et al. Association of survival and disease progression with chromosomal instability: a genomic exploration of colorectal cancer. Proceedings of the National Academy of Sciences USA. 2009;106(17):7131-7136. doi:10.1073/pnas.0902232106. PMID:19359472.
4. Aran D, Camarda R, Odegaard J, et al. Comprehensive analysis of normal adjacent to tumor transcriptomes. Nature Communications. 2017;8:1077. doi:10.1038/s41467-017-01027-z. PMID:29057876.
5. Irizarry RA, Hobbs B, Collin F, et al. Exploration, normalization, and summaries of high density oligonucleotide array probe level data. Nucleic Acids Research. 2003;31(4):e15. doi:10.1093/nar/gng015. PMID:12582260.
6. Ritchie ME, Phipson B, Wu D, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research. 2015;43(7):e47. doi:10.1093/nar/gkv007. PMID:25605792.
7. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. Journal of the Royal Statistical Society Series B. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x.
8. Friedman J, Hastie T, Tibshirani R. Regularization paths for generalized linear models via coordinate descent. Journal of Statistical Software. 2010;33(1):1-22. doi:10.18637/jss.v033.i01. PMID:20808728.
9. Pedregosa F, Varoquaux G, Gramfort A, et al. Scikit-learn: machine learning in Python. Journal of Machine Learning Research. 2011;12:2825-2830.
10. Varma S, Simon R. Bias in error estimation when using cross-validation for model selection. BMC Bioinformatics. 2006;7:91. doi:10.1186/1471-2105-7-91. PMID:16504092.
11. Roberts DR, Bahn V, Ciuti S, et al. Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. Ecography. 2017;40(8):913-929. doi:10.1111/ecog.02881.
12. Van Calster B, Nieboer D, Vergouwe Y, et al. A calibration hierarchy for risk models was defined: from utopia to empirical data. Journal of Clinical Epidemiology. 2016;74:167-176. doi:10.1016/j.jclinepi.2015.12.005. PMID:26772608.
13. Collins GS, Reitsma JB, Altman DG, Moons KGM. Transparent Reporting of a multivariable prediction model for Individual Prognosis Or Diagnosis (TRIPOD): the TRIPOD statement. Annals of Internal Medicine. 2015;162(1):55-63. doi:10.7326/M14-0697. PMID:25560714.
14. Kauffmann A, Gentleman R, Huber W. arrayQualityMetrics—a Bioconductor package for quality assessment of microarray data. Bioinformatics. 2009;25(3):415-416. doi:10.1093/bioinformatics/btn647. PMID:19106121.
15. Becht E, Giraldo NA, Lacroix L, et al. Estimating the population abundance of tissue-infiltrating immune and stromal cell populations using gene expression. Genome Biology. 2016;17:218. doi:10.1186/s13059-016-1070-5. PMID:27765066.
16. Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS. 2012;16(5):284-287. doi:10.1089/omi.2011.0118. PMID:22455463.
17. Jassal B, Matthews L, Viteri G, et al. The Reactome pathway knowledgebase. Nucleic Acids Research. 2020;48(D1):D498-D503. doi:10.1093/nar/gkz1031. PMID:31691815.
18. Tullai JW, Schaffer ME, Mullenbrock S, Sholder G, Kasif S, Cooper GM. Immediate-early and delayed primary response genes are distinct in function and genomic architecture. Journal of Biological Chemistry. 2007;282(33):23981-23995. doi:10.1074/jbc.M702044200. PMID:17575275.
19. Vaughan-Shaw PG, Timofeeva M, Ooi LY, et al. Differential genetic influences over colorectal cancer risk and gene expression in large bowel mucosa. International Journal of Cancer. 2021;149(5):1100-1108. doi:10.1002/ijc.33616. PMID:33937989.
20. Vaughan-Shaw P, Ooi L, Timofeeva M, et al. Factors influencing patterns of gene expression in large bowel mucosa. bioRxiv [preprint]. 2022. doi:10.1101/2022.08.30.505238.
"""

    figure_legends = f"""# Figure legends

**Figure 1. Study objectives and dataset roles.** GSE44076 (246 HG-U219 arrays;
50 healthy, 98 adjacent-normal, 98 tumor) supports Task B field-effect discovery,
supporting Task A, and Task C development; GSE41258 supplies {external_arrays}
eligible HG-U133A patient-tissue arrays for secondary tumor-normal evaluation.
Arrows distinguish inference, internal validation, and external transfer; no
error bars or statistical tests are used. Abbreviations: CV, cross-validation.

**Figure 2. Sample inclusion flow.** Audited GEO arrays, tissue classes, paired
structure, exclusions, and the {external_patients}-patient external estimand are
shown. Counts follow CEL/metadata reconciliation; no inferential test or interval
is displayed.

**Figure 3. Raw-array quality control.** Cohort-wide boxplot, relative log
expression, MA, PCA, correlation, clustering, arrayQualityMetrics, and GPL96 NUSE
summaries are based on independently RMA-preprocessed CEL files. Samples required
two severe independent custom failures for exclusion; PCA separation alone did
not qualify. NUSE, normalized unscaled standard error; RLE, relative log expression.

**Figure 4. Pre- and post-RMA signal distributions.** Semi-transparent density
curves represent every array in GSE44076 (n=246) and GSE41258 (n=390), before and
after cohort-specific RMA. Curves are descriptive; no hypothesis test or error
bar is used. RMA, robust multi-array average.

**Figure 5. PCA, correlation, and clustering.** Unsupervised views use RMA
gene-expression values with samples colored by audited tissue class. PCA was a
diagnostic and not an exclusion criterion; no confidence intervals are shown.

**Figure 6. Adjacent-normal versus healthy differential expression.** Volcano
plots show U0 tissue-only and U1 age/sex-adjusted limma estimates for {tested_genes:,} genes
from 98 adjacent-normal and 50 healthy samples. Dashed lines mark BH FDR 0.05 and
absolute log2 fold change 0.5; red points satisfy both. BH, Benjamini-Hochberg.

**Figure 7. Unadjusted-adjusted concordance.** Each point is one gene; axes show
U0 and U1 log2 fold changes from the same 148 GSE44076 samples. The diagonal is
identity. The reported Pearson coefficient is descriptive; no error bars are used.

**Figure 8. Paired tumor versus adjacent-normal differential expression.** limma
patient fixed effects compare 98 complete pairs (196 arrays). Thresholds are BH
FDR 0.05 and absolute log2 fold change 0.5; no longitudinal interpretation is made.

**Figure 9. High-confidence field signature and gene distributions.** Heatmap
and representative distributions use GSE44076 RMA expression across 50 healthy,
98 adjacent-normal, and 98 tumor arrays. Tier 1 status comes from the configured
multi-evidence rule, not clustering; group summaries are cross-sectional.

**Figure 10. Tissue composition and evidence tiers.** MCP-counter 1.2.0 scores
for eight immune and two stromal populations are compared between 50 healthy and
98 adjacent-normal samples by the recorded two-group test with BH correction.
Boxplots show medians and interquartile ranges; whiskers follow the standard
1.5-IQR definition. Tier bars count genes after U0/U1/U2, QC, subgroup,
preprocessing, trajectory, and composition checks.

**Figure 11. Pathway enrichment.** Nonredundant GO Biological Process and
Reactome terms are shown for high-confidence and composition-stratified field
sets. Bar length is -log10 BH FDR. Over-representation used the tested mapped
gene universe; ranked panels are explicitly labeled separately.

**Figure 12. Supporting Task A validation.** Confusion counts are aggregated
repeated OOF predictions from three repeats of five-fold donor/patient-grouped
nested CV on 246 GSE44076 samples. Feature selection and tuning used the
training partitions after cohort-wide RMA. Bootstrap intervals are reported in
the text.

**Figure 13. Primary Task B discrimination and calibration.** ROC, precision-
recall, and calibration curves use aggregated repeated OOF predictions from 50
healthy and 98 adjacent-normal samples under grouped nested CV. The positive
class is adjacent-normal; confidence intervals use 1,000 donor/patient bootstrap
replicates. PR, precision-recall; ROC, receiver operating characteristic.

**Figure 14. Task B compact-panel selection.** Points show mean untouched
outer-fold macro-F1 and bars show outer-fold standard deviation for candidate
panel sizes. Panel size was selected only inside grouped inner CV using the
configured performance and Brier-loss tolerances.

**Figure 15. Secondary Task C discrimination, calibration, and compact-panel
selection.** Repeated grouped nested CV compares 98 tumor and 98 paired
adjacent-normal samples. ROC, PR, calibration, and panel-size curves were produced
without external labels; intervals use patient bootstrap where reported.

**Figure 16. Feature stability and threshold lock.** Feature frequency divides
by all 15 repeat-fold opportunities; strict stability requires frequency >=0.65
and sign consistency >=0.80. The threshold curve uses patient-aggregated repeated
GSE44076 OOF rank probabilities and locks {number(threshold_row['threshold'], 2)};
GSE41258 labels were unavailable to selection.

**Figure 17. External tumor-normal evaluation.** ROC, PR, calibration, and
confusion matrix use {external_arrays} canonical patient-tissue GSE41258 arrays
from {external_patients} patients, within-sample percentile ranks, the
GSE44076-locked threshold, and the two-gene common-platform transport refit.
Intervals are 95% patient-cluster bootstrap intervals from 1,000 replicates.

**Figure 18. External patient-structure and signature-intersection sensitivity.**
The primary all-canonical-tissue estimand is contrasted with one-array-per-patient
and threshold-0.5 sensitivities. The intersection identifies {', '.join(common_task_c)}
as present on GPL96 and {task_c_genes[0]} as missing. No external result influenced
gene, representation, panel-size, or threshold selection.
"""

    supplementary = """# Supplementary materials

Supplementary data include complete sample metadata; exclusion logs; CEL archive
and platform audits; probe-to-gene mappings; full U0/U1/U2/QC and paired limma
results; evidence tiers; composition and stress sensitivity; GO/Reactome and
ranked enrichment outputs; feature stability; fold-level performance;
acquisition-proxy and single-gene baselines; the GSE161023 plan, scores and results; task-specific permutation tests; threshold provenance; external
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
        "references.md": references,
        "figure_legends.md": figure_legends,
        "supplementary_materials.md": supplementary,
    }
    for filename, value in sections.items():
        write(filename, value)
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
collection method are the same variable and the {len(stress)} stress genes alone reach
macro-F1 {number(proxies.loc['handling_stress_genes', 'f1_macro'])}. It has no independent healthy-versus-adjacent validation. Task C is a separate tumor-transition model:
its cross-platform evaluation shows strong discrimination with incomplete
threshold and probability transport. No clinical-readiness claim is made.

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

Task B is the primary predictive endpoint. Grouped repeated nested CV keeps all
feature filtering, selection, scaling, hyperparameter search, calibration, and
panel-size choice within the relevant training boundary. The nested-policy mean
outer-fold macro-F1 was {number(task_b_nested['outer_fold_macro_f1_mean'])}.
The donor-bootstrap median and interval for aggregated OOF ROC-AUC were
{interval(task_b_ci, 'roc_auc')}. Near-perfect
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
clinical excellence.

## Permutation tests

Each task used 1,000 group-preserving permutations. Task A used its conditional
null, Task B the global donor-level label null, and Task C paired within-patient
exchangeability. All three attained p=
{number(permutation_by_task['permutation_p_value'].max(), 6)}, the minimum
attainable value {number(permutation_by_task['minimum_attainable_p_value'].max(), 6)};
this is reported as finite Monte Carlo resolution, not p=0.

## Uncertainty

Mean outer-fold scores, repeat variability, aggregated repeated OOF scores,
group-bootstrap intervals, and external patient-cluster intervals are distinct
estimands. The Task B donor-bootstrap median and interval for aggregated OOF
macro-F1 were {interval(task_b_ci, 'f1_macro')}. External ROC-AUC was
{number(external_primary['roc_auc'])} ({external_interval(external_ci, 'roc_auc')})
and macro-F1 was {number(external_primary['f1_macro'])}
({external_interval(external_ci, 'f1_macro')}).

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
| D. Confounding and biology | PARTIAL | Demographic, subgroup, MCP-counter, stress, QC, preprocessing, trajectory, and tier-specific enrichment sensitivities | Collection method is aliased with Task B class, and stress or depth markers nearly match the panel. No analysis of this cohort can resolve this |
| E. Modeling and external boundaries | PASS | Grouped nested selection; Task B primary; Task C secondary; locked GSE44076 threshold; exact model versus transport-refit distinction | Independent Task B cohort remains unavailable |
| F. Uncertainty | PASS | Separate fold and aggregated-OOF estimands, 1,000 group bootstraps, task-specific 1,000-permutation tests, calibration | Prospective uncertainty remains unavailable |
| G. Reproducibility | PARTIAL | Locked Python/R files and a checksummed result inventory | See the [raw-CEL audit](ai_audit/15_raw_reproduction_continuation.md) for current input and execution evidence. Historical TAR identity remains unresolved. |
| H. Manuscript content | PASS | Complete scientific sections, references, legends, ten tables and figure renderings | Submission metadata is tracked separately |
| I. Authorship and declarations | PARTIAL | The manuscript records the sole author, independent affiliation, correspondence, author contributions, funding, and competing interests | The author must confirm these fields and add an ethics statement for the reuse of public data |
| J. Independent Task B validation | BLOCKED | GSE44076 case status is aliased with acquisition protocol | Obtain approved Type I JGAD000785 access and verify cohort eligibility, sampling distance, and sites |

Overall decision is **partial publication readiness**. Review the raw-CEL
audit for the run-specific gates and historical archive identity.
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
