"""Use the public Ikuta 2024 supplement for eligibility counts and a gene-direction check.

Summary-level evidence only. No classifier is scored and no controlled-access file is involved.
"""

import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from src.data.provenance import file_sha256  # noqa: E402

WORKBOOK_SHA = "9533e980cc8d384f2a262e84878039acf4a30836a1f9e5748bea32a6e8b3e910"
DE = ROOT / "results/tables/supplementary_full_raw_cel_de_results.csv"
FIELD = ROOT / "results/tables/table_4_high_confidence_field_signature.csv"
PLAN = ROOT / "reports/task_b_forensics/HEADER_AND_DIRECTION_PLAN.md"
AMENDMENT = PLAN.with_name("IKUTA_PLAN_AMENDMENT.md")
MODEL = "U1_age_sex_adjusted"
FIXED = ["CLC", "DYNC1H1", "FOS", "VIP", "SNORA12", "EGR1", "CCN1"]
TABLES = {  # sheet position, comparison, required words in the sheet title, role
    5: ("T2-4 CRC, left colorectum", ["left-sided", "T2–4"], "primary"),
    6: ("Tis-T1 CRC, left colorectum", ["left-sided", "Tis–T1"], "secondary"),
    7: ("T2-4 CRC, right colon", ["right-sided", "T2–4"], "secondary"),
    8: ("Tis-T1 CRC, right colon", ["right-sided", "Tis–T1"], "secondary"),
    9: ("T2-4 CRC, terminal ileum", ["terminal ileum", "T2–4"], "secondary"),
}
CRC = ["Tis–T1 CRC", "T2–4 CRC"]


def sheet(book, index):
    rows = list(book[book.sheetnames[index]].iter_rows(values_only=True))
    keep = [i for i, name in enumerate(rows[2]) if name and len(str(name)) < 60]
    frame = pd.DataFrame([[row[i] for i in keep] for row in rows[3:]],
                         columns=[rows[2][i] for i in keep]).dropna(how="all")
    return str(rows[0][0]), frame


def gene_table(book, index, words):
    title, frame = sheet(book, index)
    if any(word.lower() not in title.lower() for word in words):
        raise ValueError(f"Unexpected sheet: {title}")
    frame = frame.iloc[:, :4].set_axis(["gene", "log2fc", "p", "fdr"], axis=1).dropna()
    frame = frame.astype({"log2fc": float, "fdr": float})
    if (frame.log2fc.abs() <= 0.8).any() or (frame.fdr >= 0.01).any():
        raise ValueError(f"Rows outside the authors' stated thresholds: {title}")
    if frame.gene.duplicated().any():
        raise ValueError(f"Repeated gene: {title}")
    return frame.set_index("gene").log2fc


def compare(published, own):
    """Cross-tabulate signs of two contrasts over the genes that both report."""
    shared = published.index.intersection(own.index)
    a, b = published[shared] > 0, own[shared] > 0
    table = np.array([[(a & b).sum(), (a & ~b).sum()], [(~a & b).sum(), (~a & ~b).sum()]])
    n = len(shared)
    expected = (a.mean() * b.mean() + (~a).mean() * (~b).mean()) if n else np.nan
    return dict(listed_genes=len(published), shared_genes=n, up_up=int(table[0, 0]),
                up_down=int(table[0, 1]), down_up=int(table[1, 0]), down_down=int(table[1, 1]),
                concordance=float((a == b).mean()) if n else np.nan, expected_concordance=expected,
                fisher_p=float(fisher_exact(table).pvalue) if n else np.nan), shared


def holm(p):
    p = np.asarray(p, float)
    order, out = np.argsort(p), np.empty(len(p))
    out[order] = np.minimum(np.maximum.accumulate(p[order] * np.arange(len(p), 0, -1)), 1)
    return out


def interval_width(cases, controls, auc=0.70):
    q1, q2 = auc / (2 - auc), 2 * auc**2 / (1 + auc)
    var = (auc * (1 - auc) + (cases - 1) * (q1 - auc**2) + (controls - 1) * (q2 - auc**2))
    return 3.92 * np.sqrt(var / (cases * controls))


def eligibility(book):
    patients, samples = sheet(book, 1)[1], sheet(book, 2)[1]
    patients = patients[patients["RNA-seq data"].eq("Yes")].set_index("Patient ID")
    samples = samples[samples["RNA-seq data"].eq("Yes")]
    normal = samples[samples["Sample type"].eq("Normal") & samples.Location.ne("TNT")]
    if len(patients) != 78 or len(samples) != 388 or len(samples[samples["Sample type"].eq("Normal")]) != 319:
        raise ValueError("The tables disagree with the published totals")
    tumour = samples[samples["Sample type"].eq("Cancer")].groupby("Patient ID").Location.agg(set)
    rows = []
    sites = {"any site": None, "left colorectum": ["D", "S", "R"], "right colon": ["C", "A"],
             **{s: [s] for s in ["TI", "C", "A", "D", "S", "R"]}}
    for name, codes in sites.items():
        part = normal if codes is None else normal[normal.Location.isin(codes)]
        kind = part.groupby("Patient ID")["Patient type"].first()
        control, case = kind[kind.eq("Healthy")].index, kind[kind.isin(CRC)].index
        remote = [d for d in case if d in tumour.index
                  and not (tumour[d] & set(codes or []))] if codes else []
        row = dict(site=name, healthy_donors=len(control), crc_donors=len(case),
                   advanced_crc_donors=int(kind.eq("T2–4 CRC").sum()),
                   interval_width_auc_0_70=interval_width(len(case), len(control)),
                   crc_donors_with_known_tumour_elsewhere=len(remote) if codes else np.nan)
        rows.append(row)
    kind = patients["Patient type"]
    hospital = pd.crosstab(patients.Hospital, kind)
    task = patients[kind.isin(["Healthy", *CRC])]
    x = np.column_stack([np.ones(len(task)), task["Patient type"].isin(CRC), task.Hospital.eq("NCCHE")])
    advanced = task[task["Patient type"].isin(["Healthy", "T2–4 CRC"])]
    tab = pd.crosstab(advanced.Hospital, advanced["Patient type"])
    findings = dict(
        rank_intercept_crc_hospital=int(np.linalg.matrix_rank(x.astype(float))),
        advanced_vs_healthy_hospital_fisher_p=float(fisher_exact(tab).pvalue),
        median_age={k: float(v) for k, v in patients.groupby("Patient type").Age.median().items()},
        chemotherapy_before_sampling=patients["Chemotherapy for CRC before sampling"].value_counts(
            ).to_dict())
    return pd.DataFrame(rows), hospital, findings


def run(workbook, out):
    if file_sha256(workbook) != WORKBOOK_SHA:
        raise ValueError("The supplement differs from the pinned file")
    from openpyxl import load_workbook  # optional: needed only for this run

    book = load_workbook(workbook, read_only=True)
    counts, hospital, findings = eligibility(book)
    de = pd.read_csv(DE).query("model == @MODEL and contrast == 'adjacent_vs_healthy'")
    own = de.set_index("gene_symbol").log2_fold_change
    if own.index.duplicated().any() or own.empty:
        raise ValueError("Unexpected GSE44076 contrast")
    field = pd.read_csv(FIELD).gene_symbol
    results, genes, fixed = [], [], []
    for index, (name, words, role) in TABLES.items():
        published = gene_table(book, index, words)
        row, shared = compare(published, own)
        listed = field[field.isin(shared)]
        results.append(dict(comparison=name, role=role, **row, field_signature_listed=len(listed),
                            field_signature_same_sign=int(
                                ((published[listed] > 0) == (own[listed] > 0)).sum())))
        if role == "primary":
            genes = pd.DataFrame(dict(gene=shared, ikuta_log2fc=published[shared].to_numpy(),
                                      gse44076_log2fc=own[shared].to_numpy(),
                                      in_field_signature=shared.isin(field)))
        for g in FIXED:
            fixed.append(dict(comparison=name, gene=g, listed=g in published.index,
                              ikuta_log2fc=published.get(g, np.nan), gse44076_log2fc=own.get(g, np.nan)))
    results = pd.DataFrame(results)
    second = results.role.eq("secondary") & results.fisher_p.notna()
    results["fisher_p_holm"] = np.nan
    results.loc[second, "fisher_p_holm"] = holm(results.loc[second, "fisher_p"])
    out.mkdir(parents=True, exist_ok=False)
    for name, frame in dict(direction_concordance=results, primary_shared_genes=genes,
                            fixed_genes=pd.DataFrame(fixed), eligible_donors_by_site=counts).items():
        frame.to_csv(out / f"{name}.csv", index=False)
    hospital.to_csv(out / "hospital_by_diagnosis.csv")
    manifest = dict(
        experiment="IKUTA-DEG-03",
        commit=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, cwd=ROOT).strip(),
        script_sha256=file_sha256(Path(__file__)), workbook_sha256=WORKBOOK_SHA,
        workbook_source="EMBL-EBI BioStudies S-EPMC11546198, 12943_2024_2159_MOESM7_ESM.xlsx",
        findings=findings,
        input_sha256={str(p.relative_to(ROOT)): file_sha256(p) for p in (DE, FIELD, PLAN, AMENDMENT)},
        output_sha256={p.name: file_sha256(p) for p in sorted(out.glob("*.csv"))})
    (out / "run.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n")
    for frame in (results.T, counts, hospital, pd.DataFrame(fixed).query("listed")):
        print(frame.to_string(), end="\n\n")
    print(json.dumps(findings, ensure_ascii=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    run(args.workbook, args.out)
