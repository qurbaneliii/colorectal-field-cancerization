"""The Phase 1 audit of labels, probes and main numbers: stored results and the checks themselves."""
import gzip
from io import StringIO
from pathlib import Path

import pandas as pd
import pytest

from scripts import audit_labels_and_probes as audit
from scripts import audit_recompute_claims as claims

ROOT = Path(__file__).resolve().parents[1]
AUDIT = ROOT / "results/audit_2027"
RECTUM = pd.Series({"group": "n1", "donor": "R3", "sex": "male", "age": "64", "fraction": ""})
CRYPTS = pd.Series({"group": "near", "donor": "PX12", "fraction": "bottom"})


def rectum_record(code: str = "N1", source: str = "Adjacent normal tissue, 1 cm away from tumor") -> dict:
    return {
        "source_name_ch1": source, "title": "AdjacentN_1cm_patient3", "description": f"CC03.{code}",
        "characteristics": ["tissue: normal", "rectal cancer patient 3", "gender: Male", "age: 64"],
        "files": [f"GSM1_CC03.{code}.txt.gz"],
    }


def crypt_record(code: str = "MT") -> dict:
    next_to = "mucosa next to tumor" if code == "MT" else "mucosa"
    return {
        "source_name_ch1": f"colonic {next_to}", "title": f"{next_to} bottom crypt fraction, px 12",
        "description": f"gene expression data from {code} bottom crypt fraction for px 12",
        "characteristics": [f"tissue: {next_to}"], "files": [f"GSM2_4812{code}-3.CEL.gz"],
    }


def test_label_checks_accept_the_right_record_and_reject_a_swapped_one():
    assert all(audit.check_rectum("GSM1", RECTUM, rectum_record()).values())
    swapped = audit.check_rectum("GSM1", RECTUM, rectum_record("N15", "Adjacent normal tissue, as far as possible"))
    assert not any(swapped[key] for key in ("source_agrees", "file_agrees", "description_agrees"))
    assert all(audit.check_crypts("GSM2", CRYPTS, crypt_record()).values())
    assert not any(audit.check_crypts("GSM2", CRYPTS, crypt_record("M")).values())


def test_raw_file_matching_finds_two_exchanged_columns():
    raw = pd.DataFrame({"a": range(50), "b": range(50, 0, -1), "c": [i * 7 % 50 for i in range(50)]})
    assert audit.match_columns(raw**2, raw)["own_raw_file_is_best_match"].all()
    exchanged = raw.rename(columns={"a": "b", "b": "a"})
    assert audit.match_columns(exchanged, raw)["own_raw_file_is_best_match"].tolist() == [False, False, True]


def test_probe_search_reports_gene_and_strand(tmp_path):
    probe = "ACGTTGCAAGGCTTACCGATCGGAT"
    fasta = tmp_path / "rna.fna.gz"
    with gzip.open(fasta, "wt") as handle:
        handle.write(f">NM_1.1 Homo sapiens one (ONE), mRNA\nCCCC{probe[:12]}\n{probe[12:]}TT\n")
        handle.write(f">NM_2.1 Homo sapiens two (TWO), mRNA\nGG{audit.reverse_complement(probe)}AA\n")
        handle.write(f">NM_3.1 Homo sapiens three (THREE), mRNA\nTTTT{probe[:21]}CCCC\n")
    sense, antisense, count = audit.transcript_hits({"p": probe}, fasta)
    assert count == 3
    assert sense == {"p": {"ONE": 25, "THREE": 21}} and antisense == {"p": {"TWO": 25}}


def test_every_near_and_far_label_agrees_with_geo():
    table = pd.read_csv(AUDIT / "label_audit.csv")
    assert table["accession"].value_counts().to_dict() == {"GSE90627": 128, "GSE97689": 92}
    checks = [c for c in table if "_agree" in c] + ["own_raw_file_is_best_match"]
    wrong = table[~table[checks].all(axis=1)]
    # One GEO description names the wrong crypt fraction. Its title, source and file name are right.
    assert wrong["geo_accession"].tolist() == ["GSM2575518"]
    assert [c for c in checks if not wrong.iloc[0][c]] == ["description_agrees"]
    manifest = pd.read_csv(ROOT / "data/metadata/phase_iv_sample_manifest.csv", dtype=str)
    group = manifest.set_index("geo_accession")["group"]
    assert table["manifest_group"].tolist() == group[table["geo_accession"]].tolist()


def test_marker_probes_measure_their_own_gene():
    table = pd.read_csv(AUDIT / "marker_probes.csv")
    assert len(table) == 8 and table["probes_or_clusters_for_gene"].eq(1).all()
    assert table["other_genes_same_strand"].isna().all()
    assert (table["sequences"] - table["sequences_fully_in_gene"]).between(0, 1).all()


def test_marker_summary_follows_from_the_stored_levels():
    levels = pd.read_csv(AUDIT / "marker_levels.csv")
    assert levels.groupby("gene").size().eq(128).all()
    fresh = pd.read_csv(StringIO(audit.marker_summary(levels).to_csv(index=False, float_format="%.6g")))
    pd.testing.assert_frame_equal(fresh, pd.read_csv(AUDIT / "marker_summary.csv"), rtol=1e-4, atol=1e-5)


def test_second_calculation_agrees_with_the_current_results():
    table = pd.read_csv(AUDIT / "recomputed_claims.csv")
    checked = table[table["committed"].notna()]
    assert len(checked) == 66 and checked["agrees"].astype(str).eq("True").all()
    current = pd.read_csv(ROOT / "results/phase_iv/comparison_results.csv").set_index(["comparison", "signature"])
    stored = table.set_index(["cohort", "quantity"])["committed"]
    for cohort, comparison in (("GSE97689", "near_vs_far_crypts"), ("GSE90627", "near_vs_far_rectum")):
        assert stored[(cohort, "tumor_direction: shift")] == pytest.approx(
            current.loc[(comparison, "tumor_direction"), "mean_difference"], abs=1e-5)


def test_permutation_check_ignores_a_group_that_is_not_compared():
    groups = ["case"] * 6 + ["healthy"] * 6
    values = pd.Series([float(i) for i in range(12)], pd.MultiIndex.from_arrays([groups, range(12)]))
    third = pd.Series([50.0] * 8, pd.MultiIndex.from_arrays([["other"] * 8, range(20, 28)]))
    alone = claims.p_labels([values], "case", "healthy")
    assert alone < 0.01
    assert claims.p_labels([pd.concat([values, third])], "case", "healthy") == alone
