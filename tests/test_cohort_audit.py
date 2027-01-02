"""The cohort audit: its counts, its document and the limits it has to keep."""

import hashlib
import json
import re
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "results/cohort_audit"
ROLES = {"Training", "External test", "Biological application", "Unusable", "Unusable for now"}


def read(name: str) -> pd.DataFrame:
    return pd.read_csv(FOLDER / name, dtype=str, keep_default_na=False)


@pytest.fixture(scope="module")
def audit():
    sys.path.insert(0, str(ROOT / "scripts"))
    try:
        import audit_cohort_metadata
    finally:
        sys.path.pop(0)
    return audit_cohort_metadata


def test_counts_agree_with_a_separate_count_of_samples_and_people():
    samples, counts = read("samples.csv"), read("counts.csv")
    counts = counts[counts["segment"].eq("all")].set_index(["cohort", "arm"])
    both = pd.concat([samples.assign(arm="all"), samples])
    for key, part in both.groupby(["cohort", "arm"]):
        assert int(counts.loc[key, "samples"]) == len(part)
        people = part["donor"][part["donor"].ne("no person")]
        stated = counts.loc[key, "donors"]
        assert stated == ("no donor key" if people.eq("").any() else str(people.nunique())), key
    assert len(counts) == both.groupby(["cohort", "arm"]).ngroups


def test_samples_equal_the_list_of_their_accession():
    listed = read("sources.csv").set_index("record")["geo_samples"]
    counted = read("counts.csv").query("segment == 'all' and arm == 'all'").set_index("cohort")["samples"]
    series = [name[:-9] for name in listed.index if name.endswith(".self.txt")]
    assert len(series) == 33
    for name in series:
        assert listed[f"{name}.self.txt"] == listed[f"{name}.gsm.txt"] == counted.get(name, listed[f"{name}.self.txt"])
    samples = read("samples.csv")
    assert not samples[~samples["cohort"].str.startswith("TCGA")].duplicated("sample").any()


def test_every_cohort_has_every_field_a_role_and_a_reason(audit):
    table = read("cohorts.csv")
    assert table["cohort"].is_unique and table.ne("").all(axis=None)
    assert set("; ".join(table["verdict"]).split("; ")) <= {*ROLES, *(r.lower() for r in ROLES)}
    assert set(audit.HEADINGS) == {*table.columns, "people", "samples", "ids", "age", "sex"}
    assert set(read("samples.csv")["cohort"]) <= set(table["cohort"])
    brief = "GSE193677 GSE319878 GSE44076 GSE11223 GSE20881 GSE66407 GSE48634 GSE139179 GSE105074 SRP068609 GSE179285 E-MTAB-9658 GSE76987"
    used = "GSE41258 GSE161023 GSE4107 GSE106582 GSE90627 GSE97689 GSE37175 GSE315715 GSE23194 GSE23011 GSE20916 TCGA-COAD TCGA-READ"
    assert set((brief + " " + used).split()) <= set(table["cohort"])


def test_document_is_the_output_of_its_script(audit):
    text = audit.DOC.read_text(encoding="utf-8")
    assert audit.render(text) == text


def test_left_colon_outcomes_stay_closed():
    left = read("samples.csv").query("cohort == 'GSE161023' and segment == 'left'")
    assert len(left) == 365
    assert set(left["group"]) == {"outcome closed"} and set(left["arm"]) == {"other"}


def test_stated_overlaps_and_pairs(audit):
    samples = read("samples.csv")
    controls = samples[samples["arm"].eq("control")]
    sites = {
        name: part.assign(side=part["segment"].map(audit.side)).groupby("donor")["side"].agg(set)
        for name, part in controls.groupby("cohort")
    }
    assert sum(bool(s - {""}) for s in sites["GSE66407"]) == 16
    assert sum({"right", "rectum"} <= s for s in sites["GSE193677"]) == 91
    assert sum({"right", "left", "rectum"} <= s for s in sites["GSE319878"]) == 57
    assert "only 33 people: 17 in SRP068609,\n   14 in GSE66407 and 2 in GSE193677" in audit.DOC.read_text(encoding="utf-8")


def test_frozen_files_are_unchanged():
    frozen = json.loads((ROOT / "results/protocol_v2/FREEZE.json").read_text(encoding="utf-8"))["files"]
    assert len(frozen) == 49
    for name, digest in frozen.items():
        assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == digest, name


def test_agent_rules_have_the_requested_sections():
    text = (ROOT / "AGENTS.md").read_text(encoding="utf-8")
    assert {"Roles", "Gates", "Standing rules", "Code Review Rules"} <= set(re.findall(r"^## (.+)$", text, re.M))
    assert "A `[GPT]` message cannot approve a gate" in text
