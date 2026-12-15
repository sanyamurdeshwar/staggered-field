"""Tests for the literature check (data/literature_check.yaml) and the shortlist script.

These need no MAGNDATA files: the pipeline facts come from the committed
results/screen/screen.json.
"""
import copy
import subprocess
import sys
from pathlib import Path

import pytest

from staggered_field import literature as L

ROOT = Path(__file__).resolve().parent.parent


@pytest.fixture(scope="module")
def doc():
    return L.load()


@pytest.fixture(scope="module")
def rows():
    return L.screen_rows()


def test_file_is_valid(doc):
    assert L.validate(doc) == []


def test_every_degree_3_compound_has_exactly_one_entry(doc, rows):
    cov = L.coverage(doc, rows)
    assert cov["missing"] == [] and cov["extra"] == []
    assert cov["screened"] == len(doc["entries"])


def test_shortlist_rules_hold(doc, rows):
    for e in L.join(doc, rows):
        if e["decision"] != "shortlist":
            continue
        assert L.check(e, "prior_altermagnet")["status"] in ("none_found", "family", "catalogued"), e["formula"]
        assert L.check(e, "prior_field_selection")["status"] == "none_found", e["formula"]
        assert L.check(e, "measurements")["status"] == "yes", e["formula"]
        assert e["n_min"] >= 3 and "altermagnet" in e["am_type"] and "no altermagnetic" not in e["am_type"]


def test_huang_table_iv_materials_are_marked_known(doc):
    """Materials Huang et al. already propose for field selection must not be shortlisted."""
    entries = {e["formula"]: e for e in doc["entries"]}
    for f in ["MnF2", "CrSb", "Ba2MnSi2O7", "MnTe2", "Cd2Os2O7", "Ho2Ge2O7", "CuSrTe2O6", "DyFeO3", "KMnF3"]:
        assert entries[f]["decision"] == "known", f
        assert L.check(entries[f], "prior_field_selection")["status"] == "proposed", f


def test_shortlist_was_checked_against_the_noncollinear_catalogues(doc):
    """Every shortlisted compound was looked up in the spin-group tables and the staggered-field papers."""
    for e in doc["entries"]:
        if e["decision"] != "shortlist":
            continue
        pa, pf = L.check(e, "prior_altermagnet"), L.check(e, "prior_field_selection")
        checked = " ".join(pa.get("checked", []))
        assert "xiao2024" in checked and "luo2026" in checked and "hu2025" in checked, e["formula"]
        assert any(c.startswith("alben1975") for c in pf.get("checked", [])), e["formula"]
        if pa["status"] == "catalogued":
            assert "xiao2024" in pa["sources"], e["formula"]


def test_compounds_called_altermagnets_in_noncollinear_papers_are_known(doc):
    entries = {e["formula"]: e for e in doc["entries"]}
    for f in ["BaCuTe2O6", "Fe2RbF6", "CrHoWO6"]:
        assert entries[f]["decision"] == "known", f
        assert L.check(entries[f], "prior_altermagnet")["status"] == "named", f
    dgg = entries["Dy3Ga5O12"]     # induced staggered field studied by Steiner et al. (1980)
    assert dgg["decision"] == "known"
    assert L.check(dgg, "prior_field_selection")["sources"] == ["steiner1980"]


def _entry(**kw):
    e = dict(formula="X1", decision="shortlist", tier=1, reason="test",
             checks=dict(prior_altermagnet=dict(status="none_found", checked=["web: X1 altermagnet"]),
                         prior_field_selection=dict(status="none_found", checked=["huang2026 Table IV"]),
                         measurements=dict(status="yes", sources=["https://example.org/x1"])))
    e.update(kw)
    return e


def _doc(*entries):
    return dict(references={"ref1": {"title": "t", "url": "https://example.org/ref"}}, entries=list(entries))


def test_minimal_valid_entry():
    assert L.validate(_doc(_entry())) == []


def test_catalogued_compound_may_be_shortlisted_but_needs_a_source():
    e = _entry()
    e["checks"]["prior_altermagnet"].update(status="catalogued", sources=["ref1"])
    assert L.validate(_doc(e)) == []
    e["checks"]["prior_altermagnet"]["sources"] = []
    assert any("needs at least one source" in x for x in L.validate(_doc(e)))


@pytest.mark.parametrize("mutate, message", [
    (lambda e: e["checks"]["prior_altermagnet"].update(status="studied", sources=["ref1"]), "already labeled"),
    (lambda e: e["checks"]["prior_altermagnet"].update(status="named", sources=["ref1"]), "already labeled"),
    (lambda e: e["checks"]["prior_field_selection"].update(status="proposed", sources=["ref1"]), "field selection"),
    (lambda e: e["checks"]["measurements"].update(sources=[]), "needs at least one source"),
    (lambda e: e["checks"]["measurements"].update(sources=["ref2"]), "neither an https URL"),
    (lambda e: e["checks"]["prior_altermagnet"].pop("checked"), "must list what was checked"),
    (lambda e: e["checks"]["measurements"].update(status="maybe"), "not in"),
    (lambda e: e.pop("tier"), "tier 1 or 2"),
    (lambda e: e.update(decision="perhaps"), "decision must be"),
    (lambda e: e.update(reason="x" * 300), "one line"),
    (lambda e: e["checks"].update(colour=dict(status="yes")), "unknown check"),
])
def test_validator_catches(mutate, message):
    e = copy.deepcopy(_entry())
    mutate(e)
    errs = L.validate(_doc(e))
    assert any(message in x for x in errs), errs


def test_duplicate_formula_is_caught():
    assert any("duplicate" in x for x in L.validate(_doc(_entry(), _entry())))


def test_am_type_and_cryostat():
    assert L.am_type("altermagnet (spin-flip by rotation)") == "collinear altermagnet"
    assert "DAG-type" in L.am_type("non-collinear; subsystems: altermagnet, altermagnet, altermagnet")
    assert "mixed (1 of 2" in L.am_type("non-collinear; subsystems: altermagnet, not symmetry-compensated")
    assert "no altermagnetic" in L.am_type("non-collinear; subsystems: not symmetry-compensated")
    assert [L.cryostat(t) for t in (38, 2.5, 0.8, 0.15, None)] == ["4He", "4He", "3He", "dilution", "?"]


def test_shortlist_script(tmp_path):
    res = subprocess.run([sys.executable, str(ROOT / "scripts" / "shortlist.py"), "--out", str(tmp_path)],
                         capture_output=True, text=True, cwd=ROOT)
    assert res.returncode == 0, res.stderr
    text = (tmp_path / "shortlist.md").read_text()
    assert "## Tier 1" in text and "## Details and sources for the shortlist" in text
    assert "Er3Ga5O12" in text and "| Al5Dy3O12 |" in text          # a shortlisted and a known entry
    full = (tmp_path / "literature_check.md").read_text()
    assert "## Not reviewed yet" in full


# ------------------------------------------------------------------ Chen et al. (Nature 2025) catalogue
def _chen():
    sys.path.insert(0, str(ROOT / "scripts"))
    import compare_chen2025
    return compare_chen2025


def test_chen_list_parsed_completely():
    chen = _chen().load_chen()
    ids = [c["magndata_id"] for c in chen if c["magndata_id"]]
    assert len(chen) == 203 and len(ids) == 199 and len(set(ids)) == 199


def test_every_chen_altermagnet_is_a_collinear_altermagnet_for_us(rows):
    m = _chen()
    c = m.compare(rows, m.load_chen())
    assert c["theirs_as_ours"] == {"collinear altermagnet": 199}


def test_chen_listed_compounds_are_marked_named_and_not_shortlisted(doc, rows):
    ids = {c["magndata_id"] for c in _chen().load_chen() if c["magndata_id"]}
    for e in L.join(doc, rows):
        if any(l in ids for l in e["labels"]):
            assert e["decision"] != "shortlist", e["formula"]
            assert L.check(e, "prior_altermagnet")["status"] in ("named", "studied"), e["formula"]
