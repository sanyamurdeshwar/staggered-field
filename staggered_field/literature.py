"""Literature check of the screened compounds (data/literature_check.yaml).

The file holds only claims from the literature, each with its sources. Facts
that come from our own pipeline (T_N, degree, P(H), altermagnet type, MAGNDATA
labels) are not repeated there: they are joined in from results/screen/screen.json.

Rules enforced by validate():
  - every check's status comes from a fixed vocabulary;
  - every positive claim has at least one source (an https URL or a key of the
    file's `references` section);
  - a "none_found" claim lists what was checked (search queries or documents);
  - a shortlisted compound has no prior altermagnet label, no prior field-selection
    proposal, and measured bulk magnetic data. Being "catalogued" (listed in a
    spin-group table as spin-split / even-parity, without being called an
    altermagnet or studied on its own) does not block the shortlist, but the
    shortlist reports it.
"""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "literature_check.yaml"
SCREEN = ROOT / "results" / "screen" / "screen.json"

DECISIONS = ["shortlist", "known", "not_shortlisted", "not_reviewed"]
VOCAB = {
    "prior_altermagnet": ["studied", "named", "catalogued", "family", "none_found", "not_checked"],
    "prior_field_selection": ["observed", "proposed", "none_found", "not_checked"],
    "ising": ["yes", "partial", "no", "unknown", "not_checked"],
    "samples": ["single_crystals", "powder_only", "unknown", "not_checked"],
    "measurements": ["yes", "no", "unknown", "not_checked"],
    "structure": ["confirmed", "single_study", "disputed", "unknown", "not_checked"],
}
NEEDS_NO_SOURCE = {"none_found", "not_checked", "unknown"}
# prior_altermagnet statuses a shortlisted compound may have
SHORTLIST_PRIOR_AM = ("none_found", "family", "catalogued")
ENTRY_KEYS = {"formula", "name", "decision", "tier", "priority", "reason", "checks"}
CHECK_KEYS = {"status", "note", "sources", "checked"}

# lab temperature ranges; the boundaries depend on the cryostat (confirm with UCSC)
CRYO = [(2.0, "4He"), (0.3, "3He"), (0.0, "dilution")]


class LiteratureError(ValueError):
    pass


def load(path: Path | str = DATA) -> dict:
    return yaml.safe_load(Path(path).read_text())


def check(e: dict, name: str) -> dict:
    return (e.get("checks") or {}).get(name) or {"status": "not_checked"}


def validate(doc: dict) -> list[str]:
    """Return a list of problems (empty when the file is valid)."""
    errs = []
    refs = doc.get("references") or {}
    for k, v in refs.items():
        if not str(v.get("url", "")).startswith("https://"):
            errs.append(f"reference {k}: url must start with https://")
    seen = set()
    for i, e in enumerate(doc.get("entries") or []):
        f = e.get("formula")
        where = f"entry {i} ({f})"
        if not isinstance(f, str) or not f:
            errs.append(f"{where}: missing formula")
            continue
        if f in seen:
            errs.append(f"{where}: duplicate formula")
        seen.add(f)
        extra = set(e) - ENTRY_KEYS
        if extra:
            errs.append(f"{where}: unknown keys {sorted(extra)}")
        d = e.get("decision")
        if d not in DECISIONS:
            errs.append(f"{where}: decision must be one of {DECISIONS}")
        if not isinstance(e.get("reason"), str) or not e["reason"].strip():
            errs.append(f"{where}: missing reason")
        elif "\n" in e["reason"].strip() or len(e["reason"]) > 220:
            errs.append(f"{where}: reason must be one line (<= 220 characters)")
        if d == "shortlist" and e.get("tier") not in (1, 2):
            errs.append(f"{where}: shortlisted entries need tier 1 or 2")
        if d != "shortlist" and "tier" in e:
            errs.append(f"{where}: tier is only for shortlisted entries")
        for name, c in (e.get("checks") or {}).items():
            if name not in VOCAB:
                errs.append(f"{where}: unknown check {name}")
                continue
            extra = set(c) - CHECK_KEYS
            if extra:
                errs.append(f"{where}/{name}: unknown keys {sorted(extra)}")
            st = c.get("status")
            if st not in VOCAB[name]:
                errs.append(f"{where}/{name}: status {st!r} not in {VOCAB[name]}")
            srcs = c.get("sources") or []
            for s in srcs:
                if not (str(s).startswith("https://") or s in refs):
                    errs.append(f"{where}/{name}: source {s!r} is neither an https URL nor a reference key")
            if st not in NEEDS_NO_SOURCE and not srcs and not (name == "samples" and c.get("note")):
                errs.append(f"{where}/{name}: status {st!r} needs at least one source")
            if st == "none_found" and not c.get("checked"):
                errs.append(f"{where}/{name}: 'none_found' must list what was checked")
        if d == "shortlist":
            if check(e, "prior_altermagnet")["status"] not in SHORTLIST_PRIOR_AM:
                errs.append(f"{where}: shortlisted but already labeled an altermagnet")
            if check(e, "prior_field_selection")["status"] in ("observed", "proposed"):
                errs.append(f"{where}: shortlisted but field selection already proposed/observed")
            if check(e, "measurements")["status"] != "yes":
                errs.append(f"{where}: shortlisted without measured bulk magnetic data")
    return errs


def screen_rows(path: Path | str = SCREEN) -> list[dict]:
    return json.loads(Path(path).read_text())


def am_type(text: str | None) -> str:
    """Short altermagnet type from the pipeline's label."""
    if not text:
        return "?"
    if not text.startswith("non-collinear"):
        return "collinear altermagnet" if text.startswith("altermagnet") else text
    subs = text.split("subsystems: ", 1)[-1].split(" (uncertain")[0].split(", ")
    n_am = sum(s.startswith("altermagnet") for s in subs)
    if n_am == len(subs):
        return f"non-collinear, all {n_am} subsystems altermagnetic (DAG-type)"
    if n_am:
        return f"non-collinear, mixed ({n_am} of {len(subs)} subsystems altermagnetic)"
    return "non-collinear, no altermagnetic subsystem"


def type_rank(am: str) -> int:
    """Order for presenting candidates: DAG-type, then collinear, then mixed, then the rest."""
    return 0 if "DAG-type" in am else 1 if am == "collinear altermagnet" else 2 if "mixed" in am else 3


def cryostat(tn: float | None) -> str:
    if tn is None:
        return "?"
    return next(label for lo, label in CRYO if tn >= lo)


def join(doc: dict, rows: list[dict]) -> list[dict]:
    """Literature entries plus the pipeline facts for every degree >= 3 compound."""
    by_formula = defaultdict(list)
    for r in rows:
        if r["dropped_at"] is None and (r["n_min"] or 0) >= 3:
            by_formula[r["formula"]].append(r)
    out = []
    entries = {e["formula"]: e for e in doc.get("entries") or []}
    for f, rs in by_formula.items():
        rs = sorted(rs, key=lambda r: (r["n_min"], [int(x) for x in r["label"].split(".")]))
        rep = rs[0]                      # lowest degree among this compound's degree >= 3 phases
        tns = sorted(r["T_N"] for r in rs if r["T_N"] is not None)
        e = dict(entries.get(f) or {"formula": f, "decision": "missing", "reason": "no entry"})
        e.update(labels=[r["label"] for r in rs], n_min=rep["n_min"], polynomials=rep.get("polynomials") or [],
                 T_N=(tns[0], tns[-1]) if tns else None, am_type=am_type(rep["altermagnet"]),
                 doped=all(r.get("doped") for r in rs), ising_tag=min(rs, key=lambda r: r["ising_rank"])["ising"])
        e["cryostat"] = cryostat(e["T_N"][0] if e["T_N"] else None)
        out.append(e)
    return out


def coverage(doc: dict, rows: list[dict]) -> dict:
    joined = join(doc, rows)
    screened = {e["formula"] for e in joined}
    listed = {e["formula"] for e in doc.get("entries") or []}
    return dict(screened=len(screened), missing=sorted(screened - listed), extra=sorted(listed - screened),
                decisions=Counter(e["decision"] for e in joined))
