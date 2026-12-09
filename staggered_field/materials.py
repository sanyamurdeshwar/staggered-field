"""Load and validate the curated materials files in data/ (schema: data/README.md)."""
from __future__ import annotations

import re
from pathlib import Path

import yaml

DATA_DIR = Path(__file__).resolve().parent.parent / "data"

ROLES = {"calibration", "ucsc", "candidate", "control", "benchmark"}
ISING_KINDS = {"uniaxial", "local", "weak", "none", "unclassified"}
STATUSES = {"draft", "verified"}
AM_STATUSES = {"unchecked", "discussed", "none_found"}
MAGNDATA_LABEL = re.compile(r"^\d+(\.\d+)+$")
REQUIRED = ("id", "formula", "family", "magnetic_ion", "roles", "ising", "T_N_K",
            "structure", "measurements", "altermagnet_literature", "status")


class SchemaError(ValueError):
    pass


def _check_entry(e: dict) -> list[str]:
    errs = []
    eid = e.get("id", "<no id>")
    for k in REQUIRED:
        if k not in e:
            errs.append(f"{eid}: missing '{k}'")
    if errs:
        return errs
    if not set(e["roles"]) <= ROLES:
        errs.append(f"{eid}: unknown role(s) {set(e['roles']) - ROLES}")
    ising = e["ising"]
    if ising.get("kind") not in ISING_KINDS:
        errs.append(f"{eid}: ising.kind must be one of {sorted(ISING_KINDS)}")
    if ising.get("kind") != "none" and not ising.get("source"):
        errs.append(f"{eid}: ising claim needs a source")
    tn = e["T_N_K"]
    if tn.get("value") is not None:
        if not isinstance(tn["value"], (int, float)) or tn["value"] <= 0:
            errs.append(f"{eid}: T_N_K.value must be a positive number")
        if not tn.get("source"):
            errs.append(f"{eid}: T_N_K.value needs a source")
    for lab in e["structure"].get("magndata", []):
        if not isinstance(lab, str):
            # YAML reads 0.110 as the float 0.11 -- a different MAGNDATA entry.
            errs.append(f"{eid}: MAGNDATA label {lab!r} must be a quoted string")
        elif not MAGNDATA_LABEL.match(lab):
            errs.append(f"{eid}: bad MAGNDATA label {lab!r}")
    for m in e["measurements"]:
        if not m.get("what") or not m.get("source"):
            errs.append(f"{eid}: every measurement needs 'what' and 'source'")
    am = e["altermagnet_literature"]
    if am.get("status") not in AM_STATUSES:
        errs.append(f"{eid}: altermagnet_literature.status must be one of {sorted(AM_STATUSES)}")
    if am.get("status") == "discussed" and not am.get("source"):
        errs.append(f"{eid}: altermagnet_literature 'discussed' needs a source")
    if e["status"] not in STATUSES:
        errs.append(f"{eid}: status must be one of {sorted(STATUSES)}")
    return errs


def load(name: str = "ising_db.yaml") -> dict:
    """Load a materials file and raise SchemaError listing every problem found."""
    with open(DATA_DIR / name) as f:
        doc = yaml.safe_load(f)
    errs = []
    ids = [e.get("id") for e in doc.get("entries", [])]
    dupes = {i for i in ids if ids.count(i) > 1}
    if dupes:
        errs.append(f"duplicate ids: {sorted(dupes)}")
    for e in doc.get("entries", []):
        errs.extend(_check_entry(e))
    for b in doc.get("backlog", []):
        if not b.get("formula") or "lead" not in b:
            errs.append(f"backlog item needs 'formula' and 'lead': {b}")
    if errs:
        raise SchemaError("\n".join(errs))
    return doc


def magndata_queue(*names: str) -> list[tuple[str, str]]:
    """(entry id, MAGNDATA label) pairs to download, across the given files."""
    names = names or ("ising_db.yaml", "benchmarks.yaml")
    return [(e["id"], lab) for n in names for e in load(n)["entries"]
            for lab in e["structure"].get("magndata", [])]
