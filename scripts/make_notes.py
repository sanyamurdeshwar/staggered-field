"""Write measurement notes to results/notes/<ENTRY>.md.

    python scripts/make_notes.py                 # entries with role 'ucsc' (DAG, CoF2)
    python scripts/make_notes.py DAG CoF2 DGG    # any database entries
    python scripts/make_notes.py --all           # every entry whose coupling is allowed

Uses the first MAGNDATA label of each entry (data/ising_db.yaml); files from data/mcifs/.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from staggered_field import materials
from staggered_field.ingest.mcif import read_mcif
from staggered_field.notes import build_notes, render
from staggered_field.pipeline import analyze_file

ROOT = Path(__file__).resolve().parent.parent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("entries", nargs="*")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--mcif-dir", default=str(ROOT / "data" / "mcifs"))
    args = ap.parse_args()
    db = {e["id"]: e for e in materials.load()["entries"]}
    if args.entries:
        ids = args.entries
    elif args.all:
        ids = list(db)
    else:
        ids = [i for i, e in db.items() if "ucsc" in e["roles"]]
    out = ROOT / "results" / "notes"
    out.mkdir(parents=True, exist_ok=True)
    index = ["# Measurement notes", "", "| Entry | MAGNDATA | Coupling | Note |", "|---|---|---|---|"]
    for eid in ids:
        e = db[eid]
        labels = e["structure"].get("magndata") or []
        if not labels:
            print(f"{eid}: no MAGNDATA structure yet, skipped")
            continue
        path = Path(args.mcif_dir) / f"{labels[0]}.mcif"
        rec = analyze_file(path, with_polynomials=False)
        if rec.n_min is None or rec.has_T or rec.has_PT:
            index.append(f"| {eid} | {labels[0]} | {rec.verdict} | — |")
            print(f"{eid}: {rec.verdict}")
            continue
        title = f"{e['name']} ({e['formula']})" if e.get("name") else e["formula"]
        nt = build_notes(read_mcif(path), rec, title)
        (out / f"{eid}.md").write_text(render(nt, eid))
        index.append(f"| {eid} | {labels[0]} | degree {rec.n_min} | [{eid}.md]({eid}.md) |")
        print(f"{eid}: wrote results/notes/{eid}.md")
    (out / "README.md").write_text("\n".join(index) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
