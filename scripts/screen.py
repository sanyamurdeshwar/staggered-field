"""Full screen of the MAGNDATA database for field-selectable antiferromagnetic order.

    python scripts/screen.py                # all files in data/mcifs/, uses all CPU cores
    python scripts/screen.py --notes        # also write a measurement note per compound
    python scripts/screen.py --jobs 4 --mcif-dir /path/to/mcifs

Writes to results/screen/:
    funnel.md      how many structures survive each stage, and why the rest dropped out
    longlist.md    one row per compound that passes every stage, ranked
    longlist.csv   the same, for a spreadsheet
    screen.json    every structure with the stage it failed (or none) and the reason
    notes/         measurement notes per compound (with --notes)
The ranking (degree 3+ first, then Ising-like ions) is a starting point for the
literature check, not a final verdict.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from collections import Counter
from pathlib import Path

from staggered_field import materials
from staggered_field.screen import (STAGES, add_polynomials, canonical_formula, formula_counts,
                                    funnel, group_compounds, run_screen)

ROOT = Path(__file__).resolve().parent.parent

STAGE_TEXT = {
    "readable": "Readable and not excluded on review (incommensurate files skipped)",
    "symmetry": "Symmetry trustworthy (agrees with spglib, or accepted on review)",
    "allowed": "Odd field coupling allowed (no T, no PT)",
    "two-domain": "Exactly two domains (Eq. 1 applies directly)",
    "compensated": "Compensated antiferromagnet (not a ferro- or ferrimagnet)",
}


def short_am(text: str | None) -> str:
    if not text:
        return ""
    if not text.startswith("non-collinear"):
        return text
    subs = text.split("subsystems: ", 1)[-1].split(" (uncertain")[0].split(", ")
    c = Counter(s.replace("not symmetry-compensated", "uncompensated").replace("conventional AFM", "conventional")
                for s in subs)
    return "non-collinear: " + ", ".join(f"{v} {k}" for k, v in c.items()) + " subsystems"


def fmt_poly(ps):
    return "; ".join(p.replace("**", "^").replace("*", "").replace("H_", "H") for p in ps)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mcif-dir", default=str(ROOT / "data" / "mcifs"))
    ap.add_argument("--jobs", type=int, default=None, help="worker processes (default: all cores)")
    ap.add_argument("--notes", action="store_true", help="write a measurement note per compound")
    ap.add_argument("--out", default=str(ROOT / "results" / "screen"), help="output folder")
    args = ap.parse_args()
    mdir = Path(args.mcif_dir)
    if not any(mdir.glob("*.mcif")):
        print(f"no MAGNDATA files in {mdir} (see data/README.md)", file=sys.stderr)
        return 1
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    print("stage 1-5: screening every structure ...", flush=True)
    rows = run_screen(mdir, args.jobs, ROOT / "results" / "altermagnet_crosscheck.jsonl")
    print(f"  done in {time.time() - t0:.0f} s; computing polynomials for the survivors ...", flush=True)
    add_polynomials(rows, mdir, args.jobs)
    (out / "screen.json").write_text(json.dumps(rows, indent=0))

    db = {}
    for name in ("ising_db.yaml", "benchmarks.yaml"):
        for e in materials.load(name)["entries"]:
            db[canonical_formula(formula_counts(e["formula"]))] = e["id"]
    groups = group_compounds(rows, db)

    # funnel
    md = ["# Screen: funnel", "", f"{len(rows)} MAGNDATA files.", "",
          "| Stage | Remaining | Dropped here (main reasons) |", "|---|---|---|"]
    for st, alive, reasons in funnel(rows):
        top = "; ".join(f"{k} ({v})" for k, v in reasons.most_common(4))
        md.append(f"| {STAGE_TEXT[st]} | {alive} | {top} |")
    surv = [r for r in rows if r["dropped_at"] is None]
    md += ["", f"**{len(surv)} structures pass every stage, from {len(groups)} compounds.**", "",
           "By lowest degree: " + ", ".join(f"n = {k}: {v}" for k, v in
                                           sorted(Counter(r['n_min'] for r in surv).items()))]
    (out / "funnel.md").write_text("\n".join(md) + "\n")

    # longlist
    notes_dir = out / "notes"
    if args.notes:
        notes_dir.mkdir(exist_ok=True)
        from staggered_field.ingest.mcif import read_mcif
        from staggered_field.notes import build_notes, render
        from staggered_field.pipeline import analyze_file
        by_label = {r["label"]: r for r in rows}
        for g in groups:
            lab = g["labels"][0]
            path = mdir / f"{lab}.mcif"
            try:
                nt = build_notes(read_mcif(path), analyze_file(path, with_polynomials=False),
                                 f"{g['formula']} (MAGNDATA {lab})", crosscheck=False,
                                 crosscheck_status=by_label[lab]["crosscheck"])
                (notes_dir / f"{g['formula']}_{lab}.md").write_text(render(nt, g["formula"], "scripts/screen.py --notes"))
                g["note"] = f"notes/{g['formula']}_{lab}.md"
            except Exception as e:
                g["note"] = f"(note failed: {str(e)[:40]})"
        print(f"  wrote {len(groups)} measurement notes", flush=True)

    head = ["#", "Compound", "MAGNDATA", "T_N (K)", "Degree", "P(H)", "Magnetic ions",
            "Altermagnet check", "Cross-checked", "In our DB", "Note"]
    md = ["# Screen: longlist", "",
          "Compounds whose structures pass every stage (see funnel.md). Ranked: degree 3 and higher "
          "first (field-induced staggered field, as in DAG), pure compounds before doped ones, then "
          "by how likely the magnetic ion is to be Ising-like. The Ising column is a heuristic from the ion and its charge; confirm "
          "each from the literature. Polynomials are in the Cartesian frame of the file's cell "
          "(x || a, y in the ab-plane).", ""]
    csv_rows = []
    for title, sel in (("Degree 3 and higher", lambda g: g["n_min"] >= 3),
                       ("Degree 1 (weak ferromagnets)", lambda g: g["n_min"] == 1)):
        part = [g for g in groups if sel(g)]
        md += [f"## {title} ({len(part)} compounds)", "", "| " + " | ".join(head) + " |",
               "|" + "---|" * len(head)]
        for i, g in enumerate(part, 1):
            tn = "" if not g["T_N"] else (f"{g['T_N'][0]:g}" if g["T_N"][0] == g["T_N"][1]
                                         else f"{g['T_N'][0]:g}-{g['T_N'][1]:g}")
            labs = ", ".join(g["labels"][:4]) + (f" (+{len(g['labels']) - 4})" if len(g["labels"]) > 4 else "")
            note = g.get("note", "")
            note = f"[note]({note})" if note.startswith("notes/") else note
            poly = fmt_poly(g["polynomials"])
            cells = [str(i), g["formula"] + (" (doped)" if g["doped"] else ""), labs, tn, str(g["n_min"]),
                     f"`{poly}`", g["ising"], short_am(g["altermagnet"]), g["crosscheck"], g["in_db"] or "", note]
            md.append("| " + " | ".join(cells) + " |")
            csv_rows.append(dict(zip(head, cells[:5] + [poly] + cells[6:-1] + [g.get("note", "")])))
        md.append("")
    (out / "longlist.md").write_text("\n".join(md) + "\n")
    with open(out / "longlist.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=head)
        w.writeheader()
        w.writerows(csv_rows)
    print((out / "funnel.md").read_text())
    print(f"wrote {out} (funnel.md, longlist.md, longlist.csv, screen.json) "
          f"in {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
