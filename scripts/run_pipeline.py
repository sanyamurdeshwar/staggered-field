"""Run the pipeline and write results/<name>.json and results/<name>.md.

    python scripts/run_pipeline.py                  # entries in data/*.yaml -> results/ising_v0
    python scripts/run_pipeline.py --all --no-polynomials --name magndata_all
    python scripts/run_pipeline.py --mcif-dir /path/to/mcifs

MAGNDATA files are read from data/mcifs/ by default (not committed; see data/README.md).
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

from staggered_field import materials
from staggered_field.ingest.cif import read_cif
from staggered_field.pipeline import analyze_file

ROOT = Path(__file__).resolve().parent.parent


def short(r: dict) -> str:
    if r["error"]:
        return f"ERROR ({r['error']})"
    if r["n_min"] is None or r["has_T"] or r["has_PT"]:
        return "forbidden (" + ("anti-translation" if r["has_T"] else "PT") + ")"
    return f"n = {r['n_min']}: " + ", ".join(f"`{p}`" for p in r["polynomials"])


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mcif-dir", default=str(ROOT / "data" / "mcifs"))
    ap.add_argument("--all", action="store_true", help="every commensurate file in --mcif-dir")
    ap.add_argument("--no-polynomials", action="store_true")
    ap.add_argument("--name", default=None)
    args = ap.parse_args()

    mdir = Path(args.mcif_dir)
    if not mdir.is_dir():
        print(f"no MAGNDATA files in {mdir} (see data/README.md)", file=sys.stderr)
        return 1
    if args.all:
        jobs = [(None, p.stem) for p in sorted(mdir.glob("*.mcif")) if not p.name.startswith("._")
                and not read_cif(p).column("_space_group_symop_magn_ssg_operation.algebraic")]
    else:
        jobs = materials.magndata_queue()
    name = args.name or ("magndata_all" if args.all else "ising_v0")

    rows = []
    for entry_id, label in jobs:
        rec = analyze_file(mdir / f"{label}.mcif", with_polynomials=not args.no_polynomials)
        rows.append({"entry": entry_id, **rec.to_dict()})
        print(f"{label:8s} {entry_id or '':10s} {short(rows[-1]):40s} {rec.altermagnet}")

    out = ROOT / "results"
    out.mkdir(exist_ok=True)
    (out / f"{name}.json").write_text(json.dumps(rows, indent=1))
    md = [f"# Pipeline results: {name}", "",
          f"{len(rows)} structures. Polynomials in the Cartesian frame of each file's cell "
          "(x || a, y in the ab-plane).", "",
          "| Entry | MAGNDATA | BNS | Symmetry re-check | Domains | Field coupling | Altermagnet check (independent) |",
          "|---|---|---|---|---|---|---|"]
    for r in rows:
        md.append(f"| {r['entry'] or ''} | {r['label']} | {r['bns_file'] or ''} | "
                  f"{r['symmetry_check'] or ''} | {r['order_class'] or ''} | {short(r)} | "
                  f"{r['altermagnet'] or ''} |")
    flagged = [r for r in rows if r["error"] or (r["symmetry_check"] or "") != "agrees" or r["warnings"]
               or (r["theorem_check"] or "consistent") != "consistent"]
    if flagged:
        md += ["", "## Flags", ""]
        md += [f"- **{r['label']}**: " + "; ".join(([r["error"]] if r["error"] else [])
               + ([r["symmetry_check"]] if (r["symmetry_check"] or "agrees") != "agrees" else [])
               + r["warnings"]) for r in flagged]
    summary = Counter(short(r).split(":")[0].split(" (")[0] for r in rows)
    md += ["", "## Summary", ""] + [f"- {k}: {v}" for k, v in summary.most_common()]
    (out / f"{name}.md").write_text("\n".join(md) + "\n")
    print(f"\nwrote results/{name}.json and results/{name}.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
