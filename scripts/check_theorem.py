"""Check the proposal's theorem on every commensurate MAGNDATA structure:

    for collinear, symmetry-compensated magnets,
    altermagnet (independent spin-group test)  <=>  odd field coupling allowed (no T, no PT)

    python scripts/check_theorem.py                 # reads data/mcifs/  (takes a few minutes)
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

from staggered_field.altermagnet import ALTERMAGNET, CONVENTIONAL, classify_altermagnet
from staggered_field.engine import has_PT, has_T
from staggered_field.ingest.cif import read_cif
from staggered_field.ingest.mcif import MCIFError, read_mcif

ROOT = Path(__file__).resolve().parent.parent


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mcif-dir", default=str(ROOT / "data" / "mcifs"))
    args = ap.parse_args()
    files = [p for p in sorted(Path(args.mcif_dir).glob("*.mcif")) if not p.name.startswith("._")]
    if not files:
        print(f"no MAGNDATA files in {args.mcif_dir}", file=sys.stderr)
        return 1
    C, bad = Counter(), []
    for p in files:
        if read_cif(p).column("_space_group_symop_magn_ssg_operation.algebraic"):
            C["skipped: incommensurate"] += 1
            continue
        try:
            ms = read_mcif(p)
            am = classify_altermagnet(ms)
        except (MCIFError, ValueError):
            C["skipped: unreadable"] += 1
            continue
        M = ms.mpg()
        allowed = not has_T(M) and not has_PT(M)
        if not am.collinear:
            C["non-collinear"] += 1
            if am.subsystems and all(s == ALTERMAGNET for s in am.subsystems):
                C["non-collinear, all subsystems altermagnet"] += 1
            continue
        C[f"collinear: {am.label}"] += 1
        if am.label in (ALTERMAGNET, CONVENTIONAL):
            if (am.label == ALTERMAGNET) == allowed:
                C["theorem holds"] += 1
            else:
                C["THEOREM FAILS"] += 1
                bad.append(f"{p.stem} ({am.label}, coupling {'allowed' if allowed else 'forbidden'})")
    for k, v in sorted(C.items()):
        print(f"{v:6d}  {k}")
    for b in bad:
        print("  failure:", b)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
