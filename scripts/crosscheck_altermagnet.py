"""Compare our altermagnet labels with amcheck and spinspg on MAGNDATA.

    pip install -e ".[crosscheck]"
    python scripts/crosscheck_altermagnet.py                # all commensurate files (~10-20 min)
    python scripts/crosscheck_altermagnet.py --labels 0.127 0.178

Writes results/altermagnet_crosscheck.jsonl (one line per structure) and prints a summary.
Labels are compared per collinear (sub)system.
"""
from __future__ import annotations

import argparse
import json
import signal
import sys
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TIMEOUT_S = 60   # per tool per structure; a timeout is recorded, never dropped


class _Timeout(Exception):
    pass


def _alarm(signum, frame):
    raise _Timeout()


def _timed(fn, ms, name):
    signal.signal(signal.SIGALRM, _alarm)
    signal.alarm(TIMEOUT_S)
    try:
        return fn(ms)
    except _Timeout:
        return [f"{name} timeout (>{TIMEOUT_S}s)"]
    except Exception as e:
        return [f"{name} crashed: {str(e)[:60]}"]
    finally:
        signal.alarm(0)


def run_one(path: str) -> dict:
    from staggered_field.altermagnet import classify_altermagnet
    from staggered_field.external import amcheck_labels, spinspg_labels
    from staggered_field.ingest.cif import read_cif
    from staggered_field.ingest.mcif import MCIFError, read_mcif
    p = Path(path)
    out = {"label": p.stem}
    if read_cif(p).column("_space_group_symop_magn_ssg_operation.algebraic"):
        return {**out, "skip": "incommensurate"}
    try:
        ms = read_mcif(p)
        am = classify_altermagnet(ms)
    except (MCIFError, ValueError) as e:
        return {**out, "skip": f"unreadable: {e}"}
    if am.label.startswith("unclassified"):
        return {**out, "skip": am.label}
    ours = [am.label] if am.collinear else am.subsystems
    out.update(collinear=am.collinear, skipped_ops=am.skipped_ops, ours=ours,
               n_atoms=len(ms.full_cell()[0]))
    out["amcheck"] = _timed(amcheck_labels, ms, "amcheck")
    out["spinspg"] = _timed(spinspg_labels, ms, "spinspg")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mcif-dir", default=str(ROOT / "data" / "mcifs"))
    ap.add_argument("--labels", nargs="*")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--resume", action="store_true", help="skip structures already in the output")
    ap.add_argument("--summary", action="store_true", help="only write the report from saved results")
    args = ap.parse_args()
    if args.summary:
        return write_report()
    mdir = Path(args.mcif_dir)
    files = ([mdir / f"{l}.mcif" for l in args.labels] if args.labels else
             [p for p in sorted(mdir.glob("*.mcif")) if not p.name.startswith("._")])
    out_path = ROOT / "results" / "altermagnet_crosscheck.jsonl"
    out_path.parent.mkdir(exist_ok=True)
    done = []
    if args.resume and out_path.exists():
        done = [json.loads(line) for line in open(out_path)]
        seen = {r["label"] for r in done}
        files = [p for p in files if p.stem not in seen]
    C, diffs = Counter(), []

    def tally(r):
        if "skip" in r:
            C["skipped: " + r["skip"].split(":")[0]] += 1
            return
        kind = "collinear" if r["collinear"] else "non-collinear"
        if any("timeout" in x for x in r["amcheck"] + r["spinspg"]):
            C[f"{kind}: a tool timed out"] += 1
        elif r["ours"] == r["amcheck"] == r["spinspg"]:
            C[f"{kind}: all three agree"] += 1
        else:
            C[f"{kind}: DISAGREE"] += 1
            diffs.append(r)

    for r in done:
        tally(r)
    with open(out_path, "a" if args.resume else "w") as f, Pool(args.jobs) as pool:
        for r in pool.imap_unordered(run_one, map(str, files), chunksize=1):
            f.write(json.dumps(r) + "\n")
            f.flush()
            tally(r)

    for k, v in sorted(C.items()):
        print(f"{v:6d}  {k}")
    for r in diffs:
        print(f"  {r['label']}: ours={r['ours']} amcheck={r['amcheck']} spinspg={r['spinspg']}")
    print(f"\nwrote {out_path.relative_to(ROOT)}")
    return 0


def write_report() -> int:
    """results/altermagnet_crosscheck.md from the saved .jsonl."""
    rows = [json.loads(line) for line in open(ROOT / "results" / "altermagnet_crosscheck.jsonl")]
    C, diffs, slow = Counter(), [], []
    for r in rows:
        if "skip" in r:
            C["skipped: " + r["skip"].split(":")[0]] += 1
            continue
        kind = "collinear" if r["collinear"] else "non-collinear (per subsystem)"
        if any("timeout" in x for x in r["amcheck"] + r["spinspg"]):
            C[f"{kind}: a standard tool timed out"] += 1
            slow.append(r)
        elif r["ours"] == r["amcheck"] == r["spinspg"]:
            C[f"{kind}: all three agree"] += 1
        else:
            C[f"{kind}: disagree"] += 1
            diffs.append(r)
    compared = sum(v for k, v in C.items() if "agree" in k)
    agree = sum(v for k, v in C.items() if "all three agree" in k)
    md = ["# Altermagnet labels: ours vs amcheck vs spinspg", "",
          f"{len(rows)} MAGNDATA files. Of the {compared} structures all three tools could check, "
          f"**{agree} ({100 * agree / max(compared, 1):.1f}%) get identical labels** "
          "(per collinear subsystem for non-collinear structures).", "",
          "| Outcome | Structures |", "|---|---|"]
    md += [f"| {k} | {v} |" for k, v in sorted(C.items())]
    md += ["", "Conventions: spinspg is given the up/down pattern along each spin axis (small "
           "spin-orbit canting removed), matching the non-relativistic definition the other two "
           "use; amcheck's 'no antiferromagnetic orbit' error counts as 'not symmetry-compensated'.", ""]
    if diffs:
        import yaml
        review = ROOT / "data" / "magndata_review.yaml"
        notes = (yaml.safe_load(review.read_text()) or {}).get("crosscheck_notes", {}) if review.exists() else {}
        notes = {str(k): " ".join(v.split()) for k, v in (notes or {}).items()}

        def brief(labels):
            c = Counter(labels)
            return "; ".join(f"{k} x{v}" if v > 1 else k for k, v in c.items())

        md += ["## Disagreements", "", "| MAGNDATA | ours | amcheck | spinspg | Explanation |",
               "|---|---|---|---|---|"]
        md += [f"| {r['label']} | {brief(r['ours'])} | {brief(r['amcheck'])} | {brief(r['spinspg'])} | "
               f"{notes.get(r['label'], 'not yet explained')} |" for r in diffs]
    if slow:
        md += ["", f"## Timeouts ({len(slow)})", "",
               "Large cells where amcheck or spinspg exceeded the time limit; our label is "
               "unchecked for these: " + ", ".join(sorted(r["label"] for r in slow))]
    (ROOT / "results" / "altermagnet_crosscheck.md").write_text("\n".join(md) + "\n")
    print("\n".join(md[:12]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
