"""Compare our classification with the altermagnet list of Chen et al., Nature 640, 349 (2025).

    python scripts/compare_chen2025.py      # -> results/chen2025_comparison.md

Their Supplementary Table XXIX lists 203 collinear altermagnets, 199 of them MAGNDATA
entries (data/external/chen2025_altermagnets.csv). Their screen kept only collinear
structures; ours also classifies non-collinear ones by splitting them into collinear pieces.
"""
from __future__ import annotations

import csv
import sys
from collections import Counter
from pathlib import Path

from staggered_field import literature as L

ROOT = Path(__file__).resolve().parent.parent
CHEN = ROOT / "data" / "external" / "chen2025_altermagnets.csv"


def load_chen(path: Path = CHEN) -> list[dict]:
    return list(csv.DictReader(l for l in path.read_text().splitlines() if not l.startswith("#")))


def our_class(r: dict | None) -> str:
    if r is None:
        return "not in our MAGNDATA download"
    a = r["altermagnet"]
    if a is None:
        return "not analysed (unreadable or incommensurate)"
    if a.startswith("non-collinear"):
        return "non-collinear"
    if a.startswith("altermagnet"):
        return "collinear altermagnet"
    if a.startswith("conventional"):
        return "collinear conventional AFM"
    return "collinear, not compensated"


def label_key(lab: str):
    return [int(x) for x in lab.split(".")]


def compare(rows: list[dict], chen: list[dict]) -> dict:
    ours = {r["label"]: r for r in rows}
    ids = [c["magndata_id"] for c in chen if c["magndata_id"]]
    theirs_as_ours = Counter(our_class(ours.get(i)) for i in ids)
    our_am = [l for l, r in ours.items() if our_class(r) == "collinear altermagnet"]
    only_ours = sorted(set(our_am) - set(ids), key=label_key)
    top = {}
    for i in ids:
        sec, num = i.rsplit(".", 1)
        top[sec] = max(top.get(sec, 0), int(num))
    newer = [l for l in only_ours if int(l.rsplit(".", 1)[1]) > top.get(l.rsplit(".", 1)[0], 0)]
    older = [l for l in only_ours if l not in newer]
    screen = Counter((ours[i]["dropped_at"] or f"passes, degree {ours[i]['n_min']}") for i in ids if i in ours)
    return dict(n_chen=len(chen), n_magndata=len(ids), theirs_as_ours=theirs_as_ours, n_our_am=len(our_am),
                only_ours=only_ours, newer=newer, older=older, top=top, screen=screen, ours=ours)


def main() -> int:
    rows, chen = L.screen_rows(), load_chen()
    c = compare(rows, chen)
    doc = L.load()
    joined = L.join(doc, rows)
    ids = {x["magndata_id"] for x in chen if x["magndata_id"]}
    short = [e for e in joined if e["decision"] == "shortlist"]
    md = ["# Comparison with Chen et al., Nature 640, 349 (2025)", "",
          "Their Supplementary Table XXIX lists "
          f"{c['n_chen']} collinear altermagnets, {c['n_magndata']} of them MAGNDATA entries. "
          "Their screen kept only collinear structures.", "",
          "## Their altermagnets, as classified by our pipeline", ""]
    md += [f"- {k}: {v}" for k, v in c["theirs_as_ours"].most_common()]
    md += ["", "## Our collinear altermagnets that are not in their list", "",
           f"We find {c['n_our_am']} collinear altermagnets; {c['n_our_am'] - len(c['only_ours'])} are in their list "
           f"and {len(c['only_ours'])} are not.", "",
           f"- {len(c['newer'])} have a MAGNDATA number above the highest one in their table "
           f"({', '.join(f'{k}.{v}' for k, v in sorted(c['top'].items()))}), so were most likely added to "
           f"MAGNDATA after their snapshot: {', '.join(c['newer'])}",
           f"- {len(c['older'])} older: " + ", ".join(
               f"{l} ({c['ours'][l]['formula']})" for l in c["older"]), "",
           "## Their altermagnets through our field-selection screen", ""]
    md += [f"- {k}: {v}" for k, v in sorted(c["screen"].items(), key=lambda kv: -kv[1])]
    md += ["", "## Our shortlist", "",
           f"{len(short)} shortlisted compounds; with a structure in their list: "
           f"{sum(any(l in ids for l in e['labels']) for e in short)}.", ""]
    md += [f"- {e['formula']} ({', '.join(e['labels'])}): {e['am_type']}" for e in short]
    out = ROOT / "results" / "chen2025_comparison.md"
    out.write_text("\n".join(md) + "\n")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
