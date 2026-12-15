"""Shortlist of altermagnet candidates from the literature check.

    python scripts/shortlist.py

Reads data/literature_check.yaml (literature claims with sources) and
results/screen/screen.json (pipeline facts), validates the first, and writes
    results/shortlist.md            the shortlist, with every claim's sources
    results/literature_check.md     every degree >= 3 compound and its decision
Run scripts/screen.py first if results/screen/ is missing.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

from staggered_field import literature as L

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results"
CHECK_TITLES = [("prior_altermagnet", "Already called an altermagnet?"),
                ("prior_field_selection", "Field selection already proposed?"),
                ("ising", "Ising-like?"), ("samples", "Samples"),
                ("measurements", "Bulk magnetic data"), ("structure", "Magnetic structure")]


def fmt_tn(e):
    t = e.get("T_N")
    if not t:
        return "?"
    return f"{t[0]:g}" if t[0] == t[1] else f"{t[0]:g}-{t[1]:g}"


def fmt_poly(ps):
    return "; ".join(p.replace("**", "^").replace("*", "").replace("H_", "H") for p in ps)


def link(src, refs):
    if src in refs:
        return f"[{src}]({refs[src]['url']})"
    host = src.split("/")[2] if src.count("/") >= 2 else src
    return f"[{host}]({src.replace(' ', '%20')})"


def status(e, name):
    return L.check(e, name)["status"].replace("_", " ")


def note_link(e):
    lab = e["labels"][0]
    p = ROOT / "results" / "screen" / "notes" / f"{e['formula']}_{lab}.md"
    return f"[note](screen/notes/{p.name})" if p.exists() else ""


def details(e, refs):
    out = [f"### {e['formula']}" + (f" — {e['name']}" if e.get("name") else ""), "",
           f"MAGNDATA {', '.join(e['labels'])} · T_N {fmt_tn(e)} K · degree {e['n_min']} · "
           f"P(H) = `{fmt_poly(e['polynomials'])}` · {e['am_type']} · {note_link(e)}", "",
           f"**Why:** {e['reason']}", ""]
    for key, title in CHECK_TITLES:
        c = L.check(e, key)
        line = f"- **{title}** {c['status'].replace('_', ' ')}"
        if c.get("note"):
            line += f": {c['note']}"
        if c.get("sources"):
            line += " (" + ", ".join(link(s, refs) for s in c["sources"]) + ")"
        if c.get("checked"):
            line += " — checked: " + "; ".join(c["checked"])
        out.append(line)
    out.append("")
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(OUT), help="output folder (default: results/)")
    out = Path(ap.parse_args().out)
    out.mkdir(parents=True, exist_ok=True)
    doc = L.load()
    errs = L.validate(doc)
    if errs:
        print("data/literature_check.yaml has problems:\n  " + "\n  ".join(errs), file=sys.stderr)
        return 1
    if not L.SCREEN.exists():
        print("results/screen/screen.json is missing: run scripts/screen.py first", file=sys.stderr)
        return 1
    rows = L.screen_rows()
    cov = L.coverage(doc, rows)
    if cov["missing"] or cov["extra"]:
        print(f"coverage mismatch: missing {cov['missing']}, extra {cov['extra']}", file=sys.stderr)
        return 1
    refs = doc.get("references") or {}
    joined = L.join(doc, rows)
    by = lambda d: sorted([e for e in joined if e["decision"] == d],
                          key=lambda e: (e.get("tier", 9), L.type_rank(e["am_type"]),
                                         -(e["T_N"][0] if e["T_N"] else 0)))
    dec = cov["decisions"]

    md = ["# Shortlist: new altermagnet candidates with field-selectable order (draft)", "",
          f"Literature check of the {cov['screened']} compounds with a degree >= 3 phase in the full "
          f"MAGNDATA screen (checked {doc.get('checked_on')}). Status: **{doc.get('status')}**; every claim "
          "below links its source, and none has been spot-checked by a person yet.", "",
          f"Decisions: {dec['shortlist']} shortlisted, {dec['known']} already known, "
          f"{dec['not_shortlisted']} set aside, {dec['not_reviewed']} not reviewed yet "
          "(see literature_check.md).", "",
          "Shortlisted means: our pipeline finds an odd field coupling of degree >= 3 and at least one "
          "altermagnetic (sub)system; no paper calling the compound an altermagnet was found (web "
          "searches, the Chen et al. Nature 2025 catalogue of collinear altermagnets, and the "
          "non-collinear spin-group catalogues of Xiao et al. 2024, Luo et al. 2026, Sufyan et al. 2026 "
          "and Hu et al. 2025); no field-selection or induced-staggered-field work on it was found "
          "(Huang et al. 2026 Table IV, Alben et al. 1975 and the works citing it, Chen and Gegenwart "
          "2026); and bulk magnetic data exist. Tier 1 = Ising and reachable; tier 2 = one of these is "
          "weaker. 'Catalogued' in the table means the compound is listed as spin-split (even parity) in "
          "a spin-group table without being called an altermagnet or studied on its own; see "
          "noncollinear_literature.md for that comparison. 'None found' is not proof.", "",
          "Cryostat column: 4He for T_N >= 2 K, 3He for 0.3-2 K, dilution below 0.3 K "
          "(boundaries to confirm with UCSC).", ""]
    head = ["#", "Compound", "MAGNDATA", "T_N (K)", "Cryostat", "Degree", "P(H)", "Altermagnet type",
            "Spin-group catalogues", "Ising", "Samples", "Why"]
    for tier in (1, 2):
        part = [e for e in by("shortlist") if e["tier"] == tier]
        md += [f"## Tier {tier} ({len(part)})", "", "| " + " | ".join(head) + " |", "|" + "---|" * len(head)]
        for i, e in enumerate(part, 1):
            md.append("| " + " | ".join([str(i), e["formula"], ", ".join(e["labels"][:3]), fmt_tn(e), e["cryostat"],
                                         str(e["n_min"]), f"`{fmt_poly(e['polynomials'])}`", e["am_type"],
                                         status(e, "prior_altermagnet"), status(e, "ising"),
                                         status(e, "samples"), e["reason"]]) + " |")
        md.append("")
    md += ["## Already known: useful as benchmarks and controls", "",
           "| Compound | T_N (K) | Degree | Why it is not new |", "|---|---|---|---|"]
    for e in sorted(by("known"), key=lambda e: e["formula"]):
        md.append(f"| {e['formula']} | {fmt_tn(e)} | {e['n_min']} | {e['reason']} |")
    md += ["", "## Details and sources for the shortlist", ""]
    for e in by("shortlist"):
        md += details(e, refs)
    md += ["## References used in several entries", ""]
    md += [f"- **{k}**: [{v['title']}]({v['url']})" for k, v in refs.items()]
    (out / "shortlist.md").write_text("\n".join(md) + "\n")

    full = ["# Literature check: every degree >= 3 compound", "",
            "Generated from data/literature_check.yaml by scripts/shortlist.py. Grouped by decision.", ""]
    for d, title in (("shortlist", "Shortlisted"), ("known", "Already known"),
                     ("not_shortlisted", "Set aside"), ("not_reviewed", "Not reviewed yet")):
        part = sorted([e for e in joined if e["decision"] == d],
                      key=lambda e: (e.get("priority") != "next", e["doped"], e["formula"]))
        full += [f"## {title} ({len(part)})", "",
                 "| Compound | MAGNDATA | T_N (K) | Degree | Altermagnet type | Prior AM label | Reason |",
                 "|---|---|---|---|---|---|---|"]
        for e in part:
            reason = ("**next batch.** " if e.get("priority") == "next" else "") + e["reason"]
            full.append(f"| {e['formula']} | {', '.join(e['labels'][:3])} | {fmt_tn(e)} | {e['n_min']} | "
                        f"{e['am_type']} | {status(e, 'prior_altermagnet')} | {reason} |")
        full.append("")
    (out / "literature_check.md").write_text("\n".join(full) + "\n")
    print(f"{cov['screened']} compounds: {dict(dec)}")
    print(f"wrote {out}/shortlist.md and {out}/literature_check.md")
    return 0


if __name__ == "__main__":
    sys.exit(main())
