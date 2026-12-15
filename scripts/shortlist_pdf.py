"""Readable PDF of the shortlist, for sharing (needs reportlab: pip install -e ".[report]").

    python scripts/shortlist_pdf.py            # -> results/shortlist.pdf

Built from the same data as scripts/shortlist.py (data/literature_check.yaml joined
with results/screen/screen.json), so re-run it after editing the literature file.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from xml.sax.saxutils import escape

from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import inch
from reportlab.platypus import (CondPageBreak, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table,
                                TableStyle)

from staggered_field import literature as L

ROOT = Path(__file__).resolve().parent.parent

# conventional way of writing the formulas (our canonical form sorts cations alphabetically)
DISPLAY = {
    "Al5Tb3O12": ("Tb3Al5O12", "terbium aluminum garnet, TbAG"),
    "Al5Ho3O12": ("Ho3Al5O12", "holmium aluminum garnet, HoAG"),
    "Er3Ga5O12": ("Er3Ga5O12", "erbium gallium garnet, ErGG"),
    "Dy3Ga5O12": ("Dy3Ga5O12", "dysprosium gallium garnet, DGG"),
    "Ga5Tb3O12": ("Tb3Ga5O12", "terbium gallium garnet, TGG"),
    "Ga5Ho3O12": ("Ho3Ga5O12", "holmium gallium garnet, HoGG"),
    "Al5Dy3O12": ("Dy3Al5O12", "dysprosium aluminum garnet, DAG"),
    "Er2O3": ("Er2O3", "erbium oxide, bixbyite structure"),
    "ErLaO3": ("LaErO3", "ordered perovskite"),
    "Fe2SiSe4": ("Fe2SiSe4", "olivine-type selenide"),
    "CrHoWO6": ("HoCrWO6", "polar oxide"),
    "Fe2RbF6": ("RbFe2F6", "charge-ordered fluoride"),
    "BaCuTe2O6": ("BaCuTe2O6", "quantum magnet"),
    "CoNdO3": ("NdCoO3", "perovskite; only Nd orders"),
    "Al3Pt6Tb": ("TbPt6Al3", ""), "Al8CaFe4": ("CaFe4Al8", ""), "Ba3Ru2TbO9": ("Ba3TbRu2O9", ""),
    "Ir2Nd2O7": ("Nd2Ir2O7", ""), "Hf2Nd2O7": ("Nd2Hf2O7", ""), "Fe2LiF6": ("LiFe2F6", ""),
    "CrTlO3": ("TlCrO3", ""), "CrScO3": ("ScCrO3", ""), "CrInO3": ("InCrO3", ""), "MnYO3": ("YMnO3", ""),
    "MnPb2O4": ("Pb2MnO4", ""), "IrMn3Ge": ("Mn3IrGe", ""), "IrMn3Si": ("Mn3IrSi", ""),
    "Ir2Yb2O7": ("Yb2Ir2O7", ""), "CuSrTe2O6": ("SrCuTe2O6", ""), "La2Mn2Se2O3": ("La2O3Mn2Se2", ""),
    "CoNb4Se8": ("CoNb4Se8", ""), "CoTa4Se8": ("CoTa4Se8", ""),
}
CHECKS = [("prior_altermagnet", "Already called an altermagnet?"),
          ("prior_field_selection", "Field selection already proposed?"),
          ("ising", "Ising-like?"), ("samples", "Samples"),
          ("measurements", "Bulk magnetic data"), ("structure", "Magnetic structure")]

INK, MUTED, RULE, TINT, LINK = (colors.HexColor(c) for c in ("#1d2430", "#5b6472", "#c9ced6", "#eef2f7", "#1a55a6"))
BASE = ParagraphStyle("base", fontName="Helvetica", fontSize=10.5, leading=14.5, textColor=INK, alignment=TA_LEFT)
S = {
    "title": ParagraphStyle("title", parent=BASE, fontName="Helvetica-Bold", fontSize=19, leading=23, spaceAfter=4),
    "sub": ParagraphStyle("sub", parent=BASE, fontSize=9.5, leading=13, textColor=MUTED, spaceAfter=14),
    "h1": ParagraphStyle("h1", parent=BASE, fontName="Helvetica-Bold", fontSize=13.5, leading=17,
                         spaceBefore=14, spaceAfter=6),
    "h2": ParagraphStyle("h2", parent=BASE, fontName="Helvetica-Bold", fontSize=11.5, leading=15,
                         spaceBefore=10, spaceAfter=3, keepWithNext=1),
    "body": ParagraphStyle("body", parent=BASE, spaceAfter=6),
    "bullet": ParagraphStyle("bullet", parent=BASE, leftIndent=14, bulletIndent=3, spaceAfter=3),
    "small": ParagraphStyle("small", parent=BASE, fontSize=9.5, leading=13, textColor=MUTED, spaceAfter=4),
    "cell": ParagraphStyle("cell", parent=BASE, fontSize=8.5, leading=10.8),
    "head": ParagraphStyle("head", parent=BASE, fontName="Helvetica-Bold", fontSize=8.5, leading=10.8),
    "detail": ParagraphStyle("detail", parent=BASE, fontSize=9.5, leading=13, leftIndent=12, bulletIndent=2,
                             spaceAfter=2),
}

FORMULA = re.compile(r"\b(?:[A-Z][a-z]?\d*(?:\.\d+)?){2,}\b")


def sub(formula: str) -> str:
    return re.sub(r"(?<=[A-Za-z)\]])(\d+(?:\.\d+)?)", r"<sub>\1</sub>", formula)


def text(s: str) -> str:
    """Escape, then typeset formulas, T_N and units."""
    s = escape(s)
    s = s.replace("theta_CW", "Curie-Weiss temperature").replace(" muB", " Bohr magnetons")
    s = s.replace("T_N", "T<sub>N</sub>").replace(">=", "≥" if False else "&gt;=")
    return FORMULA.sub(lambda m: sub(m.group(0)) if any(c.isdigit() for c in m.group(0)) else m.group(0), s)


def display(f: str) -> tuple[str, str]:
    return DISPLAY.get(f, (f, ""))


def poly(ps: list[str]) -> str:
    out = "; ".join(p.replace("**", "^").replace("*", "").replace("H_", "H") for p in ps)
    out = re.sub(r"H([xyz])", r"H<sub>\1</sub>", escape(out))
    return re.sub(r"\^(\d)", r"<super>\1</super>", out)


def tn(e) -> str:
    t = e.get("T_N")
    if not t:
        return "n/a"
    return f"{t[0]:g}" if t[0] == t[1] else f"{t[0]:g}-{t[1]:g}"


def short_type(am: str) -> str:
    if "DAG-type" in am:
        return "DAG-type: all pieces altermagnetic"
    if "mixed" in am:
        return "mixed: " + am.split("(", 1)[1].rstrip(")")
    return am


def link(src: str, refs: dict) -> str:
    if src in refs:
        url, label = refs[src]["url"], src
    else:
        url, label = src, src.split("/")[2] if src.count("/") >= 2 else src
    return f'<a href="{escape(url.replace(" ", "%20"))}" color="#1a55a6">{escape(label)}</a>'


def P(s, style="body"):
    return Paragraph(s, S[style])


def table(rows, widths, header=True):
    t = Table(rows, colWidths=widths, repeatRows=1 if header else 0)
    style = [("VALIGN", (0, 0), (-1, -1), "TOP"), ("LINEBELOW", (0, 0), (-1, -1), 0.4, RULE),
             ("TOPPADDING", (0, 0), (-1, -1), 4), ("BOTTOMPADDING", (0, 0), (-1, -1), 4),
             ("LEFTPADDING", (0, 0), (-1, -1), 4), ("RIGHTPADDING", (0, 0), (-1, -1), 4)]
    if header:
        style += [("BACKGROUND", (0, 0), (-1, 0), TINT), ("LINEBELOW", (0, 0), (-1, 0), 0.8, MUTED)]
    t.setStyle(TableStyle(style))
    return t


def footer(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(MUTED)
    canvas.drawString(0.75 * inch, 0.5 * inch, "Draft for discussion. Sources not yet checked by hand.")
    canvas.drawRightString(letter[0] - 0.75 * inch, 0.5 * inch, f"Page {doc.page}")
    canvas.restoreState()


def build(out: Path) -> None:
    doc = L.load()
    errs = L.validate(doc)
    if errs:
        raise SystemExit("data/literature_check.yaml has problems:\n  " + "\n  ".join(errs))
    rows = L.screen_rows()
    cov = L.coverage(doc, rows)
    refs = doc.get("references") or {}
    joined = L.join(doc, rows)
    dec = cov["decisions"]
    order = lambda e: (e.get("tier", 9), L.type_rank(e["am_type"]), -(e["T_N"][0] if e["T_N"] else 0))
    short = sorted([e for e in joined if e["decision"] == "shortlist"], key=order)
    known = sorted([e for e in joined if e["decision"] == "known"], key=lambda e: display(e["formula"])[0])
    surv = sum(r["dropped_at"] is None for r in rows)
    n_comp = len({r["formula"] for r in rows if r["dropped_at"] is None})
    huang = sum("huang2026" in (L.check(e, "prior_field_selection").get("sources") or []) for e in joined)
    catalogued = sum(L.check(e, "prior_altermagnet")["status"] == "catalogued" for e in short)

    story = [P("Draft shortlist: new altermagnet candidates with field-selectable order", "title"),
             P(f"Staggered-field project · literature check of the full MAGNDATA screen · checked "
               f"{doc.get('checked_on')} · status: {doc.get('status')}", "sub")]

    summary = [
        P("<b>In short</b>", "body"),
        P(f"From {len(rows)} MAGNDATA structures, {surv} pass every symmetry filter ({n_comp} compounds). "
          f"{cov['screened']} compounds have a phase where a uniform field couples to the antiferromagnetic "
          "order at cubic or higher order, as in DAG.", "bullet", ) ,
        P(f"<b>{dec['shortlist']} of them are new candidates:</b> measured materials that our symmetry analysis "
          "classifies as altermagnets (or, like DAG, as made of altermagnetic pieces), that no paper we "
          "found calls altermagnets, and for which no field-selection work was found.", "bullet"),
        P(f"<b>New as field-selection candidates, not as symmetry entries.</b> {catalogued} of the "
          f"{dec['shortlist']} appear in large spin-group tables as spin-split (even-parity) magnets "
          "(Xiao et al. 2024; Luo et al. 2026), without being called altermagnets or studied on their own. "
          "The effect itself dates to DAG (observed 1974; symmetry rules by Alben et al. 1975); a "
          "database-wide screen for it had not been done.", "bullet"),
        P("<b>Strongest group: DAG's own family</b>, TbAG, HoAG and ErGG: Ising, the same six-sublattice "
          "order as DAG, all pieces altermagnetic, and the same field polynomial, H<sub>x</sub>H<sub>y</sub>"
          "H<sub>z</sub>.", "bullet"),
        P(f"{dec['known']} compounds are already known: called altermagnets (every compound in the Chen et "
          "al. 2025 catalogue, plus BaCuTe<sub>2</sub>O<sub>6</sub>, RbFe<sub>2</sub>F<sub>6</sub> and "
          "HoCrWO<sub>6</sub> from non-collinear screens), or with field selection already proposed or "
          f"studied ({huang} of them by Huang et al. 2026; DGG in 1980). They can serve as benchmarks.", "bullet"),
        P("Our classification agrees with Chen et al. on all 199 of their MAGNDATA altermagnets.", "bullet"),
        P(f"<b>Status: draft.</b> Every claim has a source link, but the sources have not yet been checked by "
          f"hand, and {dec['not_reviewed']} compounds are not reviewed yet.", "bullet"),
    ]
    for p in summary[1:]:
        p.bulletText = "•"
    box = Table([[summary]], colWidths=[7.0 * inch])
    box.setStyle(TableStyle([("BACKGROUND", (0, 0), (-1, -1), TINT), ("BOX", (0, 0), (-1, -1), 0.5, RULE),
                             ("LEFTPADDING", (0, 0), (-1, -1), 10), ("RIGHTPADDING", (0, 0), (-1, -1), 10),
                             ("TOPPADDING", (0, 0), (-1, -1), 8), ("BOTTOMPADDING", (0, 0), (-1, -1), 8)]))
    story += [box, Spacer(1, 6)]

    story += [P("How a compound makes the shortlist", "h1")]
    for i, s in enumerate([
        "<b>Symmetry allows it.</b> Our pipeline finds an odd coupling between the antiferromagnetic order "
        "and a uniform field of degree 3 or higher, with exactly two domains, in a compensated magnet.",
        "<b>It is an altermagnet, or contains altermagnetic pieces</b> (see the definitions below).",
        "<b>It is new.</b> No paper calling it an altermagnet was found (web searches; the 203 collinear "
        "altermagnets of Chen et al., Nature 640, 349 (2025); the non-collinear spin-group studies of Xiao et "
        "al. 2024, Luo et al. 2026, Sufyan et al. 2026 and Hu et al. 2025). No field-selection or "
        "induced-staggered-field work on it was found (Huang et al., arXiv:2608.20700, Table IV; Alben et al. "
        "1975 and the papers citing it; Chen and Gegenwart, arXiv:2608.28546). Being listed as spin-split in a "
        "spin-group table ('catalogued') is allowed and is shown for each candidate.",
        "<b>It has been measured.</b> Bulk magnetic data (magnetization, susceptibility or heat capacity) exist.",
    ], 1):
        story.append(P(s, "bullet"))
        story[-1].bulletText = f"{i}."
    story.append(P("<b>Tier 1</b>: Ising and reachable in a standard low-temperature setup. "
                   "<b>Tier 2</b>: one point is weaker (anisotropy unknown or not Ising, powder only, "
                   "or the ordering temperature needs a dilution fridge).", "body"))

    story += [P("How non-collinear structures are classified", "h1"),
              P("For a non-collinear structure we group the moments by direction into collinear pieces and "
                "classify each piece. <b>DAG-type</b>: every piece is an altermagnet (DAG splits into three). "
                "<b>Mixed</b>: only some pieces are. <b>Collinear altermagnet</b>: the textbook case. "
                "Whether the DAG-type and mixed cases should be called altermagnets is an open question for "
                "this project.", "body"),
              P("Cooling column: 4He for T<sub>N</sub> of 2 K or more, 3He for 0.3-2 K, dilution fridge below "
                "0.3 K (boundaries to confirm with UCSC). P(H) is in the Cartesian frame of the file's cell "
                "(x along a, y in the ab-plane).", "small")]

    head = ["", "Compound", "T<sub>N</sub> (K)", "Cooling", "Type", "Ising", "Samples", "Why"]
    widths = [0.22, 1.25, 0.62, 0.58, 1.05, 0.62, 0.66, 2.0]
    for tier in (1, 2):
        part = [e for e in short if e["tier"] == tier]
        rws = [[P(h, "head") for h in head]]
        for i, e in enumerate(part, 1):
            f, nick = display(e["formula"])
            name = f"<b>{sub(f)}</b>" + (f"<br/><font color='#5b6472'>{escape(nick)}</font>" if nick else "")
            rws.append([P(str(i), "cell"), P(name, "cell"), P(tn(e), "cell"), P(e["cryostat"], "cell"),
                        P(escape(short_type(e["am_type"])), "cell"),
                        P(L.check(e, "ising")["status"].replace("_", " "), "cell"),
                        P(L.check(e, "samples")["status"].replace("_", " "), "cell"), P(text(e["reason"]), "cell")])
        story += [CondPageBreak(2.5 * inch), P(f"Tier {tier} ({len(part)})", "h1"),
                  table(rws, [w * inch for w in widths])]

    story += [CondPageBreak(1.5 * inch), P("Already known: benchmarks and controls", "h1"),
              P("Measured compounds with a degree-3+ phase that are already called altermagnets, or for which "
                "field selection has already been proposed or seen.", "small")]
    rws = [[P(h, "head") for h in ["Compound", "T<sub>N</sub> (K)", "Degree", "Why it is not new"]]]
    for e in known:
        rws.append([P(f"<b>{sub(display(e['formula'])[0])}</b>", "cell"), P(tn(e), "cell"),
                    P(str(e["n_min"]), "cell"), P(text(e["reason"]), "cell")])
    story += [table(rws, [w * inch for w in (1.25, 0.62, 0.62, 4.51)])]

    story += [PageBreak(), P("Details and sources for each candidate", "h1"),
              P("Each claim links the page it was taken from. 'None found' lists what was searched; it is an "
                "absence of evidence, not proof. Each candidate also has a measurement note in the repository "
                "(best field direction, directions with zero effect, expected scaling).", "small")]
    for e in short:
        f, nick = display(e["formula"])
        block = [P(f"{sub(f)}" + (f" <font color='#5b6472' size='10'>({escape(nick)})</font>" if nick else "")
                   + f" <font color='#5b6472' size='9.5'>· tier {e['tier']}</font>", "h2"),
                 P(f"MAGNDATA {', '.join(e['labels'])} · T<sub>N</sub> {tn(e)} K · degree {e['n_min']} · "
                   f"P(H) = {poly(e['polynomials'])} · {escape(e['am_type'])}", "small"),
                 P(f"<b>Why:</b> {text(e['reason'])}", "detail")]
        for key, title in CHECKS:
            c = L.check(e, key)
            line = f"<b>{title}</b> {escape(c['status'].replace('_', ' '))}"
            if c.get("note"):
                line += f": {text(c['note'])}"
            if c.get("sources"):
                line += " (" + ", ".join(link(s, refs) for s in c["sources"]) + ")"
            if c.get("checked"):
                line += f" <font color='#5b6472'>[searched: {text('; '.join(c['checked']))}]</font>"
            block.append(P(line, "detail"))
            block[-1].bulletText = "•"
        story.append(KeepTogether(block))

    story += [CondPageBreak(1.5 * inch), P("References used in several entries", "h1")]
    for k, v in refs.items():
        story.append(P(f"<b>{escape(k)}</b>: {link(k, refs).replace('>' + escape(k) + '<', '>' + text(v['title']) + '<')}",
                       "detail"))
        story[-1].bulletText = "•"

    out.parent.mkdir(parents=True, exist_ok=True)
    pdf = SimpleDocTemplate(str(out), pagesize=letter, leftMargin=0.75 * inch, rightMargin=0.75 * inch,
                            topMargin=0.7 * inch, bottomMargin=0.8 * inch,
                            title="Draft shortlist: new altermagnet candidates", author="staggered-field")
    pdf.build(story, onFirstPage=footer, onLaterPages=footer)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(ROOT / "results" / "shortlist.pdf"))
    out = Path(ap.parse_args().out)
    build(out)
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
