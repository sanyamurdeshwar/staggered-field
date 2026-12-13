"""Database-wide screen for field-selectable antiferromagnetic order.

Every structure passes through five stages; the first one it fails is recorded
with a reason, so the funnel is fully accounted for.

  1 readable      read without error and not excluded in data/magndata_review.yaml
  2 symmetry      agrees with spglib (any tolerance level) or accepted in the review
  3 allowed       odd field coupling allowed: no T and no PT in the magnetic point group
  4 two-domain    exactly two domains (A+, A-), so F = -lambda L P(H) applies directly
  5 compensated   antiferromagnet: collinear altermagnet, or non-collinear with a net
                  moment below 5% of the total (ferro- and ferrimagnets are dropped)

Ranking: degree 3+ first; pure compounds before doped ones (mixed sites); then by
how likely the magnetic ion is to be Ising-like; then alphabetically.

Survivors are tagged by how likely their magnetic ion is to be Ising-like (from the
ion and its charge in the file), grouped by compound, and ranked.
"""
from __future__ import annotations

import csv
import json
import os
import re
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from fractions import Fraction
from functools import reduce
from math import gcd
from multiprocessing import Pool
from pathlib import Path

import numpy as np

STAGES = ["readable", "symmetry", "allowed", "two-domain", "compensated"]
NET_MOMENT_MAX = 0.05

# Ising tendency of magnetic ions. A heuristic for ranking only: every tag must be
# confirmed from the literature (crystal-field ground state, anisotropy measurements).
ISING_4F = {"Ce", "Pr", "Nd", "Sm", "Tb", "Dy", "Ho", "Er", "Tm", "Yb"}
S_STATE = {("Gd", 3), ("Eu", 2), ("Mn", 2), ("Fe", 3), ("Cr", 3)}   # (near-)isotropic ions
ANISO_3D = {("Co", 2), ("Fe", 2)}                                    # can be strongly anisotropic


def ising_tag(ions: list[tuple[str, int | None]]) -> tuple[int, str]:
    """(rank, text) for the magnetic ions present; lower rank = more promising."""
    tags = []
    for el, q in ions:
        if el in ISING_4F:
            tags.append((0, f"{el}{q or ''}{'+' if q else ''}: 4f ion, often Ising (confirm)"))
        elif (el, q) in ANISO_3D:
            tags.append((1, f"{el}{q}+: can be Ising-like (confirm)"))
        elif el in ("Co", "Fe") and q is None:
            tags.append((1, f"{el} (charge not given): possibly Ising-like (confirm)"))
        elif (el, q) in S_STATE or (el == "Gd"):
            tags.append((3, f"{el}{q or ''}{'+' if q else ''}: S-state ion, nearly isotropic"))
        else:
            tags.append((2, f"{el}{q or ''}{'+' if q else ''}: not a typical Ising ion"))
    if not tags:
        return 4, "no magnetic ion identified"
    best = min(t[0] for t in tags)
    return best, "; ".join(sorted({t[1] for t in tags}))


# ------------------------------------------------------------------ formulas
_EL = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)")


_TOK = re.compile(r"([A-Z][a-z]?)(\d*\.?\d*)|(\()|(\))(\d*\.?\d*)")


def formula_counts(text: str) -> dict[str, Fraction]:
    """'K Fe3 (O H)6 (S O4)2' -> {K: 1, Fe: 3, O: 14, H: 6, S: 2}; handles nested brackets."""
    stack: list[dict[str, Fraction]] = [defaultdict(Fraction)]
    for el, n, opening, closing, mult in _TOK.findall(re.sub(r"\s+", "", text)):
        if el:
            stack[-1][el] += Fraction(n) if n else Fraction(1)
        elif opening:
            stack.append(defaultdict(Fraction))
        elif closing and len(stack) > 1:
            inner = stack.pop()
            k = Fraction(mult) if mult else Fraction(1)
            for e, v in inner.items():
                stack[-1][e] += v * k
    while len(stack) > 1:                       # unbalanced brackets: fold in as written
        inner = stack.pop()
        for e, v in inner.items():
            stack[-1][e] += v
    return dict(stack[0])


_ANIONS = ["C", "Si", "Ge", "N", "P", "As", "Sb", "S", "Se", "Te", "B", "H", "D", "O", "F", "Cl", "Br", "I"]


def _element_key(el: str):
    return (1, _ANIONS.index(el)) if el in _ANIONS else (0, el)


def canonical_formula(counts: dict[str, Fraction]) -> str:
    """Reduced formula, cations alphabetical then anions last, e.g. 'Al5Dy3O12', 'MnF2'."""
    counts = {k: Fraction(v).limit_denominator(1000) for k, v in counts.items() if v}
    if not counts:
        return "?"
    den = reduce(lambda a, b: a * b // gcd(a, b), [v.denominator for v in counts.values()], 1)
    ints = {k: int(v * den) for k, v in counts.items()}
    g = reduce(gcd, ints.values())
    return "".join(f"{k}{'' if v // g == 1 else v // g}"
                   for k, v in sorted(ints.items(), key=lambda kv: _element_key(kv[0])))


def cell_counts(spec: list[str]) -> dict[str, Fraction]:
    counts: dict[str, Fraction] = defaultdict(Fraction)
    for s in spec:
        for part in s.split("+"):                       # mixed sites like 'Cu0.5+Fe0.5'
            m = re.fullmatch(r"([A-Z][a-z]?)([\d.]*)", part)
            if m:
                counts[m.group(1)] += Fraction(m.group(2)) if m.group(2) else Fraction(1)
    return dict(counts)


# ------------------------------------------------------------------ per structure
@dataclass
class ScreenRow:
    label: str
    formula: str = "?"
    T_N: float | None = None
    bns: str | None = None
    dropped_at: str | None = None        # stage name, or None for survivors
    reason: str = ""
    order_class: str | None = None
    n_min: int | None = None
    altermagnet: str | None = None
    net_moment: float | None = None      # |sum m| / sum |m|
    ions: list = field(default_factory=list)
    ising_rank: int = 4
    ising: str = ""
    symmetry_check: str | None = None
    review: str | None = None
    crosscheck: str = "n/a"
    doped: bool = False                  # has substitutionally mixed sites
    polynomials: list[str] = field(default_factory=list)


def _num(s):
    if s is None:
        return None
    m = re.match(r"-?\d+(\.\d*)?", s.strip())
    return float(m.group(0)) if m else None


def _magnetic_ions(block, ms, mom) -> list[tuple[str, int | None]]:
    labels = block.column("_atom_site_label") or []
    types = block.column("_atom_site_type_symbol") or labels
    raw = dict(zip(labels, types))
    out = set()
    for s in ms.sites:
        if np.linalg.norm(s.moment) > 1e-3:
            m = re.match(r"([A-Z][a-z]?)(\d*)([+-]?)", raw.get(s.label, s.species))
            q = int(m.group(2)) if m and m.group(2) and m.group(3) == "+" else None
            out.add((m.group(1) if m else s.species, q))
    return sorted(out, key=lambda x: (x[0], x[1] or 0))


def screen_one(path: str) -> dict:
    from .ingest.cif import read_cif
    from .ingest.mcif import MCIFError, read_mcif
    from .pipeline import analyze_file
    p = Path(path)
    row = ScreenRow(label=p.stem)
    block = read_cif(p)
    if block.column("_space_group_symop_magn_ssg_operation.algebraic"):
        row.dropped_at, row.reason = "readable", "incommensurate (not supported yet)"
        return asdict(row)
    row.T_N = _num(block.get("_transition_temperature"))
    rec = analyze_file(p, with_polynomials=False)
    row.review, row.bns, row.symmetry_check = rec.review, rec.bns_file, rec.symmetry_check
    if rec.error or (rec.review or "").startswith("exclude"):
        row.dropped_at = "readable"
        row.reason = "excluded after review" if (rec.review or "").startswith("exclude") else rec.error
        return asdict(row)
    try:
        ms = read_mcif(p)
        pos, spec, mom = ms.full_cell()
    except (MCIFError, ValueError) as e:
        row.dropped_at, row.reason = "readable", str(e)
        return asdict(row)
    f = block.get("_chemical_formula_sum")
    row.formula = canonical_formula(formula_counts(f) if f else cell_counts(spec))
    row.doped = any("+" in sp for sp in spec)
    row.ions = _magnetic_ions(block, ms, mom)
    row.ising_rank, row.ising = ising_tag(row.ions)
    row.order_class, row.n_min, row.altermagnet = rec.order_class, rec.n_min, rec.altermagnet
    norms = np.linalg.norm(mom, axis=1)
    row.net_moment = float(np.linalg.norm(mom.sum(axis=0)) / norms.sum()) if norms.sum() > 0 else None

    sym_ok = (rec.symmetry_check or "").startswith("agrees") or (rec.review or "").startswith("accept")
    if not sym_ok:
        row.dropped_at, row.reason = "symmetry", rec.symmetry_check or "no symmetry check"
    elif rec.has_T or rec.has_PT or rec.n_min is None:
        row.dropped_at = "allowed"
        row.reason = "anti-translation (T)" if rec.has_T else "PT symmetry"
    elif rec.order_class != "two-domain":
        row.dropped_at, row.reason = "two-domain", rec.order_class or "unknown"
    else:
        am = rec.altermagnet or ""
        if not am.startswith("non-collinear"):
            if not am.startswith("altermagnet"):
                row.dropped_at, row.reason = "compensated", f"collinear, {am}"
        elif row.net_moment is None or row.net_moment >= NET_MOMENT_MAX:
            row.dropped_at = "compensated"
            row.reason = f"non-collinear with net moment {100 * (row.net_moment or 0):.0f}% of total"
    return asdict(row)


# ------------------------------------------------------------------ whole database
def run_screen(mcif_dir: Path, jobs: int | None = None, crosscheck_file: Path | None = None) -> list[dict]:
    files = [str(p) for p in sorted(Path(mcif_dir).glob("*.mcif")) if not p.name.startswith("._")]
    with Pool(jobs or os.cpu_count() or 1) as pool:
        rows = list(pool.imap(screen_one, files, chunksize=4))
    if crosscheck_file and Path(crosscheck_file).exists():
        cc = {}
        for line in open(crosscheck_file):
            r = json.loads(line)
            if "skip" in r:
                continue
            if any("timeout" in x for x in r["amcheck"] + r["spinspg"]):
                cc[r["label"]] = "timeout"
            else:
                cc[r["label"]] = "agree" if r["ours"] == r["amcheck"] == r["spinspg"] else "disagree"
        for r in rows:
            r["crosscheck"] = cc.get(r["label"], "n/a")
    return rows


def add_polynomials(rows: list[dict], mcif_dir: Path, jobs: int | None = None) -> None:
    survivors = [r for r in rows if r["dropped_at"] is None]
    paths = [str(Path(mcif_dir) / f"{r['label']}.mcif") for r in survivors]
    with Pool(jobs or os.cpu_count() or 1) as pool:
        polys = pool.map(_polys_one, paths, chunksize=2)
    for r, p in zip(survivors, polys):
        r["polynomials"] = p


def _polys_one(path: str) -> list[str]:
    from .pipeline import analyze_file
    return analyze_file(path, with_polynomials=True).polynomials


def funnel(rows: list[dict]) -> list[tuple[str, int, Counter]]:
    out, alive = [], len(rows)
    for st in STAGES:
        dropped = [r for r in rows if r["dropped_at"] == st]
        alive -= len(dropped)
        out.append((st, alive, Counter(r["reason"].split(":")[0][:70] for r in dropped)))
    return out


def group_compounds(rows: list[dict], db_formulas: dict[str, str] | None = None) -> list[dict]:
    """One entry per compound among the survivors, ranked."""
    groups: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        if r["dropped_at"] is None:
            groups[r["formula"]].append(r)
    out = []
    for formula, rs in groups.items():
        # a compound can have several magnetic phases; it counts as degree >= 3 if any
        # surviving phase is, and that phase represents it (lowest such degree first)
        rs = sorted(rs, key=lambda r: (r["n_min"] < 3, r["n_min"], [int(x) for x in r["label"].split(".")]))
        rep = rs[0]
        tns = sorted(r["T_N"] for r in rs if r["T_N"] is not None)
        out.append(dict(
            formula=formula, labels=[r["label"] for r in rs], n_min=rep["n_min"],
            polynomials=rep["polynomials"], T_N=(tns[0], tns[-1]) if tns else None,
            ising_rank=min(r["ising_rank"] for r in rs),
            ising=min(rs, key=lambda r: r["ising_rank"])["ising"],
            altermagnet=rep["altermagnet"], crosscheck=rep["crosscheck"], doped=all(r["doped"] for r in rs),
            in_db=(db_formulas or {}).get(formula), bns=rep["bns"]))
    out.sort(key=lambda g: (g["n_min"] < 3, g["doped"], g["ising_rank"], g["formula"]))
    return out
