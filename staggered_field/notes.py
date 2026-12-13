"""Measurement notes: turn a symmetry result into guidance an experimentalist can use.

For one magnetic structure (two-domain, coupling allowed) this computes:
  * P(H) and the domain-odd magnetization direction  dM ~ lambda L grad P
  * relative strength |P(h)| / max|P| for the standard crystal directions
    (zero = a direction where this mechanism is absent: a natural control)
  * the best field direction, as a Cartesian vector and nearest crystal direction
  * planes on which P vanishes (from the linear factors of P)
  * scaling predictions from Landau theory + critical scaling (to be confirmed)
  * confounds: whether symmetry allows piezomagnetism (random strain + field)
Settings that depend on the experiment live in data/notes_config.yaml.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field
from fractions import Fraction
from functools import reduce
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp
import yaml

from .engine import lowest_odd_degree, molien_coefficients
from .engine.invariants import (Hx, Hy, Hz, cartesian_field_matrices, piezomagnetic_components,
                                reynolds_basis_from_matrices)
from .ingest.mcif import MagneticStructure

CONFIG_FILE = Path(__file__).resolve().parent.parent / "data" / "notes_config.yaml"
H = (Hx, Hy, Hz)


def load_config() -> dict:
    if CONFIG_FILE.exists():
        return yaml.safe_load(CONFIG_FILE.read_text()) or {}
    return {}


# ------------------------------------------------------------------ geometry helpers
def crystal_to_cart(uvw, lattice) -> np.ndarray:
    v = np.asarray(lattice, float).T @ np.asarray(uvw, float)
    return v / np.linalg.norm(v)


def cart_to_crystal(v, lattice, max_index: int = 4) -> tuple[tuple[int, int, int], float]:
    """Nearest low-index crystal direction [uvw] and the angle (deg) between them."""
    v = np.asarray(v, float) / np.linalg.norm(v)
    best, best_cos = None, -2.0
    rng = range(-max_index, max_index + 1)
    for uvw in itertools.product(rng, rng, rng):
        if uvw == (0, 0, 0) or reduce(gcd, map(abs, uvw)) != 1:
            continue
        c = float(crystal_to_cart(uvw, lattice) @ v)
        if c > best_cos + 1e-9 or (abs(c - best_cos) <= 1e-9 and sum(map(abs, uvw)) < sum(map(abs, best))):
            best, best_cos = uvw, c
    return best, float(np.degrees(np.arccos(min(1.0, best_cos))))


def fmt_dir(uvw) -> str:
    return "[" + " ".join(f"{-x}̅" if x < 0 else str(x) for x in uvw) + "]"


def fmt_plane(hkl) -> str:
    return "(" + " ".join(f"{-x}̅" if x < 0 else str(x) for x in hkl) + ")"


def _small_ints(vec, tol=1e-6) -> tuple[int, ...]:
    fr = [Fraction(x).limit_denominator(12) for x in vec]
    den = reduce(lambda a, b: a * b // gcd(a, b), [f.denominator for f in fr], 1)
    ints = [int(f * den) for f in fr]
    g = reduce(gcd, [abs(i) for i in ints if i], 0) or 1
    ints = [i // g for i in ints]
    if next(i for i in ints if i) < 0:
        ints = [-i for i in ints]
    return tuple(ints)


def _positive_first(d):
    first = next(x for x in d if x)
    return d if first > 0 else tuple(-x for x in d)


STANDARD_DIRECTIONS = sorted(
    {_positive_first(d) for d in itertools.product((-1, 0, 1), repeat=3) if d != (0, 0, 0)},
    key=lambda d: (sum(map(abs, d)), [-x for x in d]))


# ------------------------------------------------------------------ analysis
@dataclass
class DirectionRow:
    uvw: tuple
    cart: np.ndarray
    rel: float           # |P| / max |P|
    sign: int


@dataclass
class PolyAnalysis:
    poly: sp.Expr
    grad: list[sp.Expr]
    best_cart: np.ndarray
    best_uvw: tuple
    best_angle: float
    n_equivalent_best: int
    zero_planes: list[tuple]
    other_zero_factors: list[sp.Expr]
    table: list[DirectionRow] = field(default_factory=list)


def _maximize(f, grad, seed_n=20000):
    i = np.arange(seed_n) + 0.5
    phi = np.arccos(1 - 2 * i / seed_n)
    th = np.pi * (1 + 5 ** 0.5) * i
    pts = np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], axis=1)
    vals = np.abs(f(*pts.T))
    h = pts[int(np.argmax(vals))]
    s = np.sign(f(*h)) or 1.0
    eta = 0.05
    for _ in range(400):                      # projected gradient ascent on |P|
        g = np.array(grad(*h), float)
        g = g - (g @ h) * h
        h_new = h + eta * s * g
        h_new /= np.linalg.norm(h_new)
        if abs(f(*h_new)) >= abs(f(*h)):
            h = h_new
        else:
            eta *= 0.5
        if eta < 1e-10:
            break
    return h * np.sign(f(*h) or 1.0)          # report the direction with P > 0


def analyze_polynomial(poly: sp.Expr, mats: list[sp.Matrix], lattice) -> PolyAnalysis:
    f = sp.lambdify(H, poly, "numpy")
    grad_exprs = [sp.factor(sp.diff(poly, v)) for v in H]
    gfun = sp.lambdify(H, grad_exprs, "numpy")
    best = _maximize(f, gfun)
    pmax = abs(f(*best))
    # symmetry-equivalent best directions (same sign of P); report the "nicest" member
    orbit = []
    for M in mats:
        v = np.array(M.evalf(), float) @ best
        if not any(np.allclose(v, o, atol=1e-6) for o in orbit):
            orbit.append(v)
    family = orbit + [-v for v in orbit]
    best = max(family, key=lambda v: (round(float(np.sum(v)), 6), tuple(np.round(v, 6))))
    best_uvw, best_ang = cart_to_crystal(best, lattice)
    # zeros from linear factors: P = 0 for fields in the plane normal to n
    planes, others = [], []
    for fac, _ in sp.factor_list(sp.expand(poly))[1]:
        if sp.Poly(fac, *H).total_degree() == 1:
            n = np.array([float(fac.coeff(v)) for v in H])
            hkl = _small_ints(np.asarray(lattice, float) @ n / np.abs(np.asarray(lattice) @ n).max())
            if hkl not in planes:
                planes.append(hkl)
        else:
            others.append(fac)
    rows = []
    for uvw in STANDARD_DIRECTIONS:
        c = crystal_to_cart(uvw, lattice)
        val = f(*c)
        rel = abs(val) / pmax if pmax else 0.0
        rows.append(DirectionRow(uvw, c, 0.0 if rel < 1e-9 else rel, int(np.sign(val)) if rel >= 1e-9 else 0))
    return PolyAnalysis(poly, grad_exprs, best, best_uvw, best_ang, len(orbit), planes, others, rows)


def altermagnet_crosscheck(ms: MagneticStructure, ours: str) -> str:
    """Run amcheck and spinspg if installed and report honestly whether they agree."""
    from .altermagnet import classify_altermagnet
    am = classify_altermagnet(ms)
    mine = [am.label] if am.collinear else am.subsystems
    try:
        from .external import amcheck_labels, spinspg_labels
        a, s_ = amcheck_labels(ms), spinspg_labels(ms)
    except ImportError:
        return f"{ours} (our check only; install the [crosscheck] extras to compare with amcheck/spinspg)"
    if mine == a == s_:
        return f"{ours} (ours, amcheck and spinspg agree)"
    return f"{ours} (DISAGREEMENT: amcheck {a}, spinspg {s_})"


@dataclass
class Notes:
    title: str
    label: str
    bns: str
    order_class: str
    altermagnet: str
    n: int | None
    polys: list[PolyAnalysis]
    piezo: int
    config: dict
    lattice: np.ndarray


def build_notes(ms: MagneticStructure, record, title: str, crosscheck: bool = True,
                crosscheck_status: str | None = None) -> Notes:
    """crosscheck=False skips running amcheck/spinspg (slow on big cells) and reports
    crosscheck_status from a saved comparison instead."""
    M = ms.mpg()
    coeffs = molien_coefficients(M)
    n = lowest_odd_degree(coeffs)
    polys = []
    if n is not None:
        mats = cartesian_field_matrices(M, ms.lattice)
        if mats is None:
            raise ValueError("Cartesian conversion failed for this cell")
        for p in reynolds_basis_from_matrices(mats, n):
            polys.append(analyze_polynomial(p, mats, ms.lattice))
    if crosscheck:
        am_line = altermagnet_crosscheck(ms, record.altermagnet or "")
    else:
        status = {"agree": "ours, amcheck and spinspg agree",
                  "disagree": "DISAGREEMENT with amcheck/spinspg, see results/altermagnet_crosscheck.md",
                  "timeout": "amcheck/spinspg timed out on this cell; our label only"}.get(
            crosscheck_status or "", "not cross-checked")
        am_line = f"{record.altermagnet or ''} ({status})"
    return Notes(title, ms.label, ms.bns_number, record.order_class or "", am_line,
                 n, polys, piezomagnetic_components(M), load_config(), ms.lattice)


# ------------------------------------------------------------------ rendering
def _expr(e) -> str:
    s = str(e).replace("**", "^").replace("*", "").replace("H_x", "Hx").replace("H_y", "Hy").replace("H_z", "Hz")
    return s


def _f(x: float) -> str:
    return f"{x + 0.0:.3f}".replace("-0.000", "0.000")      # no negative zeros


def render(nt: Notes, entry_id: str, script: str = "scripts/make_notes.py") -> str:
    cfg = nt.config
    uni = cfg.get("universality", {"name": "3D Ising", "beta": 0.3265, "delta": 4.789})
    bd = uni["beta"] * uni["delta"]
    L = []
    L += [f"# Measurement notes: {nt.title}", "",
          f"MAGNDATA {nt.label} · magnetic space group (BNS) {nt.bns} · generated by "
          f"`{script}` from the symmetry pipeline.", "",
          "> Symmetry results are exact. The scaling predictions in section 4 are standard "
          "Landau/critical-scaling estimates and are **to be confirmed with Sergey**. "
          "Lab-specific settings come from `data/notes_config.yaml`.", ""]
    L += ["## 1. Symmetry summary", "",
          f"- Domains: {nt.order_class}",
          f"- Altermagnet check: {nt.altermagnet}"]
    if nt.n is None:
        L += ["- **No odd field coupling at any order.** A uniform field cannot select a domain; "
              "nothing below applies.", ""]
        return "\n".join(L) + "\n"
    L += [f"- Lowest allowed coupling: F = −λ · L · P(H), degree n = {nt.n}"]
    for k, pa in enumerate(nt.polys):
        L += [f"- P{'' if len(nt.polys) == 1 else f'_{k + 1}'}(H) = **{_expr(pa.poly)}**"]
    L += ["- Frame: x ∥ a, y in the ab-plane, z ∥ a×b (for cubic, tetragonal and "
          "orthorhombic cells: x, y, z along a, b, c)."]
    if len(nt.polys) > 1:
        L += [f"- There are {len(nt.polys)} independent polynomials: the real P is an unknown "
              "combination of them (fixed by microscopic details), so each is analysed separately."]
    L += [""]

    for k, pa in enumerate(nt.polys):
        tag = "" if len(nt.polys) == 1 else f" (P_{k + 1})"
        L += [f"## 2. Which field directions to use{tag}", ""]
        b = pa.best_cart
        L += [f"- **Strongest effect:** field along ±({_f(b[0])}, {_f(b[1])}, {_f(b[2])}) in x,y,z, "
              f"which is the crystal direction {fmt_dir(pa.best_uvw)}"
              + ("" if pa.best_angle < 0.05 else f" to within {pa.best_angle:.1f}°")
              + f" ({pa.n_equivalent_best} symmetry-equivalent directions).",
              "- The two signs favour opposite domains (P is odd); which sign favours which "
              "domain depends on the sign of λ, which symmetry does not fix.",
              ]
        if pa.zero_planes:
            L += ["- **No effect** (P = 0) whenever the field lies in any of the planes "
                  + ", ".join(fmt_plane(p) for p in pa.zero_planes)
                  + ". Those geometries are natural control measurements."]
        if pa.other_zero_factors:
            L += ["- P also vanishes where " + "; ".join(f"{_expr(f)} = 0" for f in pa.other_zero_factors) + "."]
        L += ["", "| Field along | x, y, z unit vector | Relative effect | Sign of P |",
              "|---|---|---|---|"]
        for r in pa.table:
            rel = "0 (control)" if r.rel == 0 else f"{r.rel:.2f}"
            sgn = {1: "+", -1: "−", 0: "·"}[r.sign]
            L += [f"| {fmt_dir(r.uvw)} | ({_f(r.cart[0])}, {_f(r.cart[1])}, {_f(r.cart[2])}) | {rel} | {sgn} |"]
        L += ["", "Relative effect = |P(ĥ)| / max over all directions (same field magnitude).", ""]

        L += [f"## 3. What differs between the two domains{tag}", "",
              "The two domains (A+ and A−) differ in magnetization by",
              f"ΔM ∝ λ·L·∇P = ({', '.join(_expr(g) for g in pa.grad)}),",
              f"which grows as H^{nt.n - 1}. "]
        g = np.array([float(sp.lambdify(H, gi)(*pa.best_cart)) for gi in pa.grad])
        if np.linalg.norm(g) > 1e-12:
            gu, ga = cart_to_crystal(g, nt.lattice)
            L += [f"For the strongest field direction, ΔM points along ({_f(g[0] / np.linalg.norm(g))}, "
                  f"{_f(g[1] / np.linalg.norm(g))}, {_f(g[2] / np.linalg.norm(g))}) ≈ {fmt_dir(gu)}.", ""]

    n = nt.n
    L += ["## 4. How the signal should scale (theory, to confirm with Sergey)", "",
          f"Assumes a {uni['name']} transition (β = {uni['beta']}, δ = {uni['delta']}, βδ ≈ {bd:.2f}) "
          "and the induced staggered field h_s = λ·P(H).", "",
          f"- **Below T_N:** domain-odd magnetization ΔM ∝ H^{n - 1} (field-cooling with +h vs −h "
          "selects opposite domains).",
          f"- **At T_N:** the sharp transition is rounded over a reduced-temperature width "
          f"t* ∝ |λ·P(ĥ)|^(1/βδ) · H^(n/βδ) ≈ H^{n / bd:.2f}. Along zero directions it stays sharp.",
          f"- **Above T_N:** an extra nonlinear magnetization ∝ λ²·χ_s·P∇P ∝ H^{2 * n - 1}, whose "
          "size tracks the staggered susceptibility χ_s and peaks at T_N (no domain control needed).",
          "- A uniform field also shifts T_N (∝ H², through L²H² terms) without rounding it, so "
          "**rounding** is the signature of this coupling.", ""]

    L += ["## 5. Possible confounds", ""]
    if nt.piezo:
        L += [f"- **Piezomagnetism is allowed** ({nt.piezo} independent coefficient"
              f"{'s' if nt.piezo > 1 else ''}). Random strain plus a field then acts as a "
              "*random* staggered field linear in H, which also rounds the transition "
              "(Chakraborty, Schmalian & Fernandes, Phys. Rev. B, doi:10.1103/1vqq-9kzm). "
              "Tell them apart by the field dependence (≈ H vs ≈ H^"
              f"{n / bd:.1f}), the angular pattern above, and the absence of net domain selection."]
    else:
        L += ["- Piezomagnetism is forbidden by symmetry (no strain-induced linear term)."]
    L += ["- Defects or substitution can also create random fields; same discriminators apply.",
          "- Demagnetizing fields depend on sample shape; correct the internal field before "
          "comparing angles.", ""]

    L += ["## 6. Lab setup", ""]
    lab = (cfg.get("materials") or {}).get(entry_id, {}) or {}
    dirs = lab.get("lab_field_directions") or []
    if not dirs:
        L += ["_Not specified yet._ Once the UCSC field geometries are known, add them to "
              f"`data/notes_config.yaml` under `{entry_id}` and re-run `{script}`."]
    else:
        L += ["| Lab direction | Relative effect |", "|---|---|"]
        pa = nt.polys[0]
        f = sp.lambdify(H, pa.poly, "numpy")
        pmax = abs(f(*pa.best_cart))
        for d in dirs:
            c = crystal_to_cart(d, nt.lattice)
            L += [f"| {fmt_dir(tuple(d))} | {abs(f(*c)) / pmax:.2f} |"]
    for note in lab.get("notes", []) or []:
        L += [f"- {note}"]
    return "\n".join(L) + "\n"
