"""MAGNDATA .mcif -> MagneticStructure (commensurate structures only).

Conventions
-----------
* Symmetry operations come from BOTH loops: ``magn_operation`` and
  ``magn_centering``. The centring loop holds the anti-centrings
  (``x+1/2,y,z,-1``) that make a structure type IV; skipping it would make NiO
  look as if it allowed the coupling.
* Time-reversal flag in the file: +1 = no time reversal, -1 = time reversal.
* Moments in the file are components along the unit vectors a/|a|, b/|b|, c/|c|
  (Bohr magnetons). They are converted to Cartesian with x || a, y in the
  ab-plane, z || a x b.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from fractions import Fraction
from pathlib import Path

import numpy as np

from ..engine.groups import Op, unique_ops
from .cif import CifBlock, read_cif

MOMENT_TOL = 1e-3   # Bohr magnetons; moments are given to 2-4 decimals
_TERM = re.compile(r"[+-]?[^+-]+")
_NUM = re.compile(r"^-?\d+(\.\d*)?|^-?\.\d+")


class MCIFError(ValueError):
    """A field we need is missing or malformed."""


@dataclass
class SymOp:
    W: np.ndarray            # 3x3 int, lattice basis of the file's cell
    t: np.ndarray            # 3 floats (fractional translation)
    theta: int               # +1, or -1 for time reversal


def parse_symop(s: str) -> SymOp:
    """'x+1/2,-y+1/2,-z+1/2,-1' -> SymOp. Accepts x-y, -x+y, 2x, 0.5, etc."""
    parts = s.replace(" ", "").lower().split(",")
    if len(parts) != 4:
        raise MCIFError(f"bad symmetry operation {s!r}")
    W = np.zeros((3, 3), dtype=int)
    t = np.zeros(3)
    for row, expr in enumerate(parts[:3]):
        for term in _TERM.findall(expr):
            var = term[-1] if term[-1] in "xyz" else None
            coef_txt = term[:-1] if var else term
            if coef_txt in ("", "+", "-"):
                coef = Fraction(f"{coef_txt}1")
            else:
                coef = Fraction(coef_txt.rstrip("*"))
            if var:
                if coef.denominator != 1:
                    raise MCIFError(f"non-integer rotation coefficient in {s!r}")
                W[row, "xyz".index(var)] += int(coef)
            else:
                t[row] += float(coef)
    theta = int(parts[3])
    if theta not in (1, -1):
        raise MCIFError(f"bad time-reversal flag in {s!r}")
    return SymOp(W, t, theta)


def _num(s: str | None) -> float:
    """CIF number with optional uncertainty: '4.6950(3)' -> 4.695."""
    if s is None:
        raise MCIFError("missing number")
    s = s.strip().replace("−", "-").replace("–", "-").replace("‒", "-")
    m = _NUM.match(s)
    if not m:
        raise MCIFError(f"not a number: {s!r}")
    return float(m.group(0))


def lattice_from_cell(a, b, c, alpha, beta, gamma) -> np.ndarray:
    """Rows are the lattice vectors in Cartesian: a || x, b in xy-plane."""
    al, be, ga = np.radians([alpha, beta, gamma])
    cx = c * np.cos(be)
    cy = c * (np.cos(al) - np.cos(be) * np.cos(ga)) / np.sin(ga)
    cz = np.sqrt(max(c * c - cx * cx - cy * cy, 0.0))
    return np.array([[a, 0, 0], [b * np.cos(ga), b * np.sin(ga), 0], [cx, cy, cz]])


def _parse_k(s: str) -> np.ndarray:
    vals = s.strip().strip("[]").replace(",", " ").split()
    return np.array([float(Fraction(v)) for v in vals])


@dataclass
class Site:
    label: str
    species: str
    frac: np.ndarray
    moment: np.ndarray       # Cartesian, Bohr magnetons
    occupancy: float = 1.0


@dataclass
class MagneticStructure:
    label: str
    formula: str | None
    bns_number: str
    bns_name: str | None
    parent_it: int
    parent_name: str | None
    k_vectors: list[np.ndarray] | None
    lattice: np.ndarray
    ops: list[SymOp]         # operation loop x centring loop, all combined
    sites: list[Site]        # asymmetric unit
    warnings: list[str] = field(default_factory=list)

    # -- symmetry views ---------------------------------------------------
    def mpg(self) -> list[Op]:
        """Magnetic point group: distinct (W, tau), translations dropped."""
        return unique_ops([op.W for op in self.ops],
                          [1 if op.theta == -1 else 0 for op in self.ops])

    def k_is_zero(self) -> bool | None:
        if self.k_vectors is None:
            return None
        return all(np.allclose(k, 0) for k in self.k_vectors)

    def w_cartesian(self, W: np.ndarray) -> np.ndarray:
        LT = self.lattice.T
        return LT @ W @ np.linalg.inv(LT)

    # -- full cell ----------------------------------------------------------
    def _warn(self, msg: str) -> None:
        if msg not in self.warnings:
            self.warnings.append(msg)

    def full_cell(self, tol: float = 1e-4):
        """All atoms in the magnetic cell: (positions, species, Cartesian moments).

        Partially occupied sites that share a position (antisite disorder) are
        resolved by keeping the majority site, with a warning. Raises MCIFError
        if two fully occupied atoms overlap, or if symmetry puts two different
        moments on one site (a broken file or a reader bug)."""
        pos, spec, mom, occ, lab = [], [], [], [], []
        # majority sites first, so minority ones are the ones dropped
        for s in sorted(self.sites, key=lambda s: -s.occupancy):
            for op in self.ops:
                x = (op.W @ s.frac + op.t) % 1.0
                x[np.isclose(x, 1.0, atol=tol)] = 0.0
                m = op.theta * round(np.linalg.det(op.W)) * self.w_cartesian(op.W) @ s.moment
                for k, p in enumerate(pos):
                    d = (x - p + 0.5) % 1.0 - 0.5
                    if np.all(np.abs(d) < tol):
                        partial = min(occ[k], s.occupancy) < 1.0
                        if lab[k] != s.label and partial:
                            self._warn(f"disordered site: {s.label} (occupancy {s.occupancy:g}) "
                                       f"shares a position with {lab[k]}; kept {lab[k]}")
                        elif lab[k] != s.label and spec[k] != s.species:
                            raise MCIFError(f"{s.label} overlaps {lab[k]} ({spec[k]})")
                        elif not np.allclose(mom[k], m, atol=MOMENT_TOL):
                            raise MCIFError(f"inconsistent moment on {s.label}: "
                                            f"{np.round(mom[k], 3)} vs {np.round(m, 3)}")
                        elif lab[k] != s.label:
                            self._warn("file lists symmetry-equivalent sites separately; merged")
                        break
                else:
                    pos.append(x)
                    spec.append(s.species)
                    mom.append(m)
                    occ.append(s.occupancy)
                    lab.append(s.label)
        return np.array(pos), spec, np.array(mom)


def _ops(block: CifBlock) -> list[SymOp]:
    main = block.column("_space_group_symop_magn_operation.xyz")
    cent = block.column("_space_group_symop_magn_centering.xyz") or ["x,y,z,+1"]
    if not main:
        raise MCIFError("no _space_group_symop_magn_operation loop "
                        "(incommensurate structures are not supported yet)")
    g_ops = [parse_symop(s) for s in main]
    c_ops = [parse_symop(s) for s in cent]
    out = []
    for c in c_ops:
        for g in g_ops:
            out.append(SymOp(c.W @ g.W, (c.W @ g.t + c.t) % 1.0, c.theta * g.theta))
    return out


def read_mcif(path: str | Path) -> MagneticStructure:
    path = Path(path)
    b = read_cif(path)
    warnings = list(b.warnings)

    cell = [_num(b.get(f"_cell_length_{x}")) for x in "abc"] + \
           [_num(b.get(f"_cell_angle_{x}")) for x in ("alpha", "beta", "gamma")]
    lattice = lattice_from_cell(*cell)
    ops = _ops(b)

    labels = b.column("_atom_site_label")
    types = b.column("_atom_site_type_symbol") or labels
    xyz = [b.column(f"_atom_site_fract_{c}") for c in "xyz"]
    if not labels or any(col is None for col in xyz):
        raise MCIFError("missing atom-site loop")
    m_lab = b.column("_atom_site_moment.label") or []
    m_xyz = [b.column(f"_atom_site_moment.crystalaxis_{c}") or [] for c in "xyz"]
    unit = lattice / np.linalg.norm(lattice, axis=1)[:, None]
    moments = {}
    for i, lab in enumerate(m_lab):
        comp = np.array([_num(m_xyz[k][i]) for k in range(3)])
        moments[lab] = comp @ unit          # components along unit cell vectors -> Cartesian
    occ_col = b.column("_atom_site_occupancy")
    sites = [Site(lab, re.sub(r"[\d+-]+$", "", typ) or typ,
                  np.array([_num(xyz[k][i]) for k in range(3)]),
                  moments.get(lab, np.zeros(3)),
                  _num(occ_col[i]) if occ_col and occ_col[i] not in ("?", ".") else 1.0)
             for i, (lab, typ) in enumerate(zip(labels, types))]
    unknown = set(moments) - set(labels)
    if unknown:
        warnings.append(f"moments for unknown sites {sorted(unknown)}")

    k_raw = b.column("_parent_propagation_vector.kxkykz", "_magnetic_propagation_vector_kxkykz")
    k_vectors = [_parse_k(k) for k in k_raw] if k_raw else None
    label = path.stem
    if k_vectors is None and label.startswith("0."):
        k_vectors = [np.zeros(3)]
        warnings.append("no propagation vector in file; k = 0 taken from MAGNDATA label")

    bns = b.get("_space_group_magn.number_BNS")
    parent = b.get("_parent_space_group.IT_number")
    if bns is None or parent is None:
        raise MCIFError("missing BNS number or parent space group")
    bns = re.sub(r"^no\.?\s*", "", bns.strip(), flags=re.I)   # 'No.  160.67' -> '160.67'
    return MagneticStructure(
        label=label,
        formula=b.get("_chemical_formula_sum"),
        bns_number=bns,
        bns_name=b.get("_space_group_magn.name_BNS"),
        parent_it=int(_num(parent)),
        parent_name=b.get("_parent_space_group.name_H-M_alt"),
        k_vectors=k_vectors,
        lattice=lattice,
        ops=ops,
        sites=sites,
        warnings=warnings,
    )
