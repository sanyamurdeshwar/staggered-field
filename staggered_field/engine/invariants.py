"""Odd field polynomials allowed by a magnetic point group (Eqs. 2, 4, 5 of the proposal).

H is an axial, time-odd 3-vector, so an operation (W, tau) acts on it with

    D(g) = (-1)^tau * det(W) * W        (always a 3x3 matrix).

Equivalent R-form for odd degree n:  P(D H) = P(H)  <=>  P(W H) = chi(g) P(H),
with chi(g) = (-1)^tau det(W).

Molien counts use only det and trace, so they are the same in any basis.
Polynomials from ``reynolds_basis`` are written in the basis of the W matrices
(the lattice basis of the setting); for cubic, tetragonal and orthorhombic
conventional cells that is a Cartesian frame along a, b, c.
"""
from __future__ import annotations

from fractions import Fraction
from typing import Iterable

import numpy as np
import sympy as sp

from .groups import Op

NMAX = 11  # first odd degree is always <= 9; 11 leaves headroom
Hx, Hy, Hz = sp.symbols("H_x H_y H_z")
_HV = sp.Matrix([Hx, Hy, Hz])

# "axial_odd" is the physical action. The others exist only so tests can show
# that getting the sign factors wrong changes the answers.
ACTIONS = ("axial_odd", "polar_with_character", "polar", "polar_odd", "axial_even")


def _det(W: np.ndarray) -> int:
    return int(round(np.linalg.det(W)))


def field_action(op: Op) -> np.ndarray:
    """D(g) = (-1)^tau det(W) W."""
    return (-1) ** op.tau * _det(op.W) * op.W


def sym_power_traces(M: np.ndarray, nmax: int = NMAX) -> list[int]:
    """Coefficients of 1/det(I - tM) = sum_n t^n tr Sym^n(M), exact for integer M."""
    a1 = int(round(np.trace(M)))
    a2 = int(round((np.trace(M) ** 2 - np.trace(M @ M)) / 2))
    a3 = _det(M)
    c = [1]
    for n in range(1, nmax + 1):
        v = a1 * c[n - 1]
        if n >= 2:
            v -= a2 * c[n - 2]
        if n >= 3:
            v += a3 * c[n - 3]
        c.append(v)
    return c


def molien_coefficients(ops: Iterable[Op], nmax: int = NMAX,
                        action: str = "axial_odd") -> list[Fraction]:
    """Eq. (4): number of independent invariants of each degree 0..nmax."""
    ops = list(ops)
    total = [Fraction(0)] * (nmax + 1)
    for op in ops:
        d = _det(op.W)
        if action == "axial_odd":
            M, w = field_action(op), 1
        elif action == "polar_with_character":
            M, w = op.W, (-1) ** op.tau * d
        elif action == "polar":
            M, w = op.W, 1
        elif action == "polar_odd":
            M, w = (-1) ** op.tau * op.W, 1
        elif action == "axial_even":
            M, w = d * op.W, 1
        else:
            raise ValueError(f"unknown action {action!r}; choose from {ACTIONS}")
        for n, cn in enumerate(sym_power_traces(M, nmax)):
            total[n] += w * cn
    return [x / len(ops) for x in total]


def lowest_odd_degree(coeffs: list[Fraction]) -> int | None:
    for n in range(1, len(coeffs), 2):
        if coeffs[n] != 0:
            return n
    return None


def _monomials(n: int) -> list[sp.Expr]:
    return [Hx**i * Hy**j * Hz**(n - i - j)
            for i in range(n + 1) for j in range(n + 1 - i)]


def _subs_from_matrices(mats: list[sp.Matrix]) -> list[dict]:
    return [dict(zip((Hx, Hy, Hz), list(M * _HV))) for M in mats]


def _substitutions(ops: list[Op]) -> list[dict]:
    return _subs_from_matrices([sp.Matrix(field_action(op)) for op in ops])


def is_invariant(p: sp.Expr, ops: Iterable[Op]) -> bool:
    """Substitution check of P(D H) = P(H) against every element."""
    return all(sp.expand(p.xreplace(s) - p) == 0 for s in _substitutions(list(ops)))


def reynolds_basis_from_matrices(mats: list[sp.Matrix], n: int) -> list[sp.Expr]:
    """Eq. (5) for explicit 3x3 field matrices (exact sympy entries). Averages every
    degree-n monomial, keeps an independent subset, re-checks each by substitution."""
    subs = _subs_from_matrices(mats)
    monos = _monomials(n)
    rows: list[list] = []
    basis: list[sp.Expr] = []
    for m in monos:
        p = sp.expand(sum(m.xreplace(s) for s in subs) / len(mats))
        if p == 0:
            continue
        poly = sp.Poly(p, Hx, Hy, Hz)
        vec = [poly.coeff_monomial(mm) for mm in monos]
        if sp.Matrix(rows + [vec]).rank() > len(rows):
            rows.append(vec)
            basis.append(sp.factor(p))
    for p in basis:
        assert all(sp.simplify(p.xreplace(s) - p) == 0 for s in subs)
    return basis


def reynolds_basis(ops: Iterable[Op], n: int) -> list[sp.Expr]:
    """Reynolds basis in the basis of the W matrices (exact integers)."""
    return reynolds_basis_from_matrices([sp.Matrix(field_action(op)) for op in ops], n)


_SNAP_CONSTANTS = [sp.sqrt(2), sp.sqrt(3)]


def _snap(x: float) -> sp.Expr:
    return sp.nsimplify(round(float(x), 8), _SNAP_CONSTANTS, tolerance=1e-6)


def cartesian_field_matrices(ops: Iterable[Op], lattice: np.ndarray) -> list[sp.Matrix] | None:
    """D(g) in the Cartesian frame of ``lattice`` (rows = lattice vectors; x || a,
    y in the ab-plane). Entries are snapped to exact values (0, 1/2, sqrt(3)/2, ...)
    and each matrix must come out exactly orthogonal; returns None if not."""
    LT = np.asarray(lattice, dtype=float).T
    inv = np.linalg.inv(LT)
    out = []
    for op in ops:
        Dc = LT @ field_action(op) @ inv
        M = sp.Matrix(3, 3, [_snap(v) for v in Dc.ravel()])
        if (M * M.T - sp.eye(3)).applyfunc(sp.simplify) != sp.zeros(3, 3):
            return None
        out.append(M)
    return out


def piezomagnetic_components(ops: Iterable[Op]) -> int:
    """Number of independent piezomagnetic coefficients (M_i = Lambda_ijk strain_jk)
    allowed by the group: invariants of (axial, time-odd vector) x (symmetric polar
    time-even rank-2 tensor). Non-zero means random strain plus a field can act as a
    random staggered field -- a confound for transition-broadening measurements."""
    ops = list(ops)
    total = 0.0
    for op in ops:
        W = op.W.astype(float)
        chi_D = (-1) ** op.tau * _det(op.W) * np.trace(W)
        chi_sym2 = (np.trace(W) ** 2 + np.trace(W @ W)) / 2
        total += chi_D * chi_sym2
    n = total / len(ops)
    assert abs(n - round(n)) < 1e-9, n
    return int(round(n))
