"""Symmetry engine: magnetic point group -> lowest-degree odd field coupling."""
from __future__ import annotations

from dataclasses import dataclass, field

import sympy as sp

from .groups import (Op, fingerprint, has_PT, has_T, mpg_from_database, msg_type,
                     uni_from_bns, unique_ops)
from .invariants import (field_action, is_invariant, lowest_odd_degree,
                         molien_coefficients, reynolds_basis)


@dataclass
class FieldCoupling:
    """Result for one magnetic point group."""
    has_T: bool
    has_PT: bool
    n_min: int | None                 # lowest odd degree, None if forbidden at all orders
    n_invariants: int                 # number of independent invariants at n_min
    basis: list[sp.Expr] = field(default_factory=list)

    @property
    def forbidden_reason(self) -> str | None:
        if self.has_T:
            return "T in M (anti-translation, type IV)"
        if self.has_PT:
            return "PT in M"
        return None


def analyze(ops: list[Op], with_basis: bool = True) -> FieldCoupling:
    coeffs = molien_coefficients(ops)
    n = lowest_odd_degree(coeffs)
    basis = reynolds_basis(ops, n) if (with_basis and n is not None) else []
    if basis:
        assert len(basis) == coeffs[n], "Reynolds rank disagrees with Molien count"
    return FieldCoupling(has_T(ops), has_PT(ops), n,
                         int(coeffs[n]) if n is not None else 0, basis)


__all__ = ["Op", "FieldCoupling", "analyze", "field_action", "fingerprint", "has_PT",
           "has_T", "is_invariant", "lowest_odd_degree", "molien_coefficients",
           "mpg_from_database", "msg_type", "reynolds_basis", "uni_from_bns", "unique_ops"]
