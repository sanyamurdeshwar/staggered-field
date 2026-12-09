"""Order-parameter class: does Eq. (1) (one-component L, two domains) apply?

* type IV      -- an anti-translation puts T in M: forbidden at all orders.
* enlarged     -- k != 0 without anti-translation: no coupling linear in L.
* two-domain   -- k = 0 and |M| = |G|: M has index 2 in the grey parent group,
                  so the only domains are A+ and A-. Eq. (1) applies directly.
* multi-domain -- k = 0 and |M| < |G|: 2|G|/|M| domains; the M-invariant
                  polynomial describes one domain, the others follow by symmetry.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import spglib

from ..engine.groups import has_T
from .mcif import MagneticStructure


@lru_cache(maxsize=None)
def parent_point_group_order(it_number: int) -> int:
    """|G| for crystallographic space group number 1..230."""
    for hall in range(1, 531):
        if spglib.get_spacegroup_type(hall).number == it_number:
            rots = spglib.get_symmetry_from_database(hall)["rotations"]
            return len({tuple(np.asarray(r).ravel()) for r in rots})
    raise ValueError(f"no space group {it_number}")


@dataclass
class OrderClass:
    kind: str                 # "type IV" | "enlarged" | "two-domain" | "multi-domain" | "unknown"
    n_domains: int | None
    mpg_order: int
    parent_order: int

    @property
    def summary(self) -> str:
        if self.kind == "multi-domain":
            return f"multi-domain ({self.n_domains} domains)"
        return self.kind


def classify(ms: MagneticStructure) -> OrderClass:
    M = ms.mpg()
    G = parent_point_group_order(ms.parent_it)
    if has_T(M):
        return OrderClass("type IV", None, len(M), G)
    k0 = ms.k_is_zero()
    if k0 is None:
        return OrderClass("unknown", None, len(M), G)
    if not k0:
        return OrderClass("enlarged", None, len(M), G)
    n_dom = 2 * G // len(M)
    return OrderClass("two-domain" if n_dom == 2 else "multi-domain", n_dom, len(M), G)
