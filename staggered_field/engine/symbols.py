"""Magnetic point group from its Hermann-Mauguin symbol, in a Cartesian frame.

ASCII notation: '-' for an overbar, "'" for a prime (time reversal), e.g.
"4'/mm'm", "-6'm2'", "m-3m'", "2'/m".

Frame (BCS / Huang et al. conventions):
  monoclinic    unique axis y
  orthorhombic  positions x, y, z
  tetragonal    z, x, [110]
  trigonal      z, x            (x along the first basal axis; 32 = 321, 3m = 3m1)
  hexagonal     z, x, y
  cubic         x, [111], [110]
"""
from __future__ import annotations

import re

import numpy as np

from .groups import Op

_TOKEN = re.compile(r"(-?)([12346])('?)(?:/m('?))?|m('?)")
_DIRS = {
    "triclinic": [(0, 0, 1)],
    "monoclinic": [(0, 1, 0)],
    "orthorhombic": [(1, 0, 0), (0, 1, 0), (0, 0, 1)],
    "tetragonal": [(0, 0, 1), (1, 0, 0), (1, 1, 0)],
    "trigonal": [(0, 0, 1), (1, 0, 0)],
    "hexagonal": [(0, 0, 1), (1, 0, 0), (0, 1, 0)],
    "cubic": [(1, 0, 0), (1, 1, 1), (1, 1, 0)],
}


def _rot(axis, n: int) -> np.ndarray:
    d = np.asarray(axis, float) / np.linalg.norm(axis)
    th = 2 * np.pi / n
    K = np.array([[0, -d[2], d[1]], [d[2], 0, -d[0]], [-d[1], d[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def tokenize(symbol: str) -> list[tuple[str, int, int, int | None]]:
    """-> list of (kind, n, prime, mirror_prime); kind in {'rot', 'rotinv', 'mirror'}."""
    out, pos = [], 0
    s = symbol.replace(" ", "")
    while pos < len(s):
        m = _TOKEN.match(s, pos)
        if not m:
            raise ValueError(f"cannot parse {symbol!r} at {s[pos:]!r}")
        if m.group(2):
            kind = "rotinv" if m.group(1) else "rot"
            mp = None if m.group(4) is None and "/m" not in m.group(0) else int(m.group(4) == "'")
            out.append((kind, int(m.group(2)), int(m.group(3) == "'"), mp))
        else:
            out.append(("mirror", 2, int(m.group(5) == "'"), None))
        pos = m.end()
    return out


def crystal_system(tokens) -> str:
    ns = [t[1] for t in tokens if t[0] != "mirror"]
    if len(tokens) >= 2 and tokens[1][0] != "mirror" and tokens[1][1] == 3:
        return "cubic"
    first = tokens[0][1] if tokens[0][0] != "mirror" else 2
    if first == 6:
        return "hexagonal"
    if first == 3:
        return "trigonal"
    if first == 4:
        return "tetragonal"
    if len(tokens) == 3:
        return "orthorhombic"
    if first == 1 and not any(n > 1 for n in ns):
        return "triclinic"
    return "monoclinic"


def _close(gens: list[tuple[np.ndarray, int]]) -> list[Op]:
    def key(R, t):
        return (tuple(np.round(R, 8).ravel() + 0.0), t)

    elems = {key(np.eye(3), 0): (np.eye(3), 0)}
    frontier = list(elems.values())
    while frontier:
        new = []
        for A, ta in frontier:
            for B, tb in gens:
                C, tc = np.round(A @ B, 12), (ta + tb) % 2
                k = key(C, tc)
                if k not in elems:
                    elems[k] = (C, tc)
                    new.append((C, tc))
        frontier = new
        if len(elems) > 96:
            raise ValueError("group closure exceeded 96 elements")
    return [Op(np.round(R, 12) + 0.0, t) for R, t in elems.values()]


def mpg_from_symbol(symbol: str) -> list[Op]:
    toks = tokenize(symbol)
    dirs = _DIRS[crystal_system(toks)]
    if len(toks) > len(dirs):
        raise ValueError(f"too many positions in {symbol!r}")
    gens = []
    for (kind, n, prime, mprime), d in zip(toks, dirs):
        if kind == "rot":
            gens.append((_rot(d, n), prime))
            if mprime is not None:
                gens.append((-_rot(d, 2), mprime))          # mirror normal to d
        elif kind == "rotinv":
            gens.append((-_rot(d, n), prime))
        else:
            gens.append((-_rot(d, 2), prime))
    return _close(gens)
