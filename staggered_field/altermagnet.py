"""Independent altermagnet classification (non-relativistic spin-group test).

Uses only the crystal structure (positions and species, moments ignored) and the
signs of the moments along their common axis -- never the magnetic space group.
It is therefore an independent check on the field-coupling result.

Collinear structure:
  * a crystal operation that sends every magnetic site to a site with the opposite
    spin is a "spin-flip" operation;
  * no spin-flip operation          -> not symmetry-compensated (ferro/ferrimagnet)
  * some spin-flip operation is a pure translation (W = I) or an inversion (W = -I)
                                    -> conventional antiferromagnet
  * otherwise                       -> altermagnet
Non-collinear structure: split the magnetic sites by moment axis into collinear
subsystems (the other atoms stay in the crystal, unpolarised) and classify each.

For collinear, symmetry-compensated structures the proposal's theorem says:
altermagnet <=> an odd field coupling exists (no T, no PT in the magnetic point group).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import spglib
from scipy.spatial import cKDTree

from .ingest.mcif import MagneticStructure

MOMENT_TOL = 1e-3     # Bohr magnetons: below this a site is non-magnetic
AXIS_TOL = 1e-2       # |sin(angle)| below this counts as collinear
POS_TOL = 1e-2       # Angstrom, crystal-symmetry tolerance (some MAGNDATA files round coarsely)

ALTERMAGNET = "altermagnet"
CONVENTIONAL = "conventional AFM"
UNCOMPENSATED = "not symmetry-compensated"


@dataclass
class AMResult:
    label: str                       # altermagnet / conventional AFM / not symmetry-compensated / non-collinear
    collinear: bool
    subsystems: list[str] = field(default_factory=list)   # non-collinear only
    skipped_ops: int = 0             # crystal operations whose site mapping failed (tolerance)

    @property
    def uncertain(self) -> bool:
        """True if some symmetry operations could not be matched to sites; the
        label could then miss a spin-flip operation. Never silently ignored."""
        return self.skipped_ops > 0

    @property
    def summary(self) -> str:
        base = self.label if self.collinear else "non-collinear; subsystems: " + ", ".join(self.subsystems)
        return base + (f" (uncertain: {self.skipped_ops} symmetry operations unmatched)"
                       if self.uncertain else "")


def _permutations(lattice, pos, types, symprec=POS_TOL, match_tol=0.05):
    """For each operation of the non-magnetic crystal: (W, site permutation).
    Each image is matched to its nearest atom of the same type (Cartesian distance
    below match_tol A), and the result must be a permutation. A periodic k-d tree
    keeps this fast for large magnetic cells. Returns (list of (W, perm), number of
    operations that could not be matched) -- unmatched ones are reported, not hidden."""
    sym = spglib.get_symmetry((lattice, pos, types), symprec=symprec)
    types = np.asarray(types)
    frac = np.mod(pos, 1.0)
    frac[frac >= 1.0] -= 1.0
    tree = cKDTree(frac, boxsize=1.0)
    k = min(8, len(pos))
    out, skipped = [], 0
    for W, t in zip(sym["rotations"], sym["translations"]):
        new = np.mod(frac @ W.T + t, 1.0)
        new[new >= 1.0] -= 1.0
        _, idx = tree.query(new, k=k)
        idx = idx.reshape(len(pos), k)
        d = (new[:, None, :] - frac[idx] + 0.5) % 1.0 - 0.5
        dist = np.linalg.norm(d @ lattice, axis=2)
        dist[types[idx] != types[:, None]] = np.inf
        best = dist.argmin(axis=1)
        perm = idx[np.arange(len(pos)), best]
        ok = dist[np.arange(len(pos)), best] < match_tol
        if not ok.all() or len(set(perm.tolist())) != len(pos):
            skipped += 1                          # counted and reported, never silent
            continue
        out.append((W, perm))
    return out, skipped


def _classify_collinear(perms, sites: np.ndarray, signs: np.ndarray) -> str:
    """sites: indices of the magnetic sites in this (sub)system; signs: +-1 per site index."""
    flips = []
    in_sys = np.zeros(len(signs), bool)
    in_sys[sites] = True
    for W, perm in perms:
        img = perm[sites]
        if not in_sys[img].all():
            continue
        rel = signs[img] * signs[sites]
        if np.all(rel == -1):
            flips.append(W)
    if not flips:
        return UNCOMPENSATED
    if any((W == np.eye(3)).all() or (W == -np.eye(3)).all() for W in flips):
        return CONVENTIONAL
    return ALTERMAGNET


def _axis_groups(m: np.ndarray, mag: np.ndarray) -> list[np.ndarray]:
    """Group magnetic sites whose moments are parallel or antiparallel."""
    unit = np.zeros_like(m)
    unit[mag] = m[mag] / np.linalg.norm(m[mag], axis=1)[:, None]
    groups, left = [], list(np.flatnonzero(mag))
    while left:
        i = left[0]
        same = [j for j in left if np.linalg.norm(np.cross(unit[i], unit[j])) < AXIS_TOL]
        groups.append(np.array(same))
        left = [j for j in left if j not in same]
    return groups


def classify_altermagnet(ms: MagneticStructure) -> AMResult:
    pos, spec, mom = ms.full_cell()
    norms = np.linalg.norm(mom, axis=1)
    mag = norms > MOMENT_TOL
    # crystal symmetry: same species and same moment size count as the same atom type
    keys = [(s, round(float(n), 2)) for s, n in zip(spec, norms)]
    ids = {k: i + 1 for i, k in enumerate(dict.fromkeys(keys))}
    try:
        perms, skipped = _permutations(ms.lattice, pos, [ids[k] for k in keys], symprec=POS_TOL)
    except Exception as e:  # spglib.error.SpglibError
        return AMResult(f"unclassified (spglib: {e})", collinear=False)

    groups = _axis_groups(mom, mag)
    signs = np.zeros(len(pos), int)
    for g in groups:
        axis = mom[g[0]] / norms[g[0]]
        signs[g] = np.sign(mom[g] @ axis).astype(int)

    if len(groups) <= 1:
        sites = groups[0] if groups else np.array([], int)
        label = _classify_collinear(perms, sites, signs) if len(sites) else UNCOMPENSATED
        return AMResult(label, collinear=True, skipped_ops=skipped)
    return AMResult("non-collinear", collinear=False,
                    subsystems=[_classify_collinear(perms, g, signs) for g in groups],
                    skipped_ops=skipped)
