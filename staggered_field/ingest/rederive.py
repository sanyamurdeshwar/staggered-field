"""Recompute the magnetic space group from positions + moments and diff it
against what the file states (an independent check on both the file and the reader)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import spglib

from ..engine.groups import fingerprint, unique_ops
from .mcif import MagneticStructure

SYMPREC = 1e-3      # positions are given to about 5 decimals
MAG_SYMPREC = 1e-2  # moments are given to about 2-3 decimals
# Some files round coordinates or moments coarsely. If the strict check
# disagrees, retry with looser tolerances and say which level was needed.
LADDER = [(SYMPREC, MAG_SYMPREC, "agrees"),
          (1e-2, 5e-2, "agrees at looser tolerance (0.01 A, 0.05 muB)"),
          (5e-2, 2e-1, "agrees only at coarse tolerance (0.05 A, 0.2 muB)")]


@dataclass
class Rederivation:
    ok: bool
    bns_spglib: str | None
    bns_file: str
    same_bns: bool
    same_mpg: bool
    only_magnetic_atoms: bool
    error: str | None = None
    level: str = "agrees"

    @property
    def summary(self) -> str:
        if self.error:
            return f"spglib failed: {self.error}"
        if self.same_bns:
            return self.level
        note = " (file lists only magnetic atoms)" if self.only_magnetic_atoms else ""
        extra = self.level if self.level != "agrees" else ""
        return f"MISMATCH: file {self.bns_file} vs spglib {self.bns_spglib}{note}{extra}"


def _once(ms, pos, numbers, mom, symprec, mag_symprec):
    ds = spglib.get_magnetic_symmetry_dataset(
        (ms.lattice, pos, numbers, mom), is_axial=True, symprec=symprec, mag_symprec=mag_symprec)
    t = spglib.get_magnetic_spacegroup_type(ds.uni_number)
    # a few files give the OG number (e.g. '26.1.168') in the BNS field
    same = ms.bns_number in (t.bns_number, t.og_number)
    same_mpg = fingerprint(unique_ops(ds.rotations, ds.time_reversals)) == fingerprint(ms.mpg())
    return t.bns_number, same, same_mpg


def file_ops_hold(ms: MagneticStructure, tol: float = 0.02, mtol: float = 0.02) -> bool:
    """Direct check: every operation stated in the file maps the rebuilt cell
    (positions, species and moments) onto itself within tol (A) / mtol (muB)."""
    pos, spec, mom = ms.full_cell()
    for op in ms.ops:
        new = (pos @ op.W.T + op.t) % 1.0
        newm = op.theta * round(np.linalg.det(op.W)) * (mom @ ms.w_cartesian(op.W).T)
        for x, m, s in zip(new, newm, spec):
            d = (pos - x + 0.5) % 1.0 - 0.5
            r = np.linalg.norm(d @ ms.lattice, axis=1)
            k = int(r.argmin())
            if r[k] > tol or spec[k] != s or np.linalg.norm(mom[k] - m) > mtol:
                return False
    return True


def rederive(ms: MagneticStructure) -> Rederivation:
    """Strict check first; looser levels only if the strict one disagrees or fails."""
    pos, spec, mom = ms.full_cell()
    species = {s: i + 1 for i, s in enumerate(dict.fromkeys(spec))}
    numbers = [species[s] for s in spec]
    only_mag = bool(np.all(np.linalg.norm(mom, axis=1) > 1e-6))
    first, err = None, None
    for symprec, mag_symprec, level in LADDER:
        try:
            bns, same, same_mpg = _once(ms, pos, numbers, mom, symprec, mag_symprec)
        except Exception as e:  # spglib.error.SpglibError and friends
            err = err or str(e)
            continue
        if first is None:
            first = (bns, same_mpg)
        if same:
            return Rederivation(True, bns, ms.bns_number, True, same_mpg, only_mag, level=level)
    holds = file_ops_hold(ms)
    note = ("; the file's operations hold on the rebuilt cell" if holds
            else "; the file's operations do NOT all hold on the rebuilt cell")
    if first is None:
        return Rederivation(False, None, ms.bns_number, False, False, only_mag, err + note)
    r = Rederivation(True, first[0], ms.bns_number, False, first[1], only_mag)
    r.level = note
    return r
