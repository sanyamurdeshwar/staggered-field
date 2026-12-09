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


@dataclass
class Rederivation:
    ok: bool
    bns_spglib: str | None
    bns_file: str
    same_bns: bool
    same_mpg: bool
    only_magnetic_atoms: bool
    error: str | None = None

    @property
    def summary(self) -> str:
        if self.error:
            return f"spglib failed: {self.error}"
        if self.same_bns:
            return "agrees"
        note = " (file lists only magnetic atoms)" if self.only_magnetic_atoms else ""
        return f"MISMATCH: file {self.bns_file} vs spglib {self.bns_spglib}{note}"


def rederive(ms: MagneticStructure, symprec: float = SYMPREC,
             mag_symprec: float = MAG_SYMPREC) -> Rederivation:
    pos, spec, mom = ms.full_cell()
    species = {s: i + 1 for i, s in enumerate(dict.fromkeys(spec))}
    only_mag = bool(np.all(np.linalg.norm(mom, axis=1) > 1e-6))
    try:
        ds = spglib.get_magnetic_symmetry_dataset(
            (ms.lattice, pos, [species[s] for s in spec], mom),
            is_axial=True, symprec=symprec, mag_symprec=mag_symprec)
    except Exception as e:  # spglib.error.SpglibError and friends
        return Rederivation(False, None, ms.bns_number, False, False, only_mag, str(e))
    t = spglib.get_magnetic_spacegroup_type(ds.uni_number)
    bns = t.bns_number
    mpg_spglib = unique_ops(ds.rotations, ds.time_reversals)
    # a few files give the OG number (e.g. '26.1.168') in the BNS field
    same = ms.bns_number in (t.bns_number, t.og_number)
    return Rederivation(
        ok=True, bns_spglib=bns, bns_file=ms.bns_number, same_bns=same,
        same_mpg=(fingerprint(mpg_spglib) == fingerprint(ms.mpg())),
        only_magnetic_atoms=only_mag)
