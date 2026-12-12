"""Altermagnet labels from the standard tools, for cross-checking our own
(staggered_field/altermagnet.py):

  * amcheck  -- Smolyanyuk, Mazin, Garcia-Gassull, Valenti (pip: amcheck).
                Works per Wyckoff orbit on the non-magnetic space group.
  * spinspg  -- Shinohara, Togo et al. (pip: spinspg). Finds the full spin
                space group; we read the label off its spin-flip operations.

Both are run on collinear structures, or on each collinear subsystem of a
non-collinear structure (other atoms present but non-magnetic).
Optional dependencies:  pip install -e ".[crosscheck]"
"""
from __future__ import annotations

import io
from contextlib import redirect_stdout

import numpy as np
import spglib

from .altermagnet import (ALTERMAGNET, CONVENTIONAL, MOMENT_TOL, UNCOMPENSATED, _axis_groups)
from .ingest.mcif import MagneticStructure

SYMPREC = 1e-2          # Angstrom; same crystal-symmetry tolerance as our checker
AMCHECK_TOL = 1e-3      # fractional-coordinate tolerance (amcheck's default)


def _setup(ms: MagneticStructure):
    pos, spec, mom = ms.full_cell()
    norms = np.linalg.norm(mom, axis=1)
    mag = norms > MOMENT_TOL
    groups = _axis_groups(mom, mag)
    return pos, spec, mom, norms, groups


def _species_numbers(spec, norms):
    keys = [(s, round(float(n), 2)) for s, n in zip(spec, norms)]
    ids = {k: i + 1 for i, k in enumerate(dict.fromkeys(keys))}
    return np.array([ids[k] for k in keys])


def amcheck_labels(ms: MagneticStructure) -> list[str]:
    """One label per collinear (sub)system, in the same order as our classifier."""
    import amcheck
    pos, spec, mom, norms, groups = _setup(ms)
    numbers = _species_numbers(spec, norms)
    ds = spglib.get_symmetry_dataset((ms.lattice, pos, numbers), symprec=SYMPREC)
    symops = [(R, t) for R, t in zip(ds.rotations, ds.translations)]
    labels = []
    for g in groups:
        axis = mom[g[0]] / norms[g[0]]
        spins = ["n"] * len(pos)
        for i in g:
            spins[i] = "u" if mom[i] @ axis > 0 else "d"
        try:
            with redirect_stdout(io.StringIO()):
                am = amcheck.is_altermagnet(symops, pos, ds.equivalent_atoms, list(spec), spins,
                                            tol=AMCHECK_TOL, silent=True)
            labels.append(ALTERMAGNET if am else CONVENTIONAL)
        except ValueError:            # an orbit with unequal up and down spins
            labels.append(UNCOMPENSATED)
        except RuntimeError as e:
            # amcheck's way of saying "no antiferromagnetic orbit to check"
            # ("Have you provided a non-magnetic/ferromagnetic material?")
            labels.append(UNCOMPENSATED if "description of magnetic atoms" in str(e)
                          else f"amcheck error: {e}".split("\n")[0])
    return labels


def spinspg_labels(ms: MagneticStructure) -> list[str]:
    """Label from spin space-group operations: a spin-flip operation maps the
    collinear axis u to -u; translation or inversion among them -> conventional."""
    from spinspg import get_spin_symmetry
    pos, spec, mom, norms, groups = _setup(ms)
    numbers = _species_numbers(spec, norms)
    labels = []
    for g in groups:
        axis = mom[g[0]] / norms[g[0]]
        # the up/down pattern along the axis (drops small spin-orbit canting), which is
        # what the non-relativistic altermagnet definition and the other two checks use
        sub = np.zeros_like(mom)
        sub[g] = np.outer(mom[g] @ axis, axis)
        label = None
        # same crystal-symmetry tolerance as the other two checks (0.01 A); the strict
        # level is only a fallback if spinspg errors at 0.01 A
        for symprec, mag_symprec in ((SYMPREC, 5e-2), (1e-3, 1e-2)):
            try:
                _, rots, _, spin_rots = get_spin_symmetry(ms.lattice, pos, numbers, sub,
                                                          symprec=symprec, mag_symprec=mag_symprec)
            except Exception as e:
                label = f"spinspg error: {str(e)[:60]}"
                continue
            flips = [R for R, S in zip(rots, spin_rots) if np.allclose(S @ axis, -axis, atol=1e-3)]
            if not flips:
                label = UNCOMPENSATED
                continue
            if any((R == np.eye(3)).all() or (R == -np.eye(3)).all() for R in flips):
                label = CONVENTIONAL
            else:
                label = ALTERMAGNET
            break
        labels.append(label)
    return labels
