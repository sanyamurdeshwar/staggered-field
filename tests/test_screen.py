"""Tests for the database screen (staggered_field/screen.py and scripts/screen.py).

The synthetic tests build structures from spglib's tables and run everywhere.
The pinned tests on real MAGNDATA files skip when data/mcifs/ is not present.
"""
import json
import os
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest

from staggered_field.screen import (STAGES, canonical_formula, cell_counts, formula_counts,
                                    funnel, group_compounds, ising_tag, screen_one)
from test_ingest import mcif_text

ROOT = Path(__file__).resolve().parent.parent
MCIF_DIR = Path(os.environ.get("STAGGERED_MCIF_DIR", ROOT / "data" / "mcifs"))
needs_magndata = pytest.mark.skipif(not MCIF_DIR.is_dir(), reason=f"no MAGNDATA files in {MCIF_DIR}")


# ------------------------------------------------------------------ formulas
@pytest.mark.parametrize("text, expected", [
    ("Dy3 Al5 O12", "Al5Dy3O12"),
    ("Mn F2", "MnF2"),
    ("Co1 F2", "CoF2"),
    ("K Fe3 (O H)6 (S O4)2", "Fe3KS2H6O14"),         # brackets with multipliers
    ("Ca (Fe (C N)2)2", "CaFe2C4N4"),                  # nested brackets
    ("Cu0.5 Fe0.5 O2 Li", "CuFeLi2O4"),                # fractional occupancies reduce to integers
    ("Fe2 O3", "Fe2O3"),
])
def test_canonical_formula(text, expected):
    assert canonical_formula(formula_counts(text)) == expected


def test_formula_from_cell_with_mixed_sites():
    counts = cell_counts(["Fe", "Fe", "O", "O", "O", "Cu0.5+Fe0.5"])
    assert counts == {"Fe": Fraction(5, 2), "O": 3, "Cu": Fraction(1, 2)}
    assert canonical_formula(counts) == "CuFe5O6"


def test_formula_counts_tolerates_unbalanced_brackets():
    assert formula_counts("Fe2 (O H") == {"Fe": 2, "O": 1, "H": 1}


# ------------------------------------------------------------------ Ising heuristic
def test_ising_tag_ranks():
    assert ising_tag([("Dy", 3)])[0] == 0
    assert ising_tag([("Co", 2)])[0] == 1
    assert ising_tag([("Co", None)])[0] == 1
    assert ising_tag([("Ni", 2)])[0] == 2
    assert ising_tag([("Mn", 2)])[0] == 3
    assert ising_tag([("Gd", None)])[0] == 3
    assert ising_tag([])[0] == 4
    rank, text = ising_tag([("Mn", 3), ("Yb", 3)])     # best ion decides the rank, all are listed
    assert rank == 0 and "Yb3+" in text and "Mn3+" in text


# ------------------------------------------------------------------ stages on synthetic files
def _write(tmp_path, name, text):
    p = tmp_path / f"{name}.mcif"
    p.write_text(text)
    return p


RUTILE = ("136.499", 136, (4.69, 4.69, 3.17, 90, 90, 90),
          [("Co1", "Co", (0, 0, 0)), ("F1", "F", (0.303, 0.303, 0))], {"Co1": (0, 0, 2.6)})
# Generic triclinic cell and positions, so the stated groups (P1, P_S1) are the true ones and
# the files pass the symmetry re-check.
_CELL = (4.1, 3.3, 3.7, 87, 95, 101)
_SITES = [("Fe1", "Fe", (0.0, 0.0, 0.0)), ("Fe2", "Fe", (0.13, 0.37, 0.21)), ("O1", "O", (0.61, 0.17, 0.43))]
_MOM = {"Fe1": (0.3, 0.5, 1.1), "Fe2": (0.3, 0.5, 1.1)}
CHAIN = dict(args=("1.3", 1, _CELL, _SITES, _MOM),          # doubled along a by an anti-translation
             kw=dict(ops=["x,y,z,+1"], centering=("x,y,z,+1", "x+1/2,y,z,-1"), k="[1/2 0 0]"))
FERRO = ("1.1", 1, _CELL, _SITES, _MOM)


def test_rutile_passes_every_stage(tmp_path):
    r = screen_one(str(_write(tmp_path, "rutile", mcif_text(*RUTILE))))
    assert r["dropped_at"] is None, r["reason"]
    assert r["formula"] == "CoF2" and r["n_min"] == 3 and not r["doped"]
    assert r["altermagnet"].startswith("altermagnet")
    assert r["ions"] == [("Co", None)] and r["ising_rank"] == 1
    assert r["net_moment"] == pytest.approx(0, abs=1e-9)


def test_anti_translation_drops_at_allowed(tmp_path):
    r = screen_one(str(_write(tmp_path, "chain", mcif_text(*CHAIN["args"], **CHAIN["kw"]))))
    assert r["symmetry_check"].startswith("agrees")
    assert r["dropped_at"] == "allowed" and r["reason"] == "anti-translation (T)"


def test_ferromagnet_drops_at_compensated(tmp_path):
    r = screen_one(str(_write(tmp_path, "fm", mcif_text(*FERRO))))
    assert r["symmetry_check"].startswith("agrees") and r["order_class"] == "two-domain"
    assert r["dropped_at"] == "compensated" and r["reason"].startswith("collinear")
    assert r["net_moment"] == pytest.approx(1)
    assert r["formula"] == "Fe2O"


def test_wrong_stated_symmetry_drops_at_symmetry(tmp_path):
    """One Fe per orthorhombic cell has far more symmetry than the P1 the file claims."""
    text = mcif_text("1.1", 1, (4, 3, 3, 90, 90, 90), [("Fe1", "Fe", (0, 0, 0))], {"Fe1": (0, 0, 1)})
    r = screen_one(str(_write(tmp_path, "wrong", text)))
    assert r["dropped_at"] == "symmetry"


def test_incommensurate_file_is_skipped(tmp_path):
    text = mcif_text(*RUTILE) + "loop_\n_space_group_symop_magn_ssg_operation.id\n" \
                                "_space_group_symop_magn_ssg_operation.algebraic\n1 x1,x2,x3,x4,+1\n"
    r = screen_one(str(_write(tmp_path, "inc", text)))
    assert r["dropped_at"] == "readable" and r["reason"].startswith("incommensurate")


# ------------------------------------------------------------------ bookkeeping
def _row(label, formula, dropped=None, reason="", n=3, rank=0, doped=False):
    return dict(label=label, formula=formula, dropped_at=dropped, reason=reason, n_min=n, T_N=1.0,
                ising_rank=rank, ising=f"rank {rank}", altermagnet="altermagnet", crosscheck="agree",
                doped=doped, polynomials=[], bns="1.1")


def test_funnel_counts_are_cumulative():
    rows = [_row("0.1", "A"), _row("0.2", "B", "allowed", "PT symmetry"),
            _row("0.3", "C", "allowed", "anti-translation (T)"), _row("0.4", "D", "readable", "bad")]
    f = funnel(rows)
    assert [st for st, _, _ in f] == STAGES
    assert [alive for _, alive, _ in f] == [3, 3, 1, 1, 1]
    assert f[2][2] == Counter({"PT symmetry": 1, "anti-translation (T)": 1})


def test_group_compounds_ranking():
    rows = [_row("0.1", "W1", n=1, rank=0),            # weak ferromagnet: last section
            _row("0.2", "Doped", rank=0, doped=True),  # doped after pure
            _row("0.3", "Iso", rank=3),
            _row("0.4", "Ising", rank=0),
            _row("0.5", "Ising", rank=2, n=5),          # second structure of the same compound
            _row("0.6", "Gone", "allowed", "PT symmetry")]
    g = group_compounds(rows, {"Ising": "MyDB"})
    assert [x["formula"] for x in g] == ["Ising", "Iso", "Doped", "W1"]
    ising = g[0]
    assert ising["labels"] == ["0.4", "0.5"] and ising["n_min"] == 3 and ising["in_db"] == "MyDB"


def test_compound_with_a_degree_3_phase_counts_as_degree_3():
    """DyFeO3-like: the high-T phase is a weak ferromagnet (n = 1), the low-T phase n = 3."""
    rows = [_row("0.1", "Ortho", n=1), _row("0.2", "Ortho", n=3)]
    g = group_compounds(rows)
    assert len(g) == 1 and g[0]["n_min"] == 3 and g[0]["labels"] == ["0.2", "0.1"]


def test_screen_script_end_to_end(tmp_path):
    mdir = tmp_path / "mcifs"
    mdir.mkdir()
    _write(mdir, "9.1", mcif_text(*RUTILE))
    _write(mdir, "9.2", mcif_text(*CHAIN["args"], **CHAIN["kw"]))
    _write(mdir, "9.3", mcif_text(*FERRO))
    out = tmp_path / "out"
    res = subprocess.run([sys.executable, str(ROOT / "scripts" / "screen.py"), "--mcif-dir", str(mdir),
                          "--jobs", "1", "--notes", "--out", str(out)],
                         capture_output=True, text=True, cwd=ROOT)
    assert res.returncode == 0, res.stderr
    rows = {r["label"]: r for r in json.loads((out / "screen.json").read_text())}
    assert rows["9.1"]["dropped_at"] is None and rows["9.1"]["polynomials"] == ["H_x*H_y*H_z"]
    assert rows["9.2"]["dropped_at"] == "allowed" and rows["9.3"]["dropped_at"] == "compensated"
    longlist = (out / "longlist.md").read_text()
    assert "| 1 | CoF2 | 9.1 |" in longlist and "In our DB" in longlist
    assert (out / "notes" / "CoF2_9.1.md").is_file()
    assert "1 structures pass every stage, from 1 compounds" in (out / "funnel.md").read_text()


# ------------------------------------------------------------------ pinned on real MAGNDATA files
@needs_magndata
@pytest.mark.parametrize("label, formula", [("0.127", "Al5Dy3O12"), ("0.178", "CoF2"), ("0.15", "MnF2"),
                                            ("0.740", "Dy3Ga5O12"), ("0.340", "Nd2Zr2O7")])
def test_known_candidates_survive(label, formula):
    r = screen_one(str(MCIF_DIR / f"{label}.mcif"))
    assert r["dropped_at"] is None, r["reason"]
    assert r["formula"] == formula and r["n_min"] == 3


@needs_magndata
@pytest.mark.parametrize("label, stage, reason", [
    ("0.59", "allowed", "PT symmetry"),             # Cr2O3
    ("0.171", "allowed", "PT symmetry"),            # DyScO3
    ("1.6", "allowed", "anti-translation (T)"),     # NiO
    ("1.664", "allowed", "anti-translation (T)"),   # DyVO4
    ("0.1175", "readable", "excluded after review"),
])
def test_known_non_candidates_drop(label, stage, reason):
    r = screen_one(str(MCIF_DIR / f"{label}.mcif"))
    assert (r["dropped_at"], r["reason"]) == (stage, reason)
