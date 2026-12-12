"""Measurement notes on a synthetic CoF2-like structure (no MAGNDATA files needed)."""
import numpy as np
import pytest

from staggered_field.engine import mpg_from_database, uni_from_bns
from staggered_field.engine.invariants import piezomagnetic_components
from staggered_field.engine.symbols import mpg_from_symbol
from staggered_field.ingest.mcif import lattice_from_cell, read_mcif
from staggered_field.notes import build_notes, cart_to_crystal, render
from staggered_field.pipeline import analyze_file
from test_ingest import mcif_text


@pytest.fixture
def rutile(tmp_path):
    p = tmp_path / "rutile.mcif"
    p.write_text(mcif_text("136.499", 136, (4.70, 4.70, 3.18, 90, 90, 90),
                           [("Co1", "Co", (0, 0, 0)), ("F1", "F", (0.303, 0.303, 0))],
                           {"Co1": (0, 0, 2.6)}))
    return p


def test_piezomagnetic_counts():
    assert piezomagnetic_components(mpg_from_symbol("1")) == 18      # full 3 x 6 tensor
    assert piezomagnetic_components(mpg_from_database(uni_from_bns("136.499"))) == 2   # CoF2
    assert piezomagnetic_components(mpg_from_database(uni_from_bns("167.106"))) == 0   # Cr2O3 (PT)
    assert piezomagnetic_components(mpg_from_database(uni_from_bns("136.496"))) == 0   # paramagnet


def test_crystal_direction_of_cartesian_diagonal_in_tetragonal_cell():
    L = lattice_from_cell(4.70, 4.70, 3.18, 90, 90, 90)
    uvw, ang = cart_to_crystal(np.ones(3) / np.sqrt(3), L)
    assert uvw == (2, 2, 3) and ang < 0.5          # not [1 1 1]: c != a


def test_rutile_notes(rutile):
    ms = read_mcif(rutile)
    nt = build_notes(ms, analyze_file(rutile, with_polynomials=False), "test rutile")
    assert nt.n == 3 and len(nt.polys) == 1
    pa = nt.polys[0]
    assert np.allclose(pa.best_cart, np.ones(3) / np.sqrt(3), atol=1e-4)
    assert pa.n_equivalent_best == 4
    assert set(pa.zero_planes) == {(1, 0, 0), (0, 1, 0), (0, 0, 1)}
    rows = {r.uvw: r.rel for r in pa.table}
    assert rows[(0, 0, 1)] == 0 and rows[(1, 1, 0)] == 0 and rows[(1, 1, 1)] > 0.9
    assert nt.piezo == 2
    text = render(nt, "CoF2")
    for s in ("HxHyHz", "(1 0 0), (0 1 0), (0 0 1)", "Piezomagnetism is allowed", "Not specified yet"):
        assert s in text
