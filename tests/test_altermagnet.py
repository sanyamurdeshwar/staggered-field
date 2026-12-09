"""Altermagnet classification on synthetic structures (no MAGNDATA files needed)."""
import pytest

from staggered_field.altermagnet import ALTERMAGNET, CONVENTIONAL, UNCOMPENSATED, classify_altermagnet
from staggered_field.ingest.mcif import read_mcif
from staggered_field.pipeline import analyze_file
from test_ingest import mcif_text


def _write(tmp_path, name, text):
    p = tmp_path / f"{name}.mcif"
    p.write_text(text)
    return p


def test_rutile_is_altermagnet_and_consistent(tmp_path):
    p = _write(tmp_path, "rutile", mcif_text(
        "136.499", 136, (4.69, 4.69, 3.17, 90, 90, 90),
        [("Co1", "Co", (0, 0, 0)), ("F1", "F", (0.303, 0.303, 0))], {"Co1": (0, 0, 2.6)}))
    am = classify_altermagnet(read_mcif(p))
    assert am.collinear and am.label == ALTERMAGNET
    assert analyze_file(p).theorem_check == "consistent"


def test_translation_connected_sublattices_are_conventional(tmp_path):
    """Spins up at (0,0,0), down at (1/2,0,0): the flip is a pure translation."""
    p = _write(tmp_path, "chain", mcif_text(
        "1.3", 1, (4, 3, 3, 90, 90, 90), [("Fe1", "Fe", (0, 0, 0))], {"Fe1": (0, 0, 1)},
        ops=["x,y,z,+1"], centering=("x,y,z,+1", "x+1/2,y,z,-1"), k="[1/2 0 0]"))
    am = classify_altermagnet(read_mcif(p))
    assert am.label == CONVENTIONAL
    assert analyze_file(p).theorem_check == "consistent"


def test_ferromagnet_is_not_compensated(tmp_path):
    p = _write(tmp_path, "fm", mcif_text(
        "1.1", 1, (4, 3, 3, 90, 90, 90), [("Fe1", "Fe", (0, 0, 0))], {"Fe1": (0, 0, 1)}))
    assert classify_altermagnet(read_mcif(p)).label == UNCOMPENSATED
