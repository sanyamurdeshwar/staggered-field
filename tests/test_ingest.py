"""Tests for the .mcif reader, the symmetry re-check and the domain classification.

Synthetic files are generated here from spglib's own group tables (no MAGNDATA
content), so these tests run everywhere, including GitHub Actions.
Tests on real MAGNDATA files live in test_magndata.py and skip when the
database is not present locally.
"""
from fractions import Fraction

import numpy as np
import pytest
import spglib

from staggered_field.engine import has_T, uni_from_bns
from staggered_field.ingest.cif import parse_cif_text
from staggered_field.ingest.classify import classify
from staggered_field.ingest.mcif import lattice_from_cell, parse_symop, read_mcif
from staggered_field.ingest.rederive import rederive
from staggered_field.pipeline import analyze_file


# ----------------------------------------------------------- helpers
def fmt_op(W, t, theta) -> str:
    rows = []
    for i in range(3):
        s = ""
        for j, v in enumerate("xyz"):
            c = int(W[i][j])
            if c:
                s += ("+" if c > 0 else "-") + ("" if abs(c) == 1 else str(abs(c))) + v
        f = Fraction(float(t[i]) % 1.0).limit_denominator(12)
        if f:
            s += f"+{f}"
        rows.append(s.lstrip("+"))
    return ",".join(rows) + (",+1" if theta == 1 else ",-1")


def mcif_text(bns, parent_it, cell, sites, moments, centering=("x,y,z,+1",), ops=None, k="[0 0 0]"):
    if ops is None:
        d = spglib.get_magnetic_symmetry_from_database(uni_from_bns(bns))
        ops = [fmt_op(W, t, 1 if not tr else -1)
               for W, t, tr in zip(d["rotations"], d["translations"], d["time_reversals"])]
    lines = ["data_test", f"_space_group_magn.number_BNS {bns}",
             f"_parent_space_group.IT_number {parent_it}",
             "loop_", "_parent_propagation_vector.id", "_parent_propagation_vector.kxkykz",
             f"k1 {k}"]
    for name, v in zip(["a", "b", "c", "alpha", "beta", "gamma"], cell):
        key = f"_cell_length_{name}" if len(name) == 1 else f"_cell_angle_{name}"
        lines.append(f"{key} {v}")
    lines += ["loop_", "_space_group_symop_magn_operation.id", "_space_group_symop_magn_operation.xyz"]
    lines += [f"{i + 1} {s}" for i, s in enumerate(ops)]
    lines += ["loop_", "_space_group_symop_magn_centering.id", "_space_group_symop_magn_centering.xyz"]
    lines += [f"{i + 1} {s}" for i, s in enumerate(centering)]
    lines += ["loop_", "_atom_site_label", "_atom_site_type_symbol",
              "_atom_site_fract_x", "_atom_site_fract_y", "_atom_site_fract_z"]
    lines += [f"{lab} {typ} {x} {y} {z}" for lab, typ, (x, y, z) in sites]
    lines += ["loop_", "_atom_site_moment.label", "_atom_site_moment.crystalaxis_x",
              "_atom_site_moment.crystalaxis_y", "_atom_site_moment.crystalaxis_z"]
    lines += [f"{lab} {mx} {my} {mz}" for lab, (mx, my, mz) in moments.items()]
    return "\n".join(lines) + "\n"


@pytest.fixture
def rutile(tmp_path):
    """CoF2-like structure in P4_2'/mnm' built from spglib's tables."""
    p = tmp_path / "rutile.mcif"
    p.write_text(mcif_text("136.499", 136, (4.69, 4.69, 3.17, 90, 90, 90),
                           [("Co1", "Co", (0, 0, 0)), ("F1", "F", (0.303, 0.303, 0))],
                           {"Co1": (0, 0, 2.6)}))
    return p


# ----------------------------------------------------------- symop parsing
@pytest.mark.parametrize("s, W, t, theta", [
    ("x+1/2,-y+1/2,-z+1/2,-1", [[1, 0, 0], [0, -1, 0], [0, 0, -1]], [.5, .5, .5], -1),
    ("-x+y,y,-z+1/2,+1", [[-1, 1, 0], [0, 1, 0], [0, 0, -1]], [0, 0, .5], 1),
    ("x-y,x,z+1/6,+1", [[1, -1, 0], [1, 0, 0], [0, 0, 1]], [0, 0, 1 / 6], 1),
    ("x+0.5, y, z, -1", [[1, 0, 0], [0, 1, 0], [0, 0, 1]], [.5, 0, 0], -1),
])
def test_parse_symop(s, W, t, theta):
    op = parse_symop(s)
    assert (op.W == np.array(W)).all() and np.allclose(op.t, t) and op.theta == theta


# ----------------------------------------------------------- tolerant CIF
def test_tolerant_reader_repairs_and_records():
    text = "\n".join([
        "data_x",
        "_name_curly 'P 2_1/n’",                  # curly closing quote
        "_author \"R. Hoppner",                         # unterminated quote
        "_details",
        ";",
        "free text that is never closed",
        "",
        "_cell_length_a −0.5(3)",                 # unicode minus
        "_dup 1",
        "_dup 2",
        "loop_", "_k.id", "_k.kxkykz", "k1 [1/2 -1/2 1/2]]",   # doubled bracket
    ])
    b = parse_cif_text(text)
    assert b.get("_name_curly") == "P 2_1/n"
    assert b.get("_cell_length_a") == "−0.5(3)"
    assert b.get("_dup") == "1"
    assert b.column("_k_kxkykz") == ["[1/2 -1/2 1/2]"]
    kinds = " ".join(b.warnings)
    for expected in ("unterminated", "text field", "duplicate", "extra ']'"):
        assert expected in kinds


def test_tag_spellings_coincide():
    b = parse_cif_text("data_x\nloop_\n_space_group_symop.magn_operation_xyz\nx,y,z,+1\n")
    assert b.column("_space_group_symop_magn_operation.xyz") == ["x,y,z,+1"]


# ----------------------------------------------------------- geometry
def test_hexagonal_moment_components_are_along_unit_cell_vectors(tmp_path):
    p = tmp_path / "hex.mcif"
    p.write_text(mcif_text("1.1", 1, (5, 5, 7, 90, 90, 120),
                           [("Fe1", "Fe", (0, 0, 0))], {"Fe1": (0, 1, 0)}))
    ms = read_mcif(p)
    assert np.allclose(ms.sites[0].moment, [-0.5, np.sqrt(3) / 2, 0])


def test_lattice_from_cell_lengths_and_angles():
    L = lattice_from_cell(3, 4, 5, 80, 95, 110)
    a, b, c = L
    ang = lambda u, v: np.degrees(np.arccos(u @ v / np.linalg.norm(u) / np.linalg.norm(v)))
    assert np.allclose(np.linalg.norm(L, axis=1), [3, 4, 5])
    assert np.allclose([ang(b, c), ang(a, c), ang(a, b)], [80, 95, 110])


# ----------------------------------------------------------- end to end
def test_rutile_roundtrip(rutile):
    ms = read_mcif(rutile)
    pos, spec, mom = ms.full_cell()
    assert spec.count("Co") == 2 and np.allclose(mom.sum(axis=0), 0)   # compensated
    assert rederive(ms).same_bns
    assert classify(ms).kind == "two-domain"
    rec = analyze_file(rutile)
    assert rec.n_min == 3 and rec.polynomials == ["H_x*H_y*H_z"]


def test_anticentring_alone_makes_type_iv(tmp_path):
    """The time-reversed translation lives only in the centring loop (as in NiO)."""
    p = tmp_path / "chain.mcif"
    p.write_text(mcif_text("1.3", 1, (4, 3, 3, 90, 90, 90), [("Fe1", "Fe", (0, 0, 0))],
                           {"Fe1": (0, 0, 1)}, ops=["x,y,z,+1"],
                           centering=("x,y,z,+1", "x+1/2,y,z,-1"), k="[1/2 0 0]"))
    ms = read_mcif(p)
    assert has_T(ms.mpg())
    assert classify(ms).kind == "type IV"
    assert analyze_file(p).verdict.startswith("forbidden at all orders: anti-translation")


def test_disordered_site_is_merged_not_dropped(tmp_path):
    """Partially occupied atoms sharing a site become one mixed atom; nothing is dropped
    (dropping the magnetic one used to erase all moments in files like 1.283)."""
    text = mcif_text("136.499", 136, (4.69, 4.69, 3.17, 90, 90, 90),
                     [("Co1", "Co", (0, 0, 0)), ("F1", "F", (0.303, 0.303, 0))], {"Co1": (0, 0, 2.6)})
    text = text.replace("_atom_site_fract_z\n", "_atom_site_fract_z\n_atom_site_occupancy\n")
    text = text.replace("Co1 Co 0 0 0", "Co1 Co 0 0 0 0.5\nMg1 Mg 0 0 0 0.5")
    text = text.replace("F1 F 0.303 0.303 0", "F1 F 0.303 0.303 0 1")
    p = tmp_path / "disorder.mcif"
    p.write_text(text)
    ms = read_mcif(p)
    pos, spec, mom = ms.full_cell()
    assert spec.count("Co0.5+Mg0.5") == 2
    assert np.allclose(np.abs(mom[[i for i, s in enumerate(spec) if s.startswith("Co")]][:, 2]), 2.6)
    assert any("merged as Co0.5+Mg0.5" in w for w in ms.warnings)
    assert rederive(ms).same_bns


def test_duplicates_across_the_cell_edge_are_merged(tmp_path):
    """An atom at x = 0.99999 and its copy at 0.00001 are the same atom."""
    p = tmp_path / "edge.mcif"
    p.write_text(mcif_text("1.1", 1, (10, 10, 10, 90, 90, 90),
                           [("Fe1", "Fe", (0.99999, 0.5, 0.5)), ("Fe2", "Fe", (0.00001, 0.5, 0.5))],
                           {"Fe1": (0, 0, 1), "Fe2": (0, 0, 1)}))
    pos, spec, mom = read_mcif(p).full_cell()
    assert len(pos) == 1


def test_row_with_missing_trailing_value_is_padded():
    text = "\n".join(["data_x", "loop_", "_atom_site_label", "_atom_site_type_symbol",
                      "_atom_site_fract_x", "_atom_site_occupancy",
                      "Dy1 Dy 0.1 1", "Ga1 Ga 0.2", "Ga2 Ga 0.3", "O1 O 0.4 1"])
    b = parse_cif_text(text)
    assert b.column("_atom_site_label") == ["Dy1", "Ga1", "Ga2", "O1"]
    assert b.column("_atom_site_occupancy") == ["1", "?", "?", "1"]
    assert any("padded" in w for w in b.warnings)


def test_stray_bracket_in_k_vector():
    b = parse_cif_text("data_x\nloop_\n_k.id\n_k.kxkykz\nk1 [0 0 0]\nk2 [1/2 [1/2 1/2] ]\n")
    assert b.column("_k_kxkykz") == ["[0 0 0]", "[1/2 [1/2 1/2]"]
