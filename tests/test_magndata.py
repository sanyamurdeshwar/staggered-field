"""Pinned results on real MAGNDATA files. Skipped unless the database has been
extracted locally (its terms of use keep it out of this public repo):

    tar -xjf <magndata archive>.tar.bz2 -C data/      # creates data/mcifs/
"""
import os
from pathlib import Path

import pytest

from staggered_field.pipeline import analyze_file

MCIF_DIR = Path(os.environ.get("STAGGERED_MCIF_DIR",
                               Path(__file__).resolve().parent.parent / "data" / "mcifs"))
pytestmark = pytest.mark.skipif(not MCIF_DIR.is_dir(), reason=f"no MAGNDATA files in {MCIF_DIR}")

XYZ = ["H_x*H_y*H_z"]
EXPECTED = {
    # label: (order class, n_min, polynomials)    -- None = forbidden at all orders
    **{lab: ("two-domain", 3, XYZ) for lab in
       ["0.127", "0.740", "0.741", "0.742", "0.743", "0.744", "0.745", "0.746"]},  # garnets
    "0.178": ("two-domain", 3, XYZ),           # CoF2
    "0.15": ("two-domain", 3, XYZ),            # MnF2
    **{lab: ("two-domain", 3, XYZ) for lab in
       ["0.340", "0.339", "0.326", "0.954", "0.862"]},                              # AIAO pyrochlores
    "0.171": ("two-domain", None, []),         # DyScO3: PT
    "0.350": ("two-domain", None, []),         # TbAlO3: PT (consistent with its linear ME effect)
    "1.664": ("type IV", None, []),            # DyVO4
    "0.59": ("two-domain", None, []),          # Cr2O3: PT
    "0.110": ("multi-domain (6 domains)", None, []),  # Cr2O3, monoclinic model: PT
    "1.6": ("type IV", None, []),              # NiO
    "1.800": ("type IV", None, []),            # NiO
    "3.28": ("type IV", None, []),             # NiO, multi-k model
}


@pytest.mark.parametrize("label", sorted(EXPECTED))
def test_pinned_result(label):
    rec = analyze_file(MCIF_DIR / f"{label}.mcif")
    order, n, polys = EXPECTED[label]
    assert rec.error is None
    assert rec.symmetry_check == "agrees" and rec.same_point_group
    assert rec.order_class == order
    assert rec.n_min == n
    assert rec.polynomials == polys


AM3 = "non-collinear; subsystems: altermagnet, altermagnet, altermagnet"
NC4 = "non-collinear; subsystems: " + ", ".join(["not symmetry-compensated"] * 4)
AM_EXPECTED = {
    **{lab: AM3 for lab in ["0.127", "0.740", "0.741", "0.742", "0.743", "0.744", "0.745", "0.746"]},
    "0.178": "altermagnet", "0.15": "altermagnet",                      # CoF2, MnF2
    **{lab: NC4 for lab in ["0.340", "0.339", "0.326", "0.954", "0.862"]},  # AIAO: no compensated subsystems
    "0.171": "non-collinear; subsystems: conventional AFM, conventional AFM",
    "0.350": "non-collinear; subsystems: conventional AFM, conventional AFM",
    "1.664": "conventional AFM", "0.59": "conventional AFM", "0.110": "conventional AFM",
    "1.6": "conventional AFM", "1.800": "conventional AFM",
    "3.28": "non-collinear; subsystems: " + ", ".join(["conventional AFM"] * 4),
}


@pytest.mark.parametrize("label", sorted(AM_EXPECTED))
def test_altermagnet_label(label):
    """Independent spin-group label. DAG-type garnets: three altermagnetic subsystems
    (Sergey's decomposition); AIAO pyrochlores do not decompose that way."""
    rec = analyze_file(MCIF_DIR / f"{label}.mcif", with_polynomials=False)
    assert rec.altermagnet == AM_EXPECTED[label]
    assert rec.theorem_check in (None, "consistent")


# ---- review decisions and repaired files (data/magndata_review.yaml) ----
def test_excluded_file_is_marked():
    rec = analyze_file(MCIF_DIR / "0.1175.mcif", with_polynomials=False)
    assert rec.review.startswith("exclude") and rec.error


@pytest.mark.parametrize("label", ["2.45", "2.46"])
def test_type_iv_verdict_is_robust(label):
    """spglib finds a larger group than the file, but both are type IV."""
    rec = analyze_file(MCIF_DIR / f"{label}.mcif", with_polynomials=False)
    assert rec.review.startswith("accept") and rec.has_T


@pytest.mark.parametrize("label", ["1.858", "1.859", "2.19", "1.283", "0.100", "1.89"])
def test_previously_broken_files_now_agree(label):
    """Repaired tables, stray brackets, disorder merging, edge duplicates."""
    rec = analyze_file(MCIF_DIR / f"{label}.mcif", with_polynomials=False)
    assert rec.error is None
    assert rec.symmetry_check.startswith("agrees")


def test_dag_notes_match_history():
    """Strongest along [111], zero along [100] and [110] -- where the 1970s anomalies were and were not."""
    from staggered_field.ingest.mcif import read_mcif
    from staggered_field.notes import build_notes
    ms = read_mcif(MCIF_DIR / "0.127.mcif")
    nt = build_notes(ms, analyze_file(MCIF_DIR / "0.127.mcif", with_polynomials=False), "DAG")
    pa = nt.polys[0]
    rows = {r.uvw: r.rel for r in pa.table}
    assert pa.best_uvw == (1, 1, 1) and pa.n_equivalent_best == 4
    assert rows[(1, 0, 0)] == 0 and rows[(1, 1, 0)] == 0 and rows[(1, 1, 1)] == pytest.approx(1)
