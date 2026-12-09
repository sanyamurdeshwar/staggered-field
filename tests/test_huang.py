"""Row-by-row regression against Huang et al., arXiv:2608.20700, Table S1.

For each of the 105 rows: build the magnetic point group from its symbol in the
paper's Cartesian frame, then compare (1) the lowest odd degree, (2) the number
of independent polynomials, and (3) the polynomials themselves -- our basis and
theirs must span exactly the same space.
"""
import csv
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from staggered_field.engine import (fingerprint, has_PT, has_T, lowest_odd_degree,
                                    molien_coefficients, mpg_from_database)
from staggered_field.engine.groups import N_MSG_TYPES
from staggered_field.engine.invariants import (Hx, Hy, Hz, _monomials, cartesian_field_matrices,
                                               reynolds_basis_from_matrices)
from staggered_field.engine.symbols import mpg_from_symbol

TABLE = Path(__file__).parent / "data" / "huang2026_table_s1.csv"
B = {"Bx": Hx, "By": Hy, "Bz": Hz}


def rows():
    with open(TABLE) as f:
        lines = [ln for ln in f if not ln.startswith("#")]
    return list(csv.DictReader(lines))


ROWS = rows()


def span_rank(polys, n):
    monos = _monomials(n)
    if not polys:
        return 0, []
    M = sp.Matrix([[sp.Poly(sp.expand(p), Hx, Hy, Hz).coeff_monomial(m) for m in monos]
                   for p in polys])
    return M.rank(), M


def test_table_has_105_rows():
    assert len(ROWS) == 105


@pytest.mark.parametrize("row", ROWS, ids=[f"{r['symbol_used']}->{r['basis'] or 'PT'}" for r in ROWS])
def test_row_matches(row):
    ops = mpg_from_symbol(row["symbol_used"])
    assert not has_T(ops)
    coeffs = molien_coefficients(ops)
    n = lowest_odd_degree(coeffs)
    if row["n_min"] == "-":
        assert n is None and has_PT(ops)
        return
    assert n == int(row["n_min"])
    theirs = [sp.sympify(s.strip(), locals=B) for s in row["basis"].split(";")]
    assert coeffs[n] == len(theirs)
    ours = reynolds_basis_from_matrices(cartesian_field_matrices(ops, np.eye(3)), n)
    r_ours, M1 = span_rank(ours, n)
    r_theirs, M2 = span_rank(theirs, n)
    assert r_ours == r_theirs == len(theirs)
    assert M1.col_join(M2).rank() == r_ours            # same span


def test_table_covers_the_90_nongrey_point_groups():
    """The 105 rows are 90 distinct groups (up to orientation) = our 122 minus the 32 grey ones."""
    ours = {}
    for uni in range(1, N_MSG_TYPES + 1):
        ops = mpg_from_database(uni)
        ours.setdefault(fingerprint(ops), ops)
    nongrey = {fp for fp, ops in ours.items() if not has_T(ops)}
    theirs = {fingerprint(mpg_from_symbol(r["symbol_used"])) for r in ROWS}
    assert len(nongrey) == 90
    assert theirs == nongrey
