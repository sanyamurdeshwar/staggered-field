"""Regression tests for the symmetry engine.

The group-level facts below were reproduced independently from spglib's
database of all 1651 magnetic space groups. TODO (milestone 1): add a
per-group comparison of n_min and the polynomial basis against the table of
Huang et al., arXiv:2608.20700 -- matching only the totals is not enough
(see test_wrong_actions_change_answers).
"""
from collections import Counter

import pytest
import sympy as sp

from staggered_field.engine import (analyze, fingerprint, has_PT, has_T, lowest_odd_degree,
                                    molien_coefficients, mpg_from_database, msg_type,
                                    reynolds_basis, uni_from_bns)
from staggered_field.engine.groups import N_MSG_TYPES
from staggered_field.engine.invariants import Hx, Hy, Hz

ODD = range(1, 12, 2)


@pytest.fixture(scope="module")
def all_msgs():
    return {uni: mpg_from_database(uni) for uni in range(1, N_MSG_TYPES + 1)}


@pytest.fixture(scope="module")
def mpgs(all_msgs):
    groups = {}
    for ops in all_msgs.values():
        groups.setdefault(fingerprint(ops), ops)
    return list(groups.values())


def test_no_go_theorem_on_every_msg(all_msgs):
    """Odd invariant exists <=> neither T nor PT in M; when it exists, n <= 9."""
    for uni, ops in all_msgs.items():
        n = lowest_odd_degree(molien_coefficients(ops))
        assert (n is not None) == (not has_T(ops) and not has_PT(ops)), uni
        assert n is None or n <= 9, uni
        if msg_type(uni) == 4:
            assert has_T(ops), uni


def test_D_form_equals_R_form_at_odd_degrees(mpgs):
    for ops in mpgs:
        a = molien_coefficients(ops, action="axial_odd")
        b = molien_coefficients(ops, action="polar_with_character")
        assert all(a[n] == b[n] for n in ODD)


def test_magnetic_point_group_counts(mpgs):
    assert len(mpgs) == 122
    n_of = [lowest_odd_degree(molien_coefficients(o)) for o in mpgs]
    assert sum(map(has_T, mpgs)) == 32
    assert sum(has_PT(o) and not has_T(o) for o in mpgs) == 21
    assert Counter(n for n in n_of if n) == {1: 31, 3: 27, 5: 4, 7: 4, 9: 3}


def test_degree_nine_only_for_unprimed_cubic(mpgs):
    nine = [o for o in mpgs if lowest_odd_degree(molien_coefficients(o)) == 9]
    assert sorted(len(o) for o in nine) == [24, 24, 48]   # 432, -43m, m-3m
    assert all(op.tau == 0 for o in nine for op in o)


def test_wrong_actions_change_answers(mpgs):
    """Totals can look right with the wrong action; individual groups do not."""
    n_ok = [lowest_odd_degree(molien_coefficients(o)) for o in mpgs]
    expected_wrong = {"polar": 64, "polar_odd": 64, "axial_even": 87}
    for action, n_bad in expected_wrong.items():
        got = [lowest_odd_degree(molien_coefficients(o, action=action)) for o in mpgs]
        assert sum(a != b for a, b in zip(got, n_ok)) == n_bad


def test_reynolds_rank_matches_molien(mpgs):
    """Two independent computations of the invariant count must agree."""
    for ops in mpgs:
        coeffs = molien_coefficients(ops)
        n = lowest_odd_degree(coeffs)
        if n is not None:
            assert len(reynolds_basis(ops, n)) == coeffs[n]


@pytest.mark.parametrize("bns, n, poly", [
    ("230.148", 3, Hx * Hy * Hz),   # DAG, A+ state
    ("136.499", 3, Hx * Hy * Hz),   # MnF2 / CoF2 / FeF2, L || c
    ("65.486", 1, Hx),              # MnF2 L || [110] (orthorhombic a = tetragonal [110])
    ("167.106", None, None),        # Cr2O3: PT
    ("15.90", None, None),          # NiO AFM-II: anti-translation
])
def test_table1(bns, n, poly):
    r = analyze(mpg_from_database(uni_from_bns(bns)))
    assert r.n_min == n
    if poly is not None:
        assert r.n_invariants == 1
        assert sp.simplify(r.basis[0] / poly).is_number
