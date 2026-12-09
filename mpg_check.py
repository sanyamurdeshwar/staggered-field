"""
Independent check of the symmetry core of the proposal (Eqs. 2, 4, 5 and the
"absence at all orders" theorem), built directly on spglib's magnetic
space-group database (1651 BNS/OG types).

Conventions
-----------
* Every operation g = (W, tau): W is the 3x3 integer point part in the lattice
  basis of the standard setting, tau = 1 if the operation carries time reversal.
* H is an axial, time-odd 3-vector, so g acts on it with the 3x3 matrix
      D(g) = (-1)^tau * det(W) * W .
  det(I - t D) is a similarity invariant, so Molien counts computed in the
  lattice basis equal those in any Cartesian frame. Polynomials are basis
  dependent and are reported in the conventional-cell axes (Cartesian for
  cubic / tetragonal / orthorhombic cells).
* Equivalent R-form: for odd degree n,  P(D H) = P(H)  <=>  P(W H) = chi(g) P(H)
  with the one-dimensional character chi(g) = (-1)^tau det(W).
"""
from collections import Counter, defaultdict
from fractions import Fraction
import itertools
import numpy as np
import spglib
import sympy as sp

NMAX = 11
I3 = np.eye(3, dtype=int)


def series_inverse_charpoly(D, nmax=NMAX):
    """Coefficients c_n of 1/det(I - tD) = sum_n t^n tr Sym^n(D), exact integers."""
    a1 = int(round(np.trace(D)))
    a2 = int(round((np.trace(D) ** 2 - np.trace(D @ D)) / 2))
    a3 = int(round(np.linalg.det(D)))
    c = [1]
    for n in range(1, nmax + 1):
        v = a1 * c[n - 1]
        if n >= 2:
            v -= a2 * c[n - 2]
        if n >= 3:
            v += a3 * c[n - 3]
        c.append(v)
    return c


def mpg_ops(uni):
    """Magnetic point group of an MSG: distinct (W, tau), translations dropped.
    Anti-translations {1'|t} (incl. anti-centrings) survive as (I, 1)."""
    d = spglib.get_magnetic_symmetry_from_database(uni)
    ops = {(tuple(np.asarray(W).ravel()), int(tr))
           for W, tr in zip(d["rotations"], d["time_reversals"])}
    return [(np.array(W).reshape(3, 3), tau) for W, tau in sorted(ops)]


def D_of(W, tau):
    return (-1) ** tau * int(round(np.linalg.det(W))) * W


def molien(ops, rep="D"):
    """Average of tr Sym^n over the group for a chosen 3x3 representation.
    rep = 'D'      : correct axial, time-odd action (-1)^tau det(W) W
          'Rchi'   : polar action W weighted by chi = (-1)^tau det W (R-form)
          'polar'  : W alone (wrong: treats H as polar, time-even)
          'axial_noT' : det(W) W (wrong: forgets time reversal)
          'polar_T'   : (-1)^tau W (wrong: forgets that H is axial)"""
    tot = [Fraction(0)] * (NMAX + 1)
    for W, tau in ops:
        detW = int(round(np.linalg.det(W)))
        if rep == "D":
            M, w = D_of(W, tau), 1
        elif rep == "Rchi":
            M, w = W, (-1) ** tau * detW
        elif rep == "polar":
            M, w = W, 1
        elif rep == "axial_noT":
            M, w = detW * W, 1
        elif rep == "polar_T":
            M, w = (-1) ** tau * W, 1
        c = series_inverse_charpoly(M)
        for n in range(NMAX + 1):
            tot[n] += w * c[n]
    return [x / len(ops) for x in tot]


def nmin_odd(coeffs):
    for n in range(1, NMAX + 1, 2):
        if coeffs[n] != 0:
            return n
    return None


def signature(ops):
    """Similarity-invariant fingerprint of an MPG: multiset of (det, tr, tau)."""
    return tuple(sorted(Counter((int(round(np.linalg.det(W))), int(np.trace(W)), tau)
                                for W, tau in ops).items()))


Hx, Hy, Hz = sp.symbols("H_x H_y H_z")
HV = sp.Matrix([Hx, Hy, Hz])


def reynolds_basis(ops, n):
    """Eq. (5): average every degree-n monomial over the group, keep an
    independent subset (exact rational arithmetic), then verify each element."""
    monos = [Hx**i * Hy**j * Hz**(n - i - j)
             for i in range(n + 1) for j in range(n + 1 - i)]
    subs = [dict(zip((Hx, Hy, Hz), list(sp.Matrix(D_of(W, t)) * HV))) for W, t in ops]
    rows, polys = [], []
    for m in monos:
        p = sp.expand(sum(m.xreplace(s) for s in subs) / len(ops))
        if p == 0:
            continue
        vec = [sp.Poly(p, Hx, Hy, Hz).coeff_monomial(mm) for mm in monos]
        if sp.Matrix(rows + [vec]).rank() > len(rows):
            rows.append(vec)
            polys.append(sp.factor(p))
    for p in polys:  # substitution check against every element of M
        for s in subs:
            assert sp.expand(p.xreplace(s) - p) == 0
    return polys


def main():
    by_sig = {}
    uni_rows = []
    for uni in range(1, 1652):
        t = spglib.get_magnetic_spacegroup_type(uni)
        ops = mpg_ops(uni)
        hasT = any((W == I3).all() and tau == 1 for W, tau in ops)
        hasPT = any((W == -I3).all() and tau == 1 for W, tau in ops)
        phi = molien(ops, "D")
        psi = molien(ops, "Rchi")
        assert all(phi[n] == psi[n] for n in range(1, NMAX + 1, 2)), uni
        n = nmin_odd(phi)
        # theorem: odd invariant exists  <=>  neither T nor PT in M; n <= 9
        assert (n is not None) == (not hasT and not hasPT), uni
        assert n is None or n <= 9, uni
        if t.type == 4:
            assert hasT, uni
        uni_rows.append((uni, t.bns_number, t.type, hasT, hasPT, n))
        sig = signature(ops)
        by_sig.setdefault(sig, dict(ops=ops, hasT=hasT, hasPT=hasPT, n=n,
                                    order=len(ops), example=t.bns_number,
                                    phi=phi, unis=[]))["unis"].append(uni)

    print(f"MSG types checked: {len(uni_rows)}")
    print("  D-form and R-with-character form agree at every odd degree: yes")
    print("  odd invariant exists <=> no T and no PT, and n_min <= 9: yes (all 1651)")
    print(f"Distinct magnetic point groups (by (det,tr,tau) fingerprint): {len(by_sig)}")
    g = list(by_sig.values())
    nT = sum(x["hasT"] for x in g)
    nPT = sum((not x["hasT"]) and x["hasPT"] for x in g)
    n1 = sum(x["n"] == 1 for x in g)
    n39 = sum(x["n"] is not None and x["n"] >= 3 for x in g)
    print(f"  contain T (grey): {nT}   contain PT: {nPT}   n=1: {n1}   n=3..9: {n39}")
    print("  distribution of n_min:", dict(sorted(Counter(x['n'] for x in g if x['n']).items())))
    for x in g:
        if x["n"] == 9:
            primes = sum(t for _, t in x["ops"])
            print(f"  n=9 group: order {x['order']}, primed elements {primes}, e.g. BNS {x['example']}")

    # what goes wrong with the wrong 3x3 representation
    print("\nWrong 3x3 action on H, compared group by group with the correct D(g):")
    for rep in ["polar", "polar_T", "axial_noT"]:
        k = sum(nmin_odd(molien(x["ops"], rep)) is not None for x in g)
        bad = sum(nmin_odd(molien(x["ops"], rep)) != x["n"] for x in g)
        print(f"  {rep:10s}: {k:3d} MPGs 'allow' an odd term; wrong n_min in {bad}/122")

    # Table 1 benchmarks
    bns2uni = {r[1]: r[0] for r in uni_rows}
    print("\nTable 1 benchmarks (polynomials in conventional-cell axes):")
    for label, bns in [("DAG A+", "230.148"), ("MnF2 L||c", "136.499"),
                       ("MnF2 L||[110]", "65.486"), ("Cr2O3", "167.106"),
                       ("NiO AFM-II", "15.90")]:
        uni = bns2uni[bns]
        r = next(r for r in uni_rows if r[0] == uni)
        ops = mpg_ops(uni)
        if r[5] is None:
            why = "anti-translation / T" if r[3] else "PT present"
            print(f"  {label:14s} BNS {bns:8s} type {r[2]}  forbidden ({why})")
        else:
            polys = reynolds_basis(ops, r[5])
            cnt = molien(ops)[r[5]]
            print(f"  {label:14s} BNS {bns:8s} type {r[2]}  n={r[5]}  #inv={cnt}  P = {polys}")


if __name__ == "__main__":
    main()
