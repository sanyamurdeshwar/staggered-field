"""Human-readable report of the symmetry-engine checks (the tests assert the same facts).

    python scripts/mpg_check.py
"""
from collections import Counter

from staggered_field.engine import (analyze, fingerprint, has_PT, has_T, lowest_odd_degree,
                                    molien_coefficients, mpg_from_database, msg_type,
                                    uni_from_bns)
from staggered_field.engine.groups import N_MSG_TYPES

TABLE1 = [("DAG A+", "230.148"), ("MnF2 L||c", "136.499"), ("MnF2 L||[110]", "65.486"),
          ("Cr2O3", "167.106"), ("NiO AFM-II", "15.90")]


def main() -> None:
    groups = {}
    for uni in range(1, N_MSG_TYPES + 1):
        ops = mpg_from_database(uni)
        groups.setdefault(fingerprint(ops), ops)
    g = list(groups.values())
    n_of = [lowest_odd_degree(molien_coefficients(ops)) for ops in g]

    print(f"MSG types: {N_MSG_TYPES}   distinct magnetic point groups: {len(g)}")
    print(f"  contain T: {sum(map(has_T, g))}   contain PT (no T): "
          f"{sum(has_PT(o) and not has_T(o) for o in g)}   "
          f"n=1: {n_of.count(1)}   n=3..9: {sum(1 for n in n_of if n and n >= 3)}")
    print("  n_min distribution:", dict(sorted(Counter(n for n in n_of if n).items())))

    print("\nWrong action on H vs the correct D(g), group by group:")
    for action in ("polar", "polar_odd", "axial_even"):
        bad = sum(lowest_odd_degree(molien_coefficients(o, action=action)) != n
                  for o, n in zip(g, n_of))
        print(f"  {action:10s}: wrong n_min in {bad}/122")

    print("\nTable 1 benchmarks (polynomials in conventional-cell axes):")
    for label, bns in TABLE1:
        uni = uni_from_bns(bns)
        r = analyze(mpg_from_database(uni))
        what = r.forbidden_reason or f"n={r.n_min}  P = {r.basis}"
        print(f"  {label:14s} BNS {bns:8s} type {msg_type(uni)}  {what}")


if __name__ == "__main__":
    main()
