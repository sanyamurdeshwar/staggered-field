# staggered-field

Symmetry-allowed couplings between antiferromagnetic order and a uniform magnetic field,
starting with Ising materials.

For a magnetic structure, the pipeline returns the lowest-degree odd polynomial P(H) that
lets a uniform field H distinguish the two time-reversed domains (free-energy term
−λ·L·P(H)), or a symmetry proof that no such term exists at any order. It is
symmetry-only: it does not estimate λ.

## Status

| Part | State |
|---|---|
| Symmetry engine (`staggered_field/engine`) | Working. Checked against all 1651 magnetic space groups and all 122 magnetic point groups; reproduces Table 1 |
| Ising materials database (`data/`) | v0 draft: 20 entries with sources, plus 12 backlog leads |
| Structure ingestion (`staggered_field/ingest`) | Next: .mcif reader, spglib re-derivation, domain-count check |
| Per-group check against Huang et al. (arXiv:2608.20700) | To do |

## Quick start

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest                      # about 3 s
python scripts/mpg_check.py # human-readable report
```

## Layout

```
staggered_field/
  engine/groups.py       magnetic point groups as lists of Op(W, tau); T / PT tests
  engine/invariants.py   D(g), Molien counts (Eq. 4), Reynolds basis (Eq. 5)
  materials.py           load + validate data/*.yaml
  ingest/                .mcif reading (next milestone)
data/                    curated inputs (see data/README.md)
scripts/mpg_check.py     report script
tests/                   pytest suite (also run by GitHub Actions)
```

## Conventions

- Each operation is `Op(W, tau)`. W is the 3×3 point part in the lattice basis of its
  setting, and tau = 1 for time-reversed ("primed") operations. Translations are dropped;
  an anti-translation survives as pure time reversal.
- The field transforms with the 3×3 matrix **D(g) = (−1)^tau · det(W) · W** (an axial,
  time-odd vector). For odd degree this is equivalent to P(W·H) = χ(g)·P(H) with
  χ(g) = (−1)^tau·det(W).
- Molien counts are basis-independent. Polynomials are written in the basis of W, which is
  Cartesian for cubic, tetragonal and orthorhombic conventional cells. A Cartesian
  conversion for other cells is still to do.

## Roadmap

1. Per-group regression against Huang et al.'s table (n_min and polynomial basis, not just totals)
2. `.mcif` reader (both symmetry loops, including anti-centrings; moment components along unit cell vectors)
3. spglib re-derivation and diff; domain count 2|G|/|M| (Eq. 1 needs exactly two domains)
4. End-to-end benchmarks: DAG, CoF2, MnF2, FeF2, Cr2O3, NiO, Eu2Ir2O7
5. Experiment notes for DAG and CoF2: lab-frame P, best field directions, directions where P = 0
6. Independent altermagnet labels (amcheck, spinspg), including non-collinear subsystem decomposition
7. Novelty filter, then a shortlist of measured materials not yet known to be altermagnets
8. Scale up to all of MAGNDATA
