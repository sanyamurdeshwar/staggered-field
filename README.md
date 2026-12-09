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
| Symmetry engine (`staggered_field/engine`) | Working. Checked on all 1651 magnetic space groups and all 122 magnetic point groups |
| Ising materials database (`data/`) | v0 draft: 20 entries with sources, 12 backlog leads |
| Structure ingestion (`staggered_field/ingest`) | Working on commensurate MAGNDATA files: reads 2357 of 2362; spglib re-check agrees on 2331 of 2357 (98.9%) |
| Results for the database entries | `results/ising_v0.md` |
| Per-group check against Huang et al. (arXiv:2608.20700) | To do |
| Incommensurate structures (173 files) | Not supported yet |

## Quick start

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest                          # real-file tests skip unless data/mcifs/ exists
python scripts/mpg_check.py     # engine report
python scripts/run_pipeline.py  # database entries -> results/ising_v0.{md,json}
```

To run on real structures, extract the MAGNDATA archive into `data/mcifs/` (see
`data/README.md`). It stays out of git.

## Layout

```
staggered_field/
  engine/groups.py       magnetic point groups as lists of Op(W, tau); T / PT tests
  engine/invariants.py   D(g), Molien counts (Eq. 4), Reynolds basis (Eq. 5), Cartesian frames
  ingest/cif.py          tolerant CIF reader (records every repair)
  ingest/mcif.py         .mcif -> MagneticStructure; full magnetic cell
  ingest/rederive.py     spglib re-derivation and diff
  ingest/classify.py     type IV / two-domain / multi-domain / enlarged cell
  pipeline.py            one file -> one Record
  materials.py           load + validate data/*.yaml
data/                    curated inputs (see data/README.md)
scripts/                 mpg_check.py, run_pipeline.py
results/                 pipeline outputs (derived, committed)
tests/                   pytest suite (GitHub Actions runs everything that needs no MAGNDATA files)
```

## Conventions

- Each operation is `Op(W, tau)`. W is the 3×3 point part in the lattice basis of its
  setting, and tau = 1 for time-reversed ("primed") operations. Translations are dropped;
  an anti-translation survives as pure time reversal.
- The field transforms with the 3×3 matrix **D(g) = (−1)^tau · det(W) · W** (an axial,
  time-odd vector). For odd degree this is equivalent to P(W·H) = χ(g)·P(H) with
  χ(g) = (−1)^tau·det(W).
- Molien counts are basis-independent. Pipeline polynomials are in the Cartesian frame of
  the file's cell: x ∥ a, y in the ab-plane, z ∥ a × b.
- Symmetry operations come from both `.mcif` loops (operations and centrings). The
  centring loop is where anti-translations live.
- Moments in `.mcif` files are components along a/|a|, b/|b|, c/|c|, and are converted to
  Cartesian.

## Roadmap

1. Per-group regression against Huang et al.'s table (n_min and polynomial basis, not just totals)
2. Experiment notes for DAG and CoF2: lab-frame P, best field directions, directions where P = 0
3. Independent altermagnet labels (amcheck, spinspg), including non-collinear subsystem decomposition
4. Structures for FeF2, DyPO4 and TbScO3 (not in MAGNDATA)
5. Novelty filter, then a shortlist of measured materials not yet known to be altermagnets
6. Full-MAGNDATA run with review of flagged files; incommensurate support
