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
| Check against Huang et al. (arXiv:2608.20700), Table S1 | All 105 rows match: lowest degree, number of polynomials, and the polynomials themselves in their frame. One typo in their table (second `2'2'2` row should be `2'22'`) |
| Ising materials database (`data/`) | v0 draft: 20 entries with sources, 12 backlog leads |
| Structure ingestion (`staggered_field/ingest`) | All 2362 commensurate MAGNDATA files accounted for: 2356 agree with spglib (2340 strict, 15 looser, 1 coarse tolerance); 4 reviewed and accepted; 2 excluded (self-contradictory files). See `data/magndata_review.yaml` |
| Altermagnet labels (`staggered_field/altermagnet.py`) | Independent spin-group test. Agrees with amcheck and spinspg on 2352 of 2355 structures (99.9%); the 3 exceptions are explained in `results/altermagnet_crosscheck.md` |
| The proposal's theorem on real data | Holds for all 1148 collinear compensated MAGNDATA structures: 241 altermagnets (all allowed), 907 conventional (all forbidden). `scripts/check_theorem.py` |
| Measurement notes (`staggered_field/notes.py`) | Per material: P(H), best and zero field directions, domain-odd magnetization, scaling, confounds. DAG and CoF2 in `results/notes/` |
| Full MAGNDATA screen (`scripts/screen.py`) | 2535 files → 2360 readable → 1027 allowed → 585 two-domain → 307 compensated, from 239 compounds (121 with a phase of degree 3 or higher). Longlist in `results/screen/longlist.md` |
| Literature check (`data/literature_check.yaml`, `scripts/shortlist.py`) | Draft, sources not yet spot-checked. All 121 degree-3+ compounds tracked: 8 shortlisted (5 tier 1), 59 already known, 35 set aside, 19 not reviewed yet. Shortlist in `results/shortlist.md` |
| Comparison with Chen et al., Nature 2025 (`scripts/compare_chen2025.py`) | Our classification agrees on all 199 of their MAGNDATA altermagnets; we find 42 more collinear ones (40 added to MAGNDATA after their snapshot, 2 slightly canted). Their screen is collinear-only, so none of our shortlist is in it |
| Comparison with non-collinear studies (`results/noncollinear_literature.md`) | 7 of the 8 shortlisted compounds are listed as spin-split in spin-group tables (Xiao et al. 2024, Luo et al. 2026) but never called altermagnets; BaCuTe2O6, RbFe2F6 and HoCrWO6 are called altermagnets elsewhere and DGG had an induced-staggered-field study in 1980, so those four are now known. No paper screens a database for the field coupling |
| Incommensurate structures (173 files) | Not supported yet |

## Quick start

```bash
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"
pytest                          # real-file tests skip unless data/mcifs/ exists
python scripts/mpg_check.py     # engine report
python scripts/run_pipeline.py  # database entries -> results/ising_v0.{md,json}
python scripts/check_theorem.py # altermagnet <=> coupling, over all of MAGNDATA (a few minutes)
python scripts/make_notes.py    # measurement notes -> results/notes/ (DAG, CoF2 by default)
python scripts/crosscheck_altermagnet.py  # ours vs amcheck vs spinspg (needs .[crosscheck]; ~30 min)
python scripts/screen.py --notes          # full screen -> results/screen/ (a few minutes)
python scripts/shortlist.py               # literature check -> results/shortlist.md
python scripts/shortlist_pdf.py           # same, as a PDF for sharing (needs .[report])
python scripts/compare_chen2025.py        # comparison with Chen et al. 2025 -> results/chen2025_comparison.md
```

To run on real structures, extract the MAGNDATA archive into `data/mcifs/` (see
`data/README.md`). It stays out of git.

## Layout

```
staggered_field/
  engine/groups.py       magnetic point groups as lists of Op(W, tau); T / PT tests
  engine/invariants.py   D(g), Molien counts (Eq. 4), Reynolds basis (Eq. 5), Cartesian frames
  engine/symbols.py      magnetic point group from its symbol (e.g. "4'/mm'm")
  ingest/cif.py          tolerant CIF reader (records every repair)
  ingest/mcif.py         .mcif -> MagneticStructure; full magnetic cell
  ingest/rederive.py     spglib re-derivation and diff
  ingest/classify.py     type IV / two-domain / multi-domain / enlarged cell
  altermagnet.py         independent spin-group altermagnet test
  external.py            amcheck and spinspg wrappers (cross-checks)
  notes.py               measurement notes for experimentalists
  pipeline.py            one file -> one Record
  screen.py              whole-database screen: stages, formulas, Ising tags, ranking
  literature.py          literature-check file: validation, join with the screen
  materials.py           load + validate data/*.yaml
data/                    curated inputs (see data/README.md)
scripts/                 mpg_check.py, run_pipeline.py, check_theorem.py, make_notes.py,
                         crosscheck_altermagnet.py, screen.py, shortlist.py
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

1. ~~Full screen of MAGNDATA~~ (done: `results/screen/`)
2. Literature check: first pass done (`results/shortlist.md`), including the non-collinear spin-group studies and the 1970s staggered-field papers (`results/noncollinear_literature.md`). Next: spot-check the shortlist's sources; review the 19 compounds not yet checked (the `priority: next` ones first)
3. Structures for FeF2, DyPO4 and TbScO3 (not in MAGNDATA)
4. Lab field directions from UCSC into `data/notes_config.yaml`; confirm the scaling predictions with Sergey
5. Verify database entries against their papers (draft -> verified)

## The screen, stage by stage

Each MAGNDATA structure has to pass five stages, in order. `results/screen/funnel.md`
shows how many survive each one and why the rest dropped out.

1. **Readable**: parsed, commensurate, not excluded on review.
2. **Symmetry trustworthy**: the file's magnetic group agrees with spglib's re-derivation
   (or was accepted on review).
3. **Allowed**: no anti-translation and no PT, so an odd P(H) exists at some degree.
4. **Two domains**: the magnetic order breaks only time reversal relative to its parent,
   so the field picks between exactly two domains.
5. **Compensated**: an antiferromagnet, not a ferro- or ferrimagnet. Collinear structures
   must be altermagnets; non-collinear ones must have a net moment below 5% of the total.

Survivors are grouped by compound and ranked: degree 3 and higher first, pure compounds
before doped ones, then by how likely the magnetic ion is to be Ising-like (a heuristic
from the ion and its charge, to confirm in the literature).
