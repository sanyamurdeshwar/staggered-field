# data/

| File | What it is |
|---|---|
| `ising_db.yaml` | Curated Ising materials (v0, draft): 20 entries plus a backlog of leads |
| `benchmarks.yaml` | Non-Ising benchmark structures from Table 1 (Cr2O3, NiO) |
| `magndata_review.yaml` | Decisions (accept/exclude, with reasons) for the few MAGNDATA files the automatic cross-checks cannot settle |
| `literature_check.yaml` | Literature check of every degree-3+ compound from the screen: prior altermagnet labels, prior field-selection proposals, Ising-ness, samples, measurements, structure; each claim with sources; decision per compound (draft) |
| `notes_config.yaml` | Settings for the measurement notes: critical exponents, lab field directions per material |
| `mcifs/` | **Local only, git-ignored.** The MAGNDATA database, one `<label>.mcif` per entry |

## Getting the MAGNDATA files

Download the repository from your MAGNDATA account, then extract it here:

```bash
tar -xjf ~/Downloads/<magndata archive>.tar.bz2 -C data/     # creates data/mcifs/
```

The archive also contains macOS `._*` metadata files; the code ignores them. Do not commit
the files: the database's usage conditions have not been checked for a public repo. Tests
in `tests/test_magndata.py` run only when `data/mcifs/` exists (or set `STAGGERED_MCIF_DIR`).

## Rules

1. **Inputs only.** These files say what a material is, why it counts as Ising, where its
   structure comes from and what has been measured. Symmetry results (magnetic space
   group, lowest degree n, polynomials, altermagnet label) are *computed* by the pipeline
   and never typed in here.
2. **Every claim has a source**: `doi:...`, `arXiv:...`, or a full citation string.
3. **`status: draft`** means gathered from the literature by an AI assistant and not yet
   checked against the paper by a person. Flip to `verified` only after you have checked
   every field against its source.
4. **Quote MAGNDATA labels** (`"0.110"`, not `0.110`). YAML would read the latter as the
   number 0.11, which is a different entry. The validator rejects unquoted labels.
5. Run `pytest` after every edit; `tests/test_materials.py` validates both files.

MAGNDATA labels were read from the online index on 2026-12-08. Confirm each one when
you download its `.mcif` file.

## Entry schema

```yaml
- id: DAG                       # short unique key
  formula: Dy3Al5O12
  name: dysprosium aluminum garnet   # optional
  family: rare-earth garnet
  magnetic_ion: Dy3+
  roles: [calibration, ucsc]    # calibration | ucsc | candidate | control | benchmark
  ising:
    kind: local                 # uniaxial | local | weak | none | unclassified
    detail: "why it counts as Ising"
    source: doi:...             # required unless kind is none
  T_N_K:
    value: 2.53                 # or null
    note: "optional"
    source: doi:...             # required when value is not null
  structure:
    magndata: ["0.127"]         # zero or more labels, quoted
    source: "..."               # paper the structure comes from, or null
  measurements:                 # existing data, each with a source
    - {what: "...", source: "..."}
  altermagnet_literature:
    status: unchecked           # unchecked | discussed | none_found
    source: "..."               # required when discussed
  status: draft                 # draft | verified
  notes: "optional free text"
```

`ising.kind`:
- **uniaxial**: all moments along one global axis (e.g. FeF2, DyPO4)
- **local**: each site has its own Ising axis, so the order is non-collinear (DAG, AIAO pyrochlores)
- **weak**: nearly isotropic, with a small anisotropy (MnF2, used as a control)
- **none**: a two-domain order parameter, but the ion is not single-ion Ising (Eu2Ir2O7)
- **unclassified**: Ising behaviour reported, axis geometry not yet sourced

Roles: **calibration** means the effect has already been measured. **ucsc** means it is being measured at UCSC now.
**candidate** means it might be new. **control** means it is expected to be small or forbidden. **benchmark** means it comes from Table 1.
