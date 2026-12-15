# Shortlist: new altermagnet candidates with field-selectable order (draft)

Literature check of the 121 compounds with a degree >= 3 phase in the full MAGNDATA screen (checked 2026-12-15). Status: **draft**; every claim below links its source, and none has been spot-checked by a person yet.

Decisions: 8 shortlisted, 59 already known, 35 set aside, 19 not reviewed yet (see literature_check.md).

Shortlisted means: our pipeline finds an odd field coupling of degree >= 3 and at least one altermagnetic (sub)system; no paper calling the compound an altermagnet was found (web searches, the Chen et al. Nature 2025 catalogue of collinear altermagnets, and the non-collinear spin-group catalogues of Xiao et al. 2024, Luo et al. 2026, Sufyan et al. 2026 and Hu et al. 2025); no field-selection or induced-staggered-field work on it was found (Huang et al. 2026 Table IV, Alben et al. 1975 and the works citing it, Chen and Gegenwart 2026); and bulk magnetic data exist. Tier 1 = Ising and reachable; tier 2 = one of these is weaker. 'Catalogued' in the table means the compound is listed as spin-split (even parity) in a spin-group table without being called an altermagnet or studied on its own; see noncollinear_literature.md for that comparison. 'None found' is not proof.

Cryostat column: 4He for T_N >= 2 K, 3He for 0.3-2 K, dilution below 0.3 K (boundaries to confirm with UCSC).

## Tier 1 (5)

| # | Compound | MAGNDATA | T_N (K) | Cryostat | Degree | P(H) | Altermagnet type | Spin-group catalogues | Ising | Samples | Why |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Al5Tb3O12 | 0.744 | 1.35 | 3He | 3 | `HxHyHz` | non-collinear, all 3 subsystems altermagnetic (DAG-type) | catalogued | yes | unknown | Same AFA order as DAG at T_N 1.35 K; Al garnets have stronger Ising anisotropy; catalogued as spin-split (Xiao 2024, Luo 2026), never called an altermagnet; no field-selection work found. |
| 2 | Al5Ho3O12 | 0.743 | 0.85 | 3He | 3 | `HxHyHz` | non-collinear, all 3 subsystems altermagnetic (DAG-type) | catalogued | yes | single crystals | AFA garnet like DAG; Ising-type Al garnet; single crystals studied; catalogued as spin-split, never called an altermagnet; T_N about 0.85-0.95 K needs a 3He stage. |
| 3 | Er3Ga5O12 | 0.741 | 0.8 | 3He | 3 | `HxHyHz` | non-collinear, all 3 subsystems altermagnetic (DAG-type) | catalogued | yes | single crystals | DAG-like six-sublattice Ising garnet (local [100]); spin-split in Xiao 2024 tables but never called an altermagnet; no field-selection work found; T_N 0.8 K needs a 3He stage. |
| 4 | Er2O3 | 0.941 | 3.4 | 4He | 3 | `HxHyHz` | non-collinear, mixed (3 of 7 subsystems altermagnetic) | catalogued | partial | single crystals | Highest T_N of the pure rare-earth candidates (3.4 K, above DAG); single crystals; field effects seen but never detailed; catalogued as spin-split, never called an altermagnet. |
| 5 | ErLaO3 | 0.949, 0.950 | 2.4 | 4He | 3 | `HxHyHz` | non-collinear, mixed (3 of 7 subsystems altermagnetic) | catalogued | yes | powder only | Four Ising Er sublattices, T_N 2.4 K (4He range); T_N shift depends on field direction; catalogued as spin-split, never called an altermagnet. |

## Tier 2 (3)

| # | Compound | MAGNDATA | T_N (K) | Cryostat | Degree | P(H) | Altermagnet type | Spin-group catalogues | Ising | Samples | Why |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | Fe2SiSe4 | 0.1168 | 110 | 4He | 3 | `HxHyHz` | non-collinear, all 3 subsystems altermagnetic (DAG-type) | none found | unknown | single crystals | Every subsystem altermagnetic (DAG-type) in the 50-110 K phase; single crystals with axis-resolved magnetization; in none of the spin-group catalogues; no altermagnet label found. |
| 2 | Ga5Tb3O12 | 0.742, 0.746 | 0.24-0.25 | dilution | 3 | `HxHyHz` | non-collinear, all 3 subsystems altermagnetic (DAG-type) | catalogued | yes | single crystals | AFA garnet with strong easy-axis anisotropy; catalogued as spin-split, never called an altermagnet; T_N 0.25 K needs a dilution fridge. |
| 3 | Ga5Ho3O12 | 0.745 | 0.15 | dilution | 3 | `HxHyHz` | non-collinear, all 3 subsystems altermagnetic (DAG-type) | catalogued | yes | unknown | Ising garnet with AFA order; catalogued as spin-split, never called an altermagnet; T_N 0.15-0.19 K needs a dilution fridge. |

## Already known: useful as benchmarks and controls

| Compound | T_N (K) | Degree | Why it is not new |
|---|---|---|---|
| Al3Pt6Tb | 3.5 | 3 | The MAGNDATA source paper itself calls TbPt6Al3 a g-wave altermagnet. |
| Al5Dy3O12 | 2.49 | 3 | Reference material: Ising, induced staggered field observed in 1974; already measured at UCSC. |
| Al8CaFe4 | 180 | 3 | Ca(Al2Fe)4 is a top candidate in the full-MAGNDATA altermagnet screen. |
| Ba2MnSi2O7 | 2.95 | 5 | Degree-5 example already in Huang et al. Table IV. |
| Ba3NiRu2O9 | 95 | 3 | Band structure shown in 'Altermagnetism in 6H perovskites'. |
| Ba5Co5O13Cl | 110 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| BaCuTe2O6 | 6.3 | 3 | Named a chiral noncollinear altermagnet candidate (Hu et al. 2025) and labeled AM in a forced-collinear screen (Sufyan 2026); S = 1/2 Heisenberg. |
| Ca2RuO4 | 110 | 3 | Studied altermagnet candidate (reviews and theory). |
| Cd2Os2O7 | 225-227 | 3 | AIAO 5d pyrochlore already in Huang et al. Table IV. |
| CeFeO3 | 220 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| CeMn2Ge4O12 | ? | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| Co2Mo3O8 | 39-42 | 3 | Called an altermagnet candidate in a 2025 phonon study. |
| Co7Nb25Se50 | 169 | 3 | Co-intercalated NbSe2: same studied altermagnet family as CoNb4Se8. |
| CoF2 | 39 | 3 | Studied altermagnet (rutile); already measured at UCSC; piezomagnetism is a confound. |
| CoF3 | 460 | 3 | Named among trigonal altermagnets (theory). |
| CoNb4Se8 | 168 | 3 | Studied altermagnet (Nature Communications 2025). |
| CoNdO3 | 1.2 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; no dedicated study found. |
| CoTa4Se8 | 173 | 3 | Studied altermagnet (ARPES, Nature Communications 2026). |
| CrHoWO6 | 24.5 | 3 | Labeled an altermagnet in a forced-collinear screen (Sufyan 2026) and an even-parity magnet (Luo 2026); T_N 24.5 K; powder only. |
| CrInO3 | 93 | 3 | Named in altermagnet catalogues; metastable high-pressure phase, powder only. |
| CrLaO3 | 290-380 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| CrNb4S8 | ? | 3 | Intercalated TMD family studied as altermagnets. |
| CrNiO4 | ? | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| CrSb | ? | 3 | Well-studied room-temperature altermagnet; in Huang et al. Table IV. |
| CrScO3 | 73 | 3 | Named in the altermagnet magnon catalogue; metastable high-pressure phase, powder only. |
| CrTlO3 | 89 | 3 | Named in altermagnet catalogues; metastable high-pressure phase, powder only. |
| Cu2Y2O5 | 13 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| CuC4N3H9O6 | ? | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| CuFePO5 | 195 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| CuFeS2 | 823 | 5 | Studied as an altermagnetic semiconductor. |
| CuSrTe2O6 | 4.5-5.25 | 9 | Degree-9 example already in Huang et al. Table IV. |
| Dy3Ga5O12 | 0.37 | 3 | Induced staggered field already studied experimentally (Steiner et al. 1980); catalogued as spin-split (Xiao 2024, Luo 2026); quasi-planar, not Ising; T_N 0.37 K. |
| DyFeO3 | 73 | 3 | Low-temperature (Gamma1, below the Morin transition) phase already in Huang et al. Table IV; also a top candidate in the full-MAGNDATA altermagnet screen. |
| Eu2Ir2O7 | 120 | 3 | AIAO iridates are discussed as non-collinear counterparts of altermagnets. |
| Fe2LiF6 | 105 | 3 | LiFe2F6 is a top candidate in the full-MAGNDATA altermagnet screen. |
| Fe2Mo3O8 | 59 | 3 | Studied as a (bi-)altermagnet. |
| Fe2PO5 | 250 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| Fe2RbF6 | 16 | 3 | Labeled an altermagnet in a forced-collinear screen (Sufyan 2026) and an even-parity magnet (Luo 2026); T_N 16 K; Fe anisotropy unclear. |
| Fe4K2O7 | ? | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| FeCO3 | 38 | 3 | Only theory calls it an altermagnet; strong Ising AFM with T_N 38 K and natural and synthetic crystals: a good control next to CoF2. |
| FeNb4S8 | 150 | 3 | Intercalated M1/4(Nb,Ta)X2 family is studied as altermagnets; Fe site order makes properties sample-dependent. |
| FeNiPO5 | 178 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| FeZnH4O2F5 | 9 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| Ho2Ge2O7 | 1.6 | 5 | Degree-5 non-collinear example already in Huang et al. Table IV. |
| Ir2Nd2O7 | 30 | 3 | AIAO iridates are discussed as non-collinear counterparts of altermagnets; no altermagnetic subsystem by our decomposition. |
| Ir2Yb2O7 | 150 | 3 | Pyrochlore iridate family discussed as non-collinear counterparts of altermagnets. |
| IrMn3Ge | 225-230 | 3 | Mn3Ir(Ge,Si) used as an example of altermagnet-like spin textures; no altermagnetic subsystem by our decomposition. |
| IrMn3Si | 210 | 3 | Mn3Ir(Ge,Si) used as an example of altermagnet-like spin textures. |
| KMnF3 | 86.8 | 5 | Tetragonal AFM phase (degree 5) already in Huang et al. Table IV. |
| La2Mn2Se2O3 | 163 | 3 | Studied d-wave altermagnet (PRM 2025). |
| Mn2ZrGe4O12 | 8 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| MnF2 | 67 | 3 | Canonical altermagnet; field selection already worked out by Huang et al. (Table IV). |
| MnNa2C6H8O10 | 8 | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| MnPb2O4 | 18 | 3 | Pb2MnO4 used as an example of altermagnet-like spin textures in non-collinear AFMs. |
| MnTe2 | 86.5 | 3 | Non-collinear (plaid) spin splitting observed; in Huang et al. Table IV. |
| MnYO3 | 70 | 7 | h-YMnO3 identified as a non-collinear 'beta-phase' of unconventional magnetism; magnetic structure long debated. |
| NiPbO3 | ? | 3 | Listed as an altermagnet in the Chen et al. (Nature 2025) catalogue; not otherwise reviewed. |
| NiS2 | 39 | 3 | Used as the example of an achiral non-collinear altermagnet. |
| RuO2 | ? | 3 | Studied altermagnet candidate whose magnetism is disputed. |

## Details and sources for the shortlist

### Al5Tb3O12 — terbium aluminum garnet (TbAG)

MAGNDATA 0.744 · T_N 1.35 K · degree 3 · P(H) = `HxHyHz` · non-collinear, all 3 subsystems altermagnetic (DAG-type) · [note](screen/notes/Al5Tb3O12_0.744.md)

**Why:** Same AFA order as DAG at T_N 1.35 K; Al garnets have stronger Ising anisotropy; catalogued as spin-split (Xiao 2024, Luo 2026), never called an altermagnet; no field-selection work found.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.744 is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group m-3m, T2g); listed by luo2026 Table III as a non-coplanar even-parity magnet; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037), [luo2026](https://doi.org/10.1016/j.newton.2026.100735)) — checked: web: dysprosium aluminum garnet altermagnet; web: garnet noncollinear altermagnetism rare-earth gallium garnet spin group; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** yes: higher T_N of Ln3Al5O12 (Ln = Tb, Dy, Ho) attributed to stronger Ising anisotropy ([garnets2017](https://arxiv.org/pdf/1707.06730))
- **Samples** unknown
- **Bulk magnetic data** yes: AFA ordering at T_N = 1.35 K from earlier magnetic and neutron studies (reviewed in garnets2017) ([garnets2017](https://arxiv.org/pdf/1707.06730))
- **Magnetic structure** single study: MAGNDATA 0.744 from a 1969 neutron study (Acta Cryst. B, doi 10.1107/S0567740869004833) ([garnets2017](https://arxiv.org/pdf/1707.06730))

### Al5Ho3O12 — holmium aluminum garnet (HoAG)

MAGNDATA 0.743 · T_N 0.85 K · degree 3 · P(H) = `HxHyHz` · non-collinear, all 3 subsystems altermagnetic (DAG-type) · [note](screen/notes/Al5Ho3O12_0.743.md)

**Why:** AFA garnet like DAG; Ising-type Al garnet; single crystals studied; catalogued as spin-split, never called an altermagnet; T_N about 0.85-0.95 K needs a 3He stage.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.743 is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group m-3m, T2g); listed by luo2026 Table III as a non-coplanar even-parity magnet; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037), [luo2026](https://doi.org/10.1016/j.newton.2026.100735)) — checked: web: dysprosium aluminum garnet altermagnet; web: garnet noncollinear altermagnetism rare-earth gallium garnet spin group; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** yes: stronger Ising anisotropy in Ln3Al5O12 (Ln = Tb, Dy, Ho) ([garnets2017](https://arxiv.org/pdf/1707.06730))
- **Samples** single crystals: specific heat of single crystals ([peeref.com](https://peeref.com/works/73869839))
- **Bulk magnetic data** yes: specific-heat peaks at 0.839 K (AFM) and 0.220 K (possible quadrupole order) ([peeref.com](https://peeref.com/works/73869839))
- **Magnetic structure** single study: MAGNDATA 0.743 from a 1969 neutron study; second transition at 0.22 K may complicate the low-T state ([peeref.com](https://peeref.com/works/73869839))

### Er3Ga5O12 — erbium gallium garnet (ErGG)

MAGNDATA 0.741 · T_N 0.8 K · degree 3 · P(H) = `HxHyHz` · non-collinear, all 3 subsystems altermagnetic (DAG-type) · [note](screen/notes/Er3Ga5O12_0.741.md)

**Why:** DAG-like six-sublattice Ising garnet (local [100]); spin-split in Xiao 2024 tables but never called an altermagnet; no field-selection work found; T_N 0.8 K needs a 3He stage.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.741 is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group m-3m, T2g); not in luo2026 Table III; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037)) — checked: web: dysprosium aluminum garnet altermagnet; web: garnet noncollinear altermagnetism rare-earth gallium garnet spin group; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** yes: Er3+ ground doublet with strong Ising anisotropy along local [100]; six-sublattice Ising AFM ([ornl.gov](https://ornl.gov/publication/crystal-fields-and-magnetic-structure-ising-antiferromagnet-er3ga5o12), [arxiv.org](https://arxiv.org/pdf/1905.03687))
- **Samples** single crystals: Er3+xGa5-xO12 series reported as polycrystals and single crystals ([pdf.arxiv.org](https://pdf.arxiv.org/pdf/2306.11854))
- **Bulk magnetic data** yes: susceptibility and heat capacity show long-range order at 0.8 K ([arxiv.org](https://arxiv.org/abs/1905.03687v2))
- **Magnetic structure** single study: neutron powder diffraction (Cai et al., PRB 100, 184415 (2019)) ([arxiv.org](https://arxiv.org/pdf/1905.03687))

### Er2O3 — erbium sesquioxide (bixbyite)

MAGNDATA 0.941 · T_N 3.4 K · degree 3 · P(H) = `HxHyHz` · non-collinear, mixed (3 of 7 subsystems altermagnetic) · [note](screen/notes/Er2O3_0.941.md)

**Why:** Highest T_N of the pure rare-earth candidates (3.4 K, above DAG); single crystals; field effects seen but never detailed; catalogued as spin-split, never called an altermagnet.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.941 is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group m-3, Tg); listed by luo2026 Table III as a non-coplanar even-parity magnet; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037), [luo2026](https://doi.org/10.1016/j.newton.2026.100735)) — checked: web: Er2O3 altermagnet OR altermagnetic bixbyite; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** partial: C3i-site moments lie along the local <111> axis; anisotropy of the 24 C2 sites not established in the sources found ([www.scilit.net](https://www.scilit.net/publications/4d928b440a2120f987baea9c04384855), [meetings-archive.aps.org](https://meetings-archive.aps.org/mar/2024/z61/9))
- **Samples** single crystals: neutron diffraction on single crystals and powders (Moon et al. 1967) ([scilit.com](https://scilit.com/publications/4d928b440a2120f987baea9c04384855))
- **Bulk magnetic data** yes: T_N 3.36-3.4 K; complex magnetic-field effects observed but not reported in detail ([www.scilit.net](https://www.scilit.net/publications/4d928b440a2120f987baea9c04384855), [arxiv.org](https://arxiv.org/pdf/cond-mat/0403258))
- **Magnetic structure** single study: noncollinear model from 1967 neutron data; recent work is theory only ([www.scilit.net](https://www.scilit.net/publications/4d928b440a2120f987baea9c04384855), [arxiv.org](https://arxiv.org/abs/2504.07234))

### ErLaO3 — LaErO3 (ordered perovskite)

MAGNDATA 0.949, 0.950 · T_N 2.4 K · degree 3 · P(H) = `HxHyHz` · non-collinear, mixed (3 of 7 subsystems altermagnetic) · [note](screen/notes/ErLaO3_0.949.md)

**Why:** Four Ising Er sublattices, T_N 2.4 K (4He range); T_N shift depends on field direction; catalogued as spin-split, never called an altermagnet.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.950 (0.949 is not listed) is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group mmm); listed by luo2026 Table III as a non-coplanar even-parity magnet; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037), [luo2026](https://doi.org/10.1016/j.newton.2026.100735)) — checked: web: LaErO3 altermagnet; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** yes: metamagnetism with four Ising lattices seen by neutron diffraction at 1.3 K ([www.bohrium.com](https://www.bohrium.com/scholar/34535298/P._Pataud))
- **Samples** powder only: only powder neutron studies found; perovskite phase exists in a narrow 45-51 mol% Er2O3 range ([www.pubmed.gov](https://www.pubmed.gov/26796300/), [edisciplinas.usp.br](https://edisciplinas.usp.br/mod/resource/view.php?id=3194599))
- **Bulk magnetic data** yes: T_N 2.4 K; lowering of T_N in field depends on field direction ([www.bohrium.com](https://www.bohrium.com/scholar/34535298/P._Pataud))
- **Magnetic structure** confirmed: 1970s neutron work and a 2016 powder-neutron refinement (GxCyAz, 6.78 muB) ([www.pubmed.gov](https://www.pubmed.gov/26796300/), [www.bohrium.com](https://www.bohrium.com/scholar/34535298/P._Pataud))

### Fe2SiSe4 — olivine-type selenide with a sawtooth Fe lattice

MAGNDATA 0.1168 · T_N 110 K · degree 3 · P(H) = `HxHyHz` · non-collinear, all 3 subsystems altermagnetic (DAG-type) · [note](screen/notes/Fe2SiSe4_0.1168.md)

**Why:** Every subsystem altermagnetic (DAG-type) in the 50-110 K phase; single crystals with axis-resolved magnetization; in none of the spin-group catalogues; no altermagnet label found.

- **Already called an altermagnet?** none found — checked: web: Fe2SiSe4 altermagnet; xiao2024 Tables S698-S700 (MAGNDATA 0.1168 is newer than their snapshot); luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; web: Fe2SiSe4 altermagnet OR spin splitting OR noncollinear
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** unknown: low-T transition attributed to spin-orbit manifold on Fe sites ([www.aminer.org](https://www.aminer.org/pub/6524383b939a5f408241428b/multiple-magnetic-transitions-and-complex-magnetic-structures-in-fe-sub-sub-sise))
- **Samples** single crystals ([arxiv.org](https://arxiv.org/pdf/2303.13224))
- **Bulk magnetic data** yes: transitions at 110 K (AFM), 50 K (ferrimagnetic-like) and 25 K; the screened structure is the 50-110 K phase only ([arxiv.org](https://arxiv.org/pdf/2303.13224))
- **Magnetic structure** single study: neutron diffraction, PRB 107, 224423 (2023) ([www.aminer.org](https://www.aminer.org/pub/6524383b939a5f408241428b/multiple-magnetic-transitions-and-complex-magnetic-structures-in-fe-sub-sub-sise))

### Ga5Tb3O12 — terbium gallium garnet (TGG)

MAGNDATA 0.742, 0.746 · T_N 0.24-0.25 K · degree 3 · P(H) = `HxHyHz` · non-collinear, all 3 subsystems altermagnetic (DAG-type) · [note](screen/notes/Ga5Tb3O12_0.742.md)

**Why:** AFA garnet with strong easy-axis anisotropy; catalogued as spin-split, never called an altermagnet; T_N 0.25 K needs a dilution fridge.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.746 (0.742 is not listed) is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group m-3m, T2g); listed by luo2026 Table III as a non-coplanar even-parity magnet; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037), [luo2026](https://doi.org/10.1016/j.newton.2026.100735)) — checked: web: dysprosium aluminum garnet altermagnet; web: garnet noncollinear altermagnetism rare-earth gallium garnet spin group; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** yes: strong easy-axis anisotropy along a local two-fold axis (quasidoublet ground state) ([arxiv.org](https://arxiv.org/pdf/1910.08570))
- **Samples** single crystals: single crystals used in ADR studies ([pdf.arxiv.org](https://pdf.arxiv.org/pdf/2204.01752))
- **Bulk magnetic data** yes: susceptibility and magnetization; AFA order below 0.25 K ([arxiv.org](https://arxiv.org/abs/1910.08570), [garnets2017](https://arxiv.org/pdf/1707.06730))
- **Magnetic structure** confirmed: two MAGNDATA entries (0.742, 0.746) from independent studies ([arxiv.org](https://arxiv.org/abs/1910.08570))

### Ga5Ho3O12 — holmium gallium garnet (HoGG)

MAGNDATA 0.745 · T_N 0.15 K · degree 3 · P(H) = `HxHyHz` · non-collinear, all 3 subsystems altermagnetic (DAG-type) · [note](screen/notes/Ga5Ho3O12_0.745.md)

**Why:** Ising garnet with AFA order; catalogued as spin-split, never called an altermagnet; T_N 0.15-0.19 K needs a dilution fridge.

- **Already called an altermagnet?** catalogued: MAGNDATA 0.745 is in xiao2024 Table S700 (non-coplanar, non-zero spin texture; spin point group m-3m, T2g); listed by luo2026 Table III as a non-coplanar even-parity magnet; neither paper calls it an altermagnet ([xiao2024](https://doi.org/10.1103/PhysRevX.14.031037), [luo2026](https://doi.org/10.1016/j.newton.2026.100735)) — checked: web: dysprosium aluminum garnet altermagnet; web: garnet noncollinear altermagnetism rare-earth gallium garnet spin group; xiao2024 Tables S698-S700; luo2026 Table III; sufyan2026_pub tables; hu2025 candidate list; magnon_catalog (collinear only)
- **Field selection already proposed?** none found — checked: huang2026 Table IV; alben1975 and the 35 works citing it (OpenAlex, 2026-12-15); chen_gegenwart2026
- **Ising-like?** yes: isothermal magnetization typical of Ising Ho3+ spins ([arxiv.org](https://arxiv.org/pdf/1710.05083))
- **Samples** unknown
- **Bulk magnetic data** yes: bulk magnetic measurements and neutron diffraction; AFA order below 0.19 K ([garnets2017](https://arxiv.org/pdf/1707.06730))
- **Magnetic structure** single study: MAGNDATA 0.745 from a 1977 study ([garnets2017](https://arxiv.org/pdf/1707.06730))

## References used in several entries

- **huang2026**: [Huang et al., Magnetic-Field Selection of Magnetic Order in Altermagnets and Noncollinear Antiferromagnets (Table IV lists the materials they already propose)](https://arxiv.org/abs/2608.20700)
- **garnets2017**: [Mukherjee et al., Sensitivity of magnetic properties to chemical pressure in lanthanide garnets](https://arxiv.org/pdf/1707.06730)
- **sufyan2026**: [Sufyan et al., High-throughput quantification of altermagnetic band splitting (screen of all MAGNDATA; Table II top candidates)](https://arxiv.org/html/2509.14729v2)
- **magnon_catalog**: [Chen et al., Unconventional magnons in collinear magnets dictated by spin space groups, Nature 640, 349 (2025); Supplementary Table XXIX lists 203 collinear altermagnets (199 from MAGNDATA), saved in data/external/chen2025_altermagnets.csv](https://doi.org/10.1038/s41586-025-08715-7)
- **calcite_am**: [Anomalous-Hall Neel textures in altermagnetic materials (calcite-type and trigonal altermagnets)](https://arxiv.org/pdf/2411.10147)
- **intercalated_tmd_am**: [Altermagnetism, kagome flat band, and Weyl fermion states in magnetically intercalated TMDs](https://arxiv.org/pdf/2510.21968)
- **radaelli2025**: [Radaelli and Gurung, Color symmetry and altermagnetic-like spin textures in noncollinear antiferromagnets (PRB 2025)](https://journals.aps.org/prb/abstract/10.1103/r34k-xjpx)
- **aiao_iridates**: [All-in-all-out pyrochlore iridates as noncollinear spin-orbit coupled counterparts of altermagnets (PRB)](https://journals.aps.org/prb/abstract/10.1103/czkz-qrkm)
- **perovskite_am**: [Naka, Motome and Seo, Altermagnetic perovskites (npj Spintronics 2025)](https://libmast.utm.my/Record/doaj.art-6764f648bd9e4f4bbaa13f926821f465)
- **h6_perovskites**: [Altermagnetism in 6H perovskites](https://arxiv.org/pdf/2507.23232)
- **xiao2024**: [Xiao, Zhao, Li, Shindou and Song, Spin Space Groups - Full Classification and Applications, PRX 14, 031037 (2024); Supplementary Tables S698-S700 list MAGNDATA materials with non-zero spin texture (arXiv 2307.10364v3)](https://doi.org/10.1103/PhysRevX.14.031037)
- **luo2026**: [Luo, Hu, Hu and Law, Spin group symmetry criteria for unconventional magnetism, Newton (2026) 100735; Table III lists coplanar (type-II) and non-coplanar (type-III) even-parity-magnet candidates (arXiv 2603.07643v2)](https://doi.org/10.1016/j.newton.2026.100735)
- **hu2025**: [Hu, Janson, Felser, McClarty, van den Brink and Vergniory, Spin Hall and Edelstein effects in chiral non-collinear altermagnets, Nat. Commun. 16, 8529 (2025); lists further chiral noncollinear altermagnet candidates (arXiv 2410.17993v2)](https://doi.org/10.1038/s41467-025-64271-8)
- **sufyan2026_pub**: [Sufyan et al., High-throughput quantification of altermagnetic band splitting, Phys. Rev. Materials 10, 044407 (2026); non-collinear MAGNDATA entries are screened after forcing the moments collinear, and the hits are labeled AM](https://doi.org/10.1103/mmdm-hrj4)
- **alben1975**: [Alben, Blume, Corliss and Hastings, Induced staggered magnetic fields in antiferromagnets, PRB 11, 295 (1975); general symmetry rules for a uniform field coupling to the antiferromagnetic order parameter](https://doi.org/10.1103/PhysRevB.11.295)
- **blume1974**: [Blume, Corliss, Hastings and Schiller, Observation of an antiferromagnet in an induced staggered magnetic field - dysprosium aluminum garnet near the tricritical point, PRL 32, 544 (1974)](https://doi.org/10.1103/PhysRevLett.32.544)
- **mukamel1977**: [Mukamel and Blume, Induced staggered magnetic fields in dysprosium aluminum garnet, PRB 15, 4516 (1977)](https://doi.org/10.1103/PhysRevB.15.4516)
- **steiner1980**: [Steiner, Corliss, Hastings, Blume, Giordano and Wolf, Experimental study of induced staggered magnetic fields in dysprosium gallium garnet (DDG), J. Magn. Magn. Mater. 15-18, 451 (1980)](https://doi.org/10.1016/0304-8853(80)91126-9)
- **chen_gegenwart2026**: [Chen and Gegenwart, Switchable chiral antiferromagnetism through nonlinear magnetic susceptibility (arXiv preprint 2608.28546); leaves a spin-group screen for field-switchable antiferromagnets to future work](https://arxiv.org/abs/2608.28546)
