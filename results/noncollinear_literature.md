# Our candidates against the non-collinear literature

Checked 2026-12-15. Draft: the comparison below rests on the papers' own text where it says so; the
sources marked "(not read in full)" were seen only as a title or an abstract.

Our non-collinear candidates are not new as entries in spin-group symmetry tables, but they are new as
field-selection candidates. Of the twelve compounds on the earlier shortlist, eleven already
appear in the tables of non-relativistic spin texture of [Xiao 2024](https://doi.org/10.1103/PhysRevX.14.031037),
nine in the even-parity-magnet candidate list of [Luo 2026](https://doi.org/10.1016/j.newton.2026.100735),
and three (BaCuTe2O6, RbFe2F6, HoCrWO6) have been called altermagnets outright, by
[Sufyan 2026](https://doi.org/10.1103/mmdm-hrj4) and [Hu 2025](https://doi.org/10.1038/s41467-025-64271-8).
A fourth, DGG, was the subject of an experimental induced-staggered-field study in 1980
([Steiner 1980](https://doi.org/10.1016/0304-8853%2880%2991126-9) (not read in full)). Applying the
shortlist's own rules, those four move to "known" and eight candidates remain: TbAG, HoAG, ErGG, Er2O3,
ErLaO3, TGG, HoGG and Fe2SiSe4. Only Fe2SiSe4 is in none of the tables. None of the eight has been
called an altermagnet, and no paper proposes or measures field selection in any of them. What no
earlier study does is ask how a uniform field couples to the antiferromagnetic order, material by
material, across a whole database; one 2026 preprint names that screen as future work
([Chen and Gegenwart 2026](https://arxiv.org/abs/2608.28546), preprint).

## Where the candidates already appear

### Spin-group catalogues of MAGNDATA

Four groups have classified the non-collinear MAGNDATA structures by spin symmetry, and between them
they cover most of our candidates. [Xiao 2024](https://doi.org/10.1103/PhysRevX.14.031037) identified
the spin space group of 1595 MAGNDATA structures (954 collinear, 436 coplanar, 205 non-coplanar) and
list, in Supplementary Tables S698 to S700, the materials whose spin group allows a non-zero spin
texture: 139 collinear, 181 coplanar and 140 non-coplanar. They describe these as materials with
spin texture, not as altermagnets. [Luo 2026](https://doi.org/10.1016/j.newton.2026.100735) derive
criteria for even- and odd-parity spin splitting from the spin group, run them on MAGNDATA through
FINDSPINGROUP, and list 63 even-parity magnets beyond the collinear altermagnets (one collinear, 35
coplanar, 27 non-coplanar), noting that the list is not exhaustive. [Sufyan 2026](https://doi.org/10.1103/mmdm-hrj4)
ran DFT on all 2287 MAGNDATA entries of March 2025; for non-collinear entries they first force the
moments collinear, which adds 131 candidates, and they say they do not check whether the forced
structure is stable. Their tables label the forced versions of RbFe2F6, HoCrWO6 (both entries) and
BaCuTe2O6 "AM". The collinear-only catalogue of [Chen 2025](https://doi.org/10.1038/s41586-025-08715-7)
covers none of our non-collinear candidates by construction.

Other recent classifications do not list our compounds in their main text.
[Liu 2026](https://doi.org/10.1038/s41586-026-10401-1) sort 2065 MAGNDATA structures with oriented
spin space groups and split the spin-split antiferromagnets into collinear and non-collinear subsets,
but give per-material assignments only in supplementary data that we did not check.
[Song 2026](https://doi.org/10.1103/zy7s-j86r), [Jiang 2024](https://doi.org/10.1103/PhysRevX.14.031039),
[Chen 2024](https://doi.org/10.1103/PhysRevX.14.031038), [Nomoto 2026](https://doi.org/10.1103/8n3w-h2t1),
[Hu 2026](https://doi.org/10.1103/8pg5-pz4z) and the spin-point-group survey of
[Elcoro 2026](https://arxiv.org/abs/2606.19254) (preprint) either enumerate groups, classify
reproducibility or target other effects (odd parity, hidden spin polarization, high-order splitting),
and their main texts name none of our compounds. The method papers on non-collinear altermagnetism,
[Radaelli 2025](https://doi.org/10.1103/r34k-xjpx), [Cheong 2024](https://doi.org/10.1038/s41535-024-00626-6)
and [Yuan 2021](https://doi.org/10.1103/PhysRevMaterials.5.014409), work through a few examples
(Mn3Ir(Ge,Si), Pb2MnO4, Mn3GaN, Mn3Ge, CoF2 and others), again none of ours.

### Candidate by candidate

Within the garnets the catalogues are uneven: ErGG carries the same spin point group and
representation as the other garnets in Xiao's table, yet Luo's list omits it, which fits their remark
that the list is incomplete. Fe2SiSe4 (MAGNDATA 0.1168) is absent everywhere, most likely because the
entry postdates the snapshots, as its label is above Xiao's and Chen's highest.

| Compound | MAGNDATA | Xiao 2024 | Luo 2026 | Sufyan 2026 | Hu 2025 | Field-coupling work | Now |
|---|---|---|---|---|---|---|---|
| Tb3Al5O12 (TbAG) | 0.744 | S700, T2g | even parity | – | – | none found | shortlist, tier 1 |
| Ho3Al5O12 (HoAG) | 0.743 | S700, T2g | even parity | – | – | none found | shortlist, tier 1 |
| Er3Ga5O12 (ErGG) | 0.741 | S700, T2g | – | – | – | none found | shortlist, tier 1 |
| Er2O3 | 0.941 | S700, Tg | even parity | – | – | none found | shortlist, tier 1 |
| ErLaO3 | 0.950 (0.949 absent) | S700 | even parity | – | – | none found | shortlist, tier 1 |
| Tb3Ga5O12 (TGG) | 0.746 (0.742 absent) | S700, T2g | even parity | – | – | none found | shortlist, tier 2 |
| Ho3Ga5O12 (HoGG) | 0.745 | S700, T2g | even parity | – | – | none found | shortlist, tier 2 |
| Fe2SiSe4 | 0.1168 | – | – | – | – | none found | shortlist, tier 2 |
| Dy3Ga5O12 (DGG) | 0.740 | S700, T2g | even parity | – | – | studied, 1980 | known |
| RbFe2F6 | 0.192 | S699 | even parity | AM (forced collinear) | – | none found | known |
| HoCrWO6 | 0.715, 0.716 | S699, S700 | even parity | AM (forced collinear) | – | none found | known |
| BaCuTe2O6 | 0.658 | S700, T2 | – | AM (forced collinear) | chiral AM candidate | none found | known |
| Dy3Al5O12 (DAG, reference) | 0.127 | S700, T2g | even parity | – | – | observed, 1974 | known |

In the data file, the seven tabulated-but-unnamed candidates carry a new status, "catalogued", which
the shortlist allows and reports. Whether being listed as spin-split in such a table already counts as
"identified as an altermagnet" is a definition question for the project, not a literature question.

## How the methods differ

### Spin splitting versus field coupling

The catalogues and our screen answer different questions about the same structures. The catalogues
ask whether the electronic bands are spin-split in the limit without spin-orbit coupling, which the
spin space group decides. Our screen asks whether a uniform field enters the free energy through a
term odd in both the field and the order parameter, which the magnetic point group decides with
spin-orbit coupling included, and returns the lowest such polynomial, its degree, and the field
directions where it is largest or vanishes. The answers overlap but are not the same set: odd-parity
magnets are spin-split yet usually keep a time reversal combined with a translation, so they have no such
coupling, and the coupling needs no conduction electrons at all. That matters for this shortlist,
which is mostly insulating 4f magnets ordering below 4 K: their band splitting is hard to observe,
while a field-induced staggered field shows up in thermodynamics, which is what UCSC measures.

Our split of a non-collinear structure into collinear pieces by moment axis, with "DAG-type" meaning
that every piece is an altermagnet, has no counterpart in this literature. The nearest established
terms are even-parity magnet ([Luo 2026](https://doi.org/10.1016/j.newton.2026.100735)), chiral
non-collinear altermagnet ([Hu 2025](https://doi.org/10.1038/s41467-025-64271-8)) and the
altermagnetic component extracted by colour symmetry ([Radaelli 2025](https://doi.org/10.1103/r34k-xjpx)).
The subsystem criterion is our working definition and should be presented as one.

### The 1970s staggered-field work

The effect we screen for is fifty years old, and DAG is where it began. [Blume 1974](https://doi.org/10.1103/PhysRevLett.32.544)
(not read in full) showed that in DAG an applied field couples linearly to the staggered
magnetization and used this to reinterpret neutron data and the phase diagram.
[Alben 1975](https://doi.org/10.1103/PhysRevB.11.295) (not read in full) then gave general symmetry
rules for when a uniform field couples to an antiferromagnetic order parameter at higher order, how the
coupling depends on field direction, and that it vanishes along certain symmetry directions; those are
the same outputs our pipeline computes, derived by hand for a few materials. Group theory for DAG
followed ([Mukamel 1977](https://doi.org/10.1103/PhysRevB.15.4516), not read in full), as did an
experiment on DGG ([Steiner 1980](https://doi.org/10.1016/0304-8853%2880%2991126-9), not read in full)
and work on CoF2 ([Ramos 1989](https://doi.org/10.1103/PhysRevB.40.7124), not read in full). In his
review, [Wolf 2000](https://doi.org/10.1590/S0103-97332000000400030) explains that the DAG term is
cubic in the field components and that most antiferromagnets cannot have it, because their order
enlarges the unit cell; that is the reason behind our two-domain, same-cell filter. Our own screen
gives DAG and every remaining garnet the polynomial HxHyHz, matching that term. None of the 35 works
that cite Alben et al. has a garnet other than DAG or DGG in its title.

### Recent field-selection theory

Two 2026 preprints revive the idea in modern language, and neither screens a database.
[Huang 2026](https://arxiv.org/abs/2608.20700) (preprint) scan all magnetic point groups for odd field
polynomials of degree 1, 3, 5, 7 or 9, show that PT symmetry forbids them, and tabulate twelve example
materials, including the non-collinear MnTe2, Cd2Os2O7, Ho2Ge2O7, Ba3CoSb2O9 and SrCuTe2O6, none of
ours; their text does not cite the staggered-field papers above. [Chen and Gegenwart 2026](https://arxiv.org/abs/2608.28546)
(preprint) frame the same physics as a nonlinear susceptibility that tells apart the two
time-reversed states, state the same T and PT no-go rule, compute it for Mn3XN, and conclude that
frustrated magnets with strong anisotropy are the promising class; they say a screen by magnetic or
spin space group "will be left for a future work". Their experimental partner case, the kagome ice
HoAgGe ([Zhao 2026](https://doi.org/10.1103/xl5f-zj9p), not read in full), has a six-fold degenerate
ground state and would fail our two-domain filter, so field selection does not stop where our screen
does.

## What is distinctive and what is not

### Contribution, stated carefully

What remains ours is the combination, not any single ingredient. The symmetry rule is from 1975 and
its point-group form from 2026; the spin-group labels of most candidates are in 2024 to 2026 tables.
No paper found applies the field-coupling rule across MAGNDATA, filters the hits to two-domain,
compensated structures, and ranks them for an experiment by Ising anisotropy, ordering temperature
against cryostat range, and crystal availability. The result is eight measured compounds for which the
coupling is allowed at third order with a known polynomial and field directions, and on which nobody
has proposed or measured field selection. Five of them (TbAG, HoAG, ErGG, TGG and HoGG) are garnets of DAG's own
structural family with the same six-sublattice order, which makes the DAG
measurements at UCSC a direct template. A phrasing that holds up: these compounds appear in spin-group
tables as spin-split magnets, but none has been identified as an altermagnet or examined for a
field-induced staggered field, and we are the first to screen a database for that coupling.

### Open points

Three limits keep this a draft. The DGG outcome rests on the title of a two-page 1980 paper; DGG stays
"known" either way, but what was measured is unconfirmed. The per-material supplements of Liu 2026 and
Song 2026 were not checked, so a further listing of a shortlisted compound there is possible. And the
catalogue check covered the shortlist and DAG only; the 35 set-aside and 19 unreviewed compounds have
not been compared with these tables.

Coverage: The 1970s and 1980s staggered-field papers (Blume, Alben, Mukamel, Steiner, Ramos) and the
HoAgGe paper were seen only as titles or abstracts, and Wolf 2000 came to me as an automatic summary of
its full text, so check any detail from those before reusing it. The other papers were read in their
arXiv versions, searched for every shortlisted compound by formula and MAGNDATA label; supplementary
files outside the arXiv PDF were not opened.
