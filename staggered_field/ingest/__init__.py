"""Reading magnetic structures (MAGNDATA .mcif files) -- next milestone.

Planned contents:
  * mcif.py      -- parse lattice, sites, moments, and BOTH symmetry loops
                    (_space_group_symop_magn_operation and
                     _space_group_symop_magn_centering, which holds anti-centrings);
                    convert moments from components along unit vectors a/|a|, b/|b|, c/|c|
                    to Cartesian.
  * rederive.py  -- recompute the MSG with spglib.get_magnetic_symmetry_dataset
                    and diff it against the file.
  * classify.py  -- order-parameter class: type IV / k=0 two-domain /
                    k=0 multi-domain (2|G|/|M| domains) / enlarged cell.
"""
