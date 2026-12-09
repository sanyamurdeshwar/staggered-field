"""Reading magnetic structures (MAGNDATA .mcif files).

  cif.py       -- tolerant CIF reader: repairs damage in fields we do not use
                  (encoding, curly or unclosed quotes, unclosed text blocks,
                  duplicate tags) and records every repair as a warning.
  mcif.py      -- MagneticStructure: cell, BOTH symmetry loops (operations and
                  centrings, where the anti-centrings live), sites, occupancies,
                  moments converted from unit-cell-axis components to Cartesian,
                  propagation vectors, parent group; rebuilds the full magnetic cell.
  rederive.py  -- recomputes the magnetic space group with spglib and diffs it
                  against the file.
  classify.py  -- order-parameter class: type IV / two-domain / multi-domain
                  (2|G|/|M| domains) / enlarged cell.

Incommensurate (superspace) structures are not supported yet.
"""
