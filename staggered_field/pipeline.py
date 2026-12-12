"""One .mcif file -> one result record (the pipeline's unit of analysis is a
magnetic configuration, not a chemical formula)."""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
from functools import lru_cache
from pathlib import Path

import yaml

from .altermagnet import ALTERMAGNET, CONVENTIONAL, classify_altermagnet
from .engine import has_PT, has_T, lowest_odd_degree, molien_coefficients
from .engine.invariants import (cartesian_field_matrices, reynolds_basis,
                                reynolds_basis_from_matrices)
from .ingest.classify import classify
from .ingest.mcif import MCIFError, read_mcif
from .ingest.rederive import rederive

REVIEW_FILE = Path(__file__).resolve().parent.parent / "data" / "magndata_review.yaml"


@lru_cache(maxsize=1)
def reviews() -> dict:
    """Per-file review decisions (data/magndata_review.yaml)."""
    if not REVIEW_FILE.exists():
        return {}
    doc = yaml.safe_load(REVIEW_FILE.read_text()) or {}
    return {str(k): v for k, v in (doc.get("reviews") or {}).items()}


FRAME_CART = "Cartesian: x || a, y in the ab-plane, z || a x b (file's cell)"
FRAME_LATTICE = "lattice basis of the file's cell (Cartesian conversion failed)"


@dataclass
class Record:
    label: str
    formula: str | None = None
    bns_file: str | None = None
    bns_name: str | None = None
    symmetry_check: str | None = None      # agrees / MISMATCH ... / spglib failed
    same_point_group: bool | None = None
    order_class: str | None = None         # two-domain / multi-domain (N) / type IV / enlarged
    has_T: bool | None = None
    has_PT: bool | None = None
    n_min: int | None = None
    n_invariants: int | None = None
    polynomials: list[str] = field(default_factory=list)
    frame: str | None = None
    verdict: str | None = None
    altermagnet: str | None = None         # independent spin-group label
    theorem_check: str | None = None       # collinear compensated only: label vs coupling
    review: str | None = None             # decision from data/magndata_review.yaml
    warnings: list[str] = field(default_factory=list)
    error: str | None = None

    def to_dict(self) -> dict:
        return asdict(self)


def _verdict(r: Record) -> str:
    if r.has_T:
        return "forbidden at all orders: anti-translation (T in M)"
    if r.has_PT:
        return "forbidden at all orders: PT in M"
    if r.order_class == "enlarged":
        return f"no coupling linear in L (k != 0); M allows degree {r.n_min}"
    if r.order_class and r.order_class.startswith("multi-domain"):
        return f"allowed at degree {r.n_min} for this domain ({r.order_class})"
    if r.n_min == 1:
        return "allowed at degree 1 (weak ferromagnetism)"
    return f"allowed at degree {r.n_min} (induced staggered field)"


def analyze_file(path: str | Path, with_polynomials: bool = True) -> Record:
    path = Path(path)
    rec = Record(label=path.stem)
    rv = reviews().get(path.stem)
    if rv:
        rec.review = f"{rv['status']}: {' '.join(rv['reason'].split())}"
    try:
        ms = read_mcif(path)
    except (MCIFError, ValueError) as e:
        rec.error = f"read: {e}"
        return rec
    rec.formula, rec.bns_file, rec.bns_name = ms.formula, ms.bns_number, ms.bns_name
    try:
        rd = rederive(ms)
        rec.symmetry_check, rec.same_point_group = rd.summary, rd.same_mpg
        oc = classify(ms)
        rec.order_class = oc.summary
    except (MCIFError, ValueError) as e:
        rec.error = f"structure: {e}"
        rec.warnings = ms.warnings
        return rec

    M = ms.mpg()
    rec.has_T, rec.has_PT = has_T(M), has_PT(M)
    coeffs = molien_coefficients(M)
    rec.n_min = lowest_odd_degree(coeffs)
    if rec.n_min is not None:
        rec.n_invariants = int(coeffs[rec.n_min])
        if with_polynomials:
            mats = cartesian_field_matrices(M, ms.lattice)
            if mats is not None:
                basis, rec.frame = reynolds_basis_from_matrices(mats, rec.n_min), FRAME_CART
            else:
                basis, rec.frame = reynolds_basis(M, rec.n_min), FRAME_LATTICE
            assert len(basis) == rec.n_invariants
            rec.polynomials = [str(p) for p in basis]
    rec.verdict = _verdict(rec)
    if rec.review and rec.review.startswith("exclude"):
        rec.verdict = "excluded after review"
    am = classify_altermagnet(ms)
    rec.altermagnet = am.summary
    if am.uncertain:
        rec.theorem_check = "uncertain (unmatched symmetry operations)"
    elif am.collinear and am.label in (ALTERMAGNET, CONVENTIONAL):
        allowed = not rec.has_T and not rec.has_PT
        rec.theorem_check = ("consistent" if (am.label == ALTERMAGNET) == allowed
                             else "INCONSISTENT: altermagnet label disagrees with coupling")
    rec.warnings = ms.warnings
    return rec
