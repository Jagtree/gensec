# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
#
# This file is part of GenSec.
#
# GenSec is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the
# Free Software Foundation, either version 3 of the License, or (at your
# option) any later version.
#
# GenSec is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Affero General Public
# License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with GenSec.  If not, see <https://www.gnu.org/licenses/>.
# ---------------------------------------------------------------------------
r"""
Measured non-convexity of an N-M resistance domain (Phase 40, AUD-D-2,
decision D0-3 (b)).

The verification represents a domain by the convex hull of its points.
That is exact only if the set of loads the section can carry is convex,
and that is a property of the section, not of a law's name: a brittle
tension branch makes it non-convex (AUD-D-2), so does a bonded prestrained
tendon (AUD-D-4).  So it is **measured**, never deduced:

1. a dense cloud of admissible states -- strain planes on an
   ``n_grid x n_grid`` grid of edge strains over the domain's own strain
   envelope, kept only if every element group is within its own law and
   the code's compression constraint
   (:meth:`~gensec.solver.integrator.FiberSolver.admissible_batch`);
2. per N slice (band ``BAND_FRAC`` of the N range), on each moment
   side, the hull moment against the largest moment the cloud actually
   attains in the slice;
3. the excess normalised on :math:`M_{ref} = \max|M|` of the cloud (a
   ratio to the local moment is unstable where that moment is small).

This is the method of ``AUDIT_ENG_01_ADDENDUM_A.md`` §A.1 (probe
``pD_convex_general.py``), with GenSec's own admissibility filter.

Where the excess passes ``FLAG_FRAC`` the domain is reported non-convex
with its size and location.  The verdict on a demand does not use the
slices: :meth:`~gensec.solver.check.VerificationEngine._compute_etas`
asks, at the demand's own N, for the largest moment an admissible state
attains (:meth:`~gensec.solver.capacity.NMDiagram.attained_moment`), and
a demand inside the hull but above it -- in the region the hull fills
in -- is **not verified** (D0-3).  The representation itself stays
convex: the non-convex representation is Phase 2bis.
"""

from dataclasses import dataclass, field
from typing import List, Optional, Tuple

import numpy as np

__all__ = ["ConcavityReport", "measure_concavity", "BAND_FRAC",
           "FLAG_FRAC", "ATTAINED_MARGIN_FRAC", "N_GRID",
           "N_SLICES"]

#: Grid of edge strains per side.  The addendum measured with 360 and
#: 720; a concavity that does not shrink between the two is real.
N_GRID = 360
#: Number of N slices.
N_SLICES = 300
#: Slice half-width, as a fraction of the N range (addendum §A.1).
BAND_FRAC = 0.005
#: Slices whose attained moment is below this fraction of M_ref are not
#: judged (addendum: 2 %): there the ratio is noise on a small number.
MIN_M_FRAC = 0.02
#: Excess above which the domain is reported non-convex, as a fraction
#: of M_ref.  Set from the addendum's controls at n_grid = 360: a convex
#: reinforced section measures 0.00 %, the hardening-steel control
#: 1.08 % (grid noise: 0.61 % at 720); the smallest real concavity
#: measured is 1.87 % (``example_strand_only_slab``).
FLAG_FRAC = 0.015
#: Margin of the per-demand check (fraction of M_ref): a demand within it
#: of the moment an admissible state attains at its N is on the boundary
#: -- the resolution of the curvature sweep -- not in a filled-in region.
ATTAINED_MARGIN_FRAC = 0.001


@dataclass
class ConcavityReport:
    r"""
    Outcome of :func:`measure_concavity`.

    Attributes
    ----------
    max_excess_frac : float
        Largest hull excess over the attained moment, fraction of
        ``M_ref``.
    max_excess_M : float
        The same, as a moment [N*mm].
    N_at : float or None
        Slice centre where it occurs [N].
    side : int or None
        ``+1`` (positive moment) or ``-1``.
    M_ref : float
        :math:`\max|M|` of the admissible cloud [N*mm].
    flagged : bool
        ``max_excess_frac > FLAG_FRAC``.
    zones : list of tuple
        ``(N_lo, N_hi, side, M_attained, M_hull)`` [N, N*mm] for every
        slice whose excess passes ``FLAG_FRAC``: where the hull fills in.
    n_admissible, n_planes : int
        Cloud size, for the report.
    """

    max_excess_frac: float
    max_excess_M: float
    N_at: Optional[float]
    side: Optional[int]
    M_ref: float
    flagged: bool
    zones: List[Tuple[float, float, int, float, float]] = field(
        default_factory=list)
    n_admissible: int = 0
    n_planes: int = 0

    def message(self) -> str:
        """One line for the output (D0-3 wording)."""
        if not self.flagged:
            return (f"domain measured convex: excess at most "
                    f"{100 * self.max_excess_frac:.2f} % of M_ref "
                    f"(threshold {100 * FLAG_FRAC:.1f} %)")
        return (f"domain not convex: overestimate up to "
                f"{100 * self.max_excess_frac:.2f} % of M_ref "
                f"({self.max_excess_M / 1e6:.1f} kNm) at N = "
                f"{self.N_at / 1e3:.1f} kN; demands in the filled-in region "
                f"are not verified")

    def as_dict(self) -> dict:
        return {
            "flagged": bool(self.flagged),
            "max_excess_pct_of_Mref": round(100 * self.max_excess_frac, 4),
            "max_excess_kNm": round(self.max_excess_M / 1e6, 4),
            "N_at_kN": (None if self.N_at is None
                        else round(self.N_at / 1e3, 3)),
            "side": self.side,
            "M_ref_kNm": round(self.M_ref / 1e6, 4),
            "n_zones": len(self.zones),
            "message": self.message(),
        }


def _hull_M_at(P, simplices, Nq):
    hi, lo = None, None
    for a, b in simplices:
        (n1, m1), (n2, m2) = P[a], P[b]
        if (n1 - Nq) * (n2 - Nq) <= 0 and n1 != n2:
            m = m1 + (Nq - n1) / (n2 - n1) * (m2 - m1)
            hi = m if hi is None else max(hi, m)
            lo = m if lo is None else min(lo, m)
    return hi, lo


def _hull_M_at_many(P, simplices, Nqs):
    r"""
    :func:`_hull_M_at` for every slice at once (Phase 41, M-8).

    The same expression, evaluated elementwise in float64 on the same
    operands, so each ``hi`` / ``lo`` is bit-identical to the scalar
    loop's; ``None`` where no edge spans the slice.
    """
    a, b = simplices[:, 0], simplices[:, 1]
    n1, m1, n2, m2 = P[a, 0], P[a, 1], P[b, 0], P[b, 1]
    Nq = np.asarray(Nqs, dtype=float)[:, None]
    span = ((n1 - Nq) * (n2 - Nq) <= 0) & (n1 != n2)
    with np.errstate(divide="ignore", invalid="ignore"):
        m = m1 + (Nq - n1) / (n2 - n1) * (m2 - m1)
    hi = np.where(span, m, -np.inf).max(axis=1)
    lo = np.where(span, m, np.inf).min(axis=1)
    has = span.any(axis=1)
    return ([h if k else None for h, k in zip(hi, has)],
            [v if k else None for v, k in zip(lo, has)])


def measure_concavity(N, M, *, n_planes=None, n_slices=N_SLICES,
                      band_frac=BAND_FRAC, flag_frac=FLAG_FRAC):
    r"""
    Hull excess over the attained moment, per N slice, of a 2-D cloud
    of **admissible** states.

    Parameters
    ----------
    N, M : array_like
        Axial force and moment of each admissible state [N, N*mm].
    n_planes : int or None
        Size of the cloud before filtering, for the report.

    Returns
    -------
    ConcavityReport
    """
    from scipy.spatial import ConvexHull
    N = np.asarray(N, dtype=float)
    M = np.asarray(M, dtype=float)
    P = np.column_stack([N, M])
    simp = ConvexHull(P).simplices
    N_lo, N_hi = float(N.min()), float(N.max())
    band = band_frac * (N_hi - N_lo)
    M_ref = float(np.abs(M).max())
    worst = (0.0, 0.0, None, None)
    zones = []
    slices = np.linspace(N_lo + 2 * band, N_hi - 2 * band, n_slices)
    his, los = _hull_M_at_many(P, simp, slices)
    for Nq, hi, lo in zip(slices, his, los):
        sel = np.abs(N - Nq) <= band
        if sel.sum() < 5:
            continue
        for side, h in ((+1, hi), (-1, lo)):
            if h is None:
                continue
            att = float((side * M[sel]).max())
            if att < MIN_M_FRAC * M_ref:
                continue
            ex = side * h - att
            frac = ex / M_ref if M_ref > 0 else 0.0
            if frac > worst[0]:
                worst = (frac, ex, float(Nq), side)
            if frac > flag_frac:
                zones.append((float(Nq - band), float(Nq + band), side,
                              att, float(side * h)))
    return ConcavityReport(
        max_excess_frac=float(worst[0]), max_excess_M=float(worst[1]),
        N_at=worst[2], side=worst[3], M_ref=M_ref,
        flagged=worst[0] > flag_frac, zones=zones,
        n_admissible=int(N.size),
        n_planes=int(n_planes if n_planes is not None else N.size))
