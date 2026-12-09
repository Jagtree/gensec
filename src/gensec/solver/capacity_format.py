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
The capacity format of the governing code, applied to a resistance
domain (Phase 44 L-3, REVIEW_02 R-3, decision D8).

A code turns characteristic into design either at the materials (the
integrated domain is already the design one) or at the capacity: the
domain is integrated on nominal laws and then

1. **factored point by point**, with a factor that may depend on the
   strain state of the point
   (:meth:`~gensec.materials.codes.NormativeCode.capacity_envelope`,
   fed one :class:`~gensec.materials.codes.SectionalState` per point),
   **before** the envelope is taken -- a factor applied to the hull
   would use the state of no point;
2. **cut** where the code truncates the domain
   (:meth:`~gensec.materials.codes.NormativeCode.axial_cap`): a cap is
   a truncation, not a scaling, so it changes which points exist.

This module asks the code's slots and nothing else: it names no code,
no clause and no constant.  Any code that declares
``design_reduction(...).where == 'capacity'`` is served the same way,
and a slot the code leaves empty (it raises
:class:`~gensec.materials.base.NormativeChoiceNotDeclared`) stops the
computation with that code's own message.

Wired since Phase 45 N-3: :class:`~gensec.solver.capacity.NMDiagram`
returns its N-M and N-Mx-My domains through :func:`factor_domain` and
:func:`cut_axial`, and solves its slices at N (the Mx-My contour, the
attained moment) at the design force with the factor of each state;
stage and timeline domains are built by it.  A code whose slots give no
value is stopped at the verdict boundary
(:func:`~gensec.solver.verdict.refuse_unapplied_capacity_format`).
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import ConvexHull, QhullError

__all__ = ["capacity_code", "factor_domain", "cut_axial"]


def capacity_code(materials):
    r"""
    The single code that reduces at the capacity among *materials*.

    Parameters
    ----------
    materials : iterable of Material
        Each carries its governing ``code`` (stamped by the loader).

    Returns
    -------
    NormativeCode or None
        ``None`` when every code reduces at the materials (or declares
        nothing for these materials).

    Raises
    ------
    ValueError
        When two different codes reduce at the capacity: one domain has
        one capacity format.
    """
    from ..materials.base import NormativeChoiceNotDeclared
    found = {}
    for material in materials:
        code = material.__dict__.get("code")
        if code is None:
            continue
        try:
            reduction = code.design_reduction(material)
        except NormativeChoiceNotDeclared:
            continue
        if reduction.where == "capacity":
            found[id(code)] = code
    if len(found) > 1:
        raise ValueError(
            "two codes reduce at the capacity in one section: "
            + ", ".join(c.title for c in found.values())
            + ".  One domain has one capacity format.")
    return next(iter(found.values()), None)


def factor_domain(code, solver, domain, confinement, action="flexure"):
    r"""
    Factor every point of *domain* with *code*'s state-dependent factor.

    Parameters
    ----------
    code : NormativeCode
    solver : FiberSolver
    domain : dict
        A domain as :class:`~gensec.solver.capacity.NMDiagram` returns
        it, with its strain planes: ``eps0`` and either ``chi_x`` /
        ``chi_y`` (biaxial) or ``chi`` with ``direction`` (uniaxial).
    confinement : str
        The transverse confinement the code's factor may read; declared
        by the caller, never assumed here.
    action : str, optional
        The resistance being factored.

    Returns
    -------
    dict
        A copy of *domain* with ``N``, ``Mx``, ``My`` (and the ``_kN``,
        ``_kNm``, ``M`` aliases present) factored, plus ``factor``: the
        factor of each point.
    """
    eps0 = np.asarray(domain["eps0"], dtype=float)
    if "chi_x" in domain:
        cx = np.asarray(domain["chi_x"], dtype=float)
        cy = np.asarray(domain["chi_y"], dtype=float)
    else:
        chi = np.asarray(domain["chi"], dtype=float)
        if domain.get("direction", "x") == "x":
            cx, cy = chi, np.zeros_like(chi)
        else:
            cx, cy = np.zeros_like(chi), chi
    N = np.asarray(domain["N"], dtype=float)
    Mx = np.asarray(domain.get("Mx", np.zeros_like(N)), dtype=float)
    My = np.asarray(domain.get("My", np.zeros_like(N)), dtype=float)
    states = [solver.sectional_state(e, a, b, action=action,
                                     confinement=confinement)
              for e, a, b in zip(eps0, cx, cy)]
    Nd, Mxd, Myd, factor = code.capacity_envelope(N, Mx, My, states)
    out = dict(domain)
    out["N"], out["N_kN"] = Nd, Nd / 1e3
    if "Mx" in domain:
        out["Mx"], out["Mx_kNm"] = Mxd, Mxd / 1e6
    if "My" in domain:
        out["My"], out["My_kNm"] = Myd, Myd / 1e6
    if "M" in domain:
        M = Mxd if domain.get("direction", "x") == "x" else Myd
        out["M"], out["M_kNm"] = M, M / 1e6
    out["factor"] = np.asarray(factor, dtype=float)
    return out


def cut_axial(code, points, confinement):
    r"""
    Truncate a (factored) domain where *code* caps the axial branch.

    Parameters
    ----------
    code : NormativeCode
    points : numpy.ndarray
        Shape ``(n, d)``, first column the axial force [N] (compression
        negative), the others the moments; ``d`` is 2 or 3.
    confinement : str

    Returns
    -------
    numpy.ndarray
        The points of the truncated hull: those with :math:`N \ge
        N_{cap}` plus the intersections of the hull's edges with the
        plane :math:`N = N_{cap}`.  *points* unchanged when the code
        states no cap (``axial_cap`` returns ``None``).

    Notes
    -----
    ``axial_cap`` receives the domain's own concentric resistance (its
    most compressive axial force) and returns the capped value in the
    same space; the domain is cut there.  Projecting the excluded points
    onto the plane instead would keep their moments, which lie outside
    the true section of the hull: unconservative.
    """
    P = np.asarray(points, dtype=float)
    P_o = float(P[:, 0].min())
    cap = code.axial_cap(P_o, confinement)
    if cap is None or cap <= P_o:
        return P
    try:
        hull = ConvexHull(P)
    except QhullError as exc:
        raise ValueError(f"cut_axial: the domain has no hull ({exc}).")
    edges = set()
    for simplex in hull.simplices:
        for i in range(len(simplex)):
            for j in range(i + 1, len(simplex)):
                a, b = sorted((int(simplex[i]), int(simplex[j])))
                edges.add((a, b))
    keep = P[P[:, 0] >= cap]
    cuts = []
    for a, b in edges:
        na, nb = P[a, 0], P[b, 0]
        if (na - cap) * (nb - cap) < 0.0:
            t = (cap - na) / (nb - na)
            cuts.append(P[a] + t * (P[b] - P[a]))
    if cuts:
        keep = np.vstack([keep, np.asarray(cuts)])
    return keep
