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
Demand verification against the resistance domain.

Implements the GenSec v0.3 demand architecture with seven
utilization ratio types, staged combinations, and envelopes.

Utilization ratios
------------------
GenSec computes up to seven utilization metrics, organised in two
geometric families.

**3-D family** — operates in *anisotropy-corrected normalised
space*: the axial axis is rescaled by
:math:`u_x = \Delta M_x / \Delta N` and (in 3-D) the :math:`M_y`
axis by :math:`v_y = \Delta M_x / \Delta M_y`, so that the
bounding box of the resistance domain has the same numeric extent
on every axis.  This makes euclidean distances physically
meaningful even for strongly anisotropic sections (walls, slabs)
and makes the metrics scale-invariant under any consistent change
of force / moment units.

Point metrics:

- ``eta_norm`` — linear distance from the demand to the boundary,
  expressed as a fraction of the Chebyshev radius
  :math:`D_{\max}` of the normalised domain:
  :math:`\eta = 1 - d_{\min}/D_{\max}`.  A true geometric
  distance.  Monotone in proximity to the boundary; reaches 0
  at the Chebyshev centre and 1 on the boundary.
- ``eta_norm_beta`` — composite ratio
  :math:`F_{SU}/(F_{SU}+d_{\min})`.  Mixes the demand norm
  :math:`F_{SU}` with the face-distance :math:`d_{\min}`.
  Geometrically not a distance: a ratio that grows with both
  proximity to the boundary and lontananza dall'origine.  The
  semantic reading is "sensitivity to perturbation in proportion
  to the demand magnitude".  Useful for cross-software validation.
- ``eta_norm_ray`` — ray-cast from the origin to the demand in
  normalised space.  Answers "if I scale all three force
  components proportionally, when does the demand exit?"

Path metrics (staged combinations):

- ``eta_path_norm_ray`` — ray-cast from the previous stage's
  cumulative demand to the current one.  Path-direction-aware.
- ``eta_path_norm_beta`` — composite-ratio analogue of
  ``eta_norm_beta`` along the stage segment :math:`B \to T`:
  :math:`L/(L+d_{\text{seg}})`, where :math:`L = |T-B|` and
  :math:`d_{\text{seg}}` is the minimum signed distance of the
  segment from the boundary.

**2-D family** — operates in the :math:`(M_x, M_y)` plane at
fixed :math:`N`.  Both axes already share the same physical units;
no normalisation is needed.

- ``eta_2D`` — ray-cast from the origin in the
  :math:`(M_x, M_y)` plane to the contour at :math:`N`.
- ``eta_path_2D`` — staged variant on the contour at the
  cumulative :math:`N`.  Skipped when the axial-force change
  between stages exceeds a configurable tolerance.

+----------------------------+--------------------------+--------------------------+
| Metric                     | Geometric primitive      | Domain frame             |
+============================+==========================+==========================+
| ``eta_norm``               | linear distance fraction | normalised 3-D hull      |
+----------------------------+--------------------------+--------------------------+
| ``eta_norm_beta``          | composite ratio          | normalised 3-D hull      |
+----------------------------+--------------------------+--------------------------+
| ``eta_norm_ray``           | ray from origin          | normalised 3-D hull      |
+----------------------------+--------------------------+--------------------------+
| ``eta_path_norm_ray``      | ray from base (staged)   | normalised 3-D hull      |
+----------------------------+--------------------------+--------------------------+
| ``eta_path_norm_beta``     | composite ratio (segment)| normalised 3-D hull      |
+----------------------------+--------------------------+--------------------------+
| ``eta_2D``                 | ray from origin          | 2-D slice at :math:`N`   |
+----------------------------+--------------------------+--------------------------+
| ``eta_path_2D``            | ray from base (staged)   | 2-D slice at cumulative N|
+----------------------------+--------------------------+--------------------------+

Each metric answers a distinct geometric question.  No strict
ordering between them holds in general — they are complementary,
not redundant.  For verification, the governing :math:`\eta` is
the maximum across all enabled metrics.

Classes
-------
DomainChecker
    3-D ConvexHull operations (``eta_norm``, ``eta_norm_beta``,
    ``eta_norm_ray``, ``eta_path_norm_ray``,
    ``eta_path_norm_beta``, ``is_inside``).
MxMyContour
    2-D contour at fixed *N* (``eta_2D``, ``eta_path_2D``).
VerificationEngine
    Flag-driven orchestrator that resolves demands, combinations and
    envelopes, managing contour caches and producing structured results.
"""

import contextlib

import numpy as np
from scipy.spatial import ConvexHull
from scipy.optimize import linprog

from .verdict import all_verified, issue_verdict


# ==================================================================
#  Point-facet geometry (Phase 46 E-1, E-2): one function for the exact
#  distance, one for the ray exit, one for the centroid, shared by every
#  metric of the 3-D hull and of the Mx-My contour.
# ==================================================================

class NotComputable(ValueError):
    r"""A metric that has no value at this demand; :attr:`reason` says
    why (it reaches the verdict as ``<metric>_not_computable``)."""

    def __init__(self, reason):
        super().__init__(reason)
        self.reason = reason


def _point_segment(p, a, b):
    r"""Distance from *p* to each segment ``a[i] -> b[i]``."""
    v = b - a
    vv = np.einsum("ij,ij->i", v, v)
    safe = np.where(vv > 0, vv, 1.0)
    t = np.clip(np.where(vv > 0, np.einsum("ij,ij->i", p - a, v) / safe,
                         0.0), 0.0, 1.0)
    return np.linalg.norm(a + t[:, None] * v - p, axis=1)


def _point_triangle(p, a, b, c):
    r"""Distance from *p* to each triangle ``(a[i], b[i], c[i])``: to its
    plane when the projection falls inside it, else to its nearest edge."""
    ab, ac = b - a, c - a
    n = np.cross(ab, ac)
    nn = np.einsum("ij,ij->i", n, n)
    ok = nn > 0
    nns = np.where(ok, nn, 1.0)
    s = np.einsum("ij,ij->i", p - a, n) / nns
    aq = p - s[:, None] * n - a
    u = np.einsum("ij,ij->i", np.cross(aq, ac), n) / nns
    v = np.einsum("ij,ij->i", np.cross(ab, aq), n) / nns
    inside = ok & (u >= 0) & (v >= 0) & (u + v <= 1)
    d_edge = np.minimum(np.minimum(_point_segment(p, a, b),
                                   _point_segment(p, b, c)),
                        _point_segment(p, c, a))
    return np.where(inside, np.abs(s) * np.sqrt(nn), d_edge)


def hull_distance(hull, p):
    r"""
    Exact euclidean distance from *p* to the boundary of a convex hull.

    The minimum over its facets of the point-segment (2-D) or
    point-triangle (3-D) distance.  For a point inside, the minimum
    distance from the facet *planes* is already this distance; outside it
    is not (it under-reads near edges and vertices, REVIEW_02 R-2).
    """
    S = hull.points[hull.simplices]
    p = np.asarray(p, dtype=float)
    if S.shape[1] == 2:
        return float(np.min(_point_segment(p, S[:, 0], S[:, 1])))
    return float(np.min(_point_triangle(p, S[:, 0], S[:, 1], S[:, 2])))


def hull_centroid(hull):
    r"""
    Area (2-D) or volume (3-D) centroid of a convex hull: the facets fanned
    from the mean vertex, each simplex weighted by its measure.  Not the
    mean of the vertices, which follows the sampling density.
    """
    pts, simp = hull.points, hull.simplices
    o = pts[np.unique(simp)].mean(axis=0)
    S = pts[simp] - o
    if S.shape[1] == 2:
        w = np.abs(S[:, 0, 0] * S[:, 1, 1] - S[:, 0, 1] * S[:, 1, 0])
        cen = (S[:, 0] + S[:, 1]) / 3.0
    else:
        w = np.abs(np.einsum("ij,ij->i", S[:, 0],
                             np.cross(S[:, 1], S[:, 2])))
        cen = (S[:, 0] + S[:, 1] + S[:, 2]) / 4.0
    return o + (w[:, None] * cen).sum(axis=0) / w.sum()


def ray_eta(equations, base, target, tiny):
    r"""
    :math:`|T-B| / |R-B|`, with :math:`R` the first crossing of the ray
    :math:`B \to T` with the facet planes ahead of :math:`B`: the exit
    point when :math:`B` is inside (callers make sure it is).

    *tiny* is the length below which ``T`` coincides with ``B``: then
    ``0.0`` if ``B`` is inside, ``inf`` if not.
    """
    A, c = equations[:, :-1], equations[:, -1]
    direction = target - base
    if np.linalg.norm(direction) < tiny:
        return 0.0 if np.all(A @ base + c <= 1e-6) else float("inf")
    denom = A @ direction
    numer = -(A @ base + c)
    valid = np.abs(denom) > 1e-15
    t = np.full_like(denom, np.inf)
    t[valid] = numer[valid] / denom[valid]
    t[t <= 1e-12] = np.inf
    t_bnd = float(np.min(t))
    if t_bnd == np.inf:
        return 0.0 if np.all(A @ base + c <= 1e-6) else float("inf")
    return 1.0 / t_bnd


def _metric(result, etas, key, fn, *args):
    r"""Write metric *key* into *result* and its unrounded value into
    *etas*; a :class:`NotComputable` one is ``None`` with
    ``<key>_not_computable`` (the verdict reads ``None`` as not verified).
    Returns the value or ``None``."""
    try:
        v = fn(*args)
    except NotComputable as exc:
        result[key] = None
        result[f"{key}_not_computable"] = exc.reason
        etas.append(None)
        return None
    result[key] = round(v, 4)
    etas.append(v)
    return v


def _interior_reference(hull, origin_inside):
    r"""
    The base of the origin metrics (decision R-7 of 2026-12-11): the
    origin when it is inside, else the geometric centroid of the hull,
    which is strictly inside a convex hull (asserted).
    """
    if origin_inside:
        return np.zeros(hull.points.shape[1])
    g = hull_centroid(hull)
    assert np.all(hull.equations[:, :-1] @ g + hull.equations[:, -1] < 0), \
        "the centroid of a convex hull is interior"
    return g


# ==================================================================
#  DomainChecker — 3-D hull operations
# ==================================================================

class DomainChecker:
    r"""
    3-D resistance domain checker using a ConvexHull in
    :math:`(N, M_x, M_y)` space.

    Parameters
    ----------
    nm_3d : dict
        Output of :meth:`NMDiagram.generate_biaxial` (keys ``N``,
        ``Mx``, ``My`` in Newton / N·mm) **or** of
        :meth:`NMDiagram.generate` for uniaxial mode (keys ``N``,
        ``M``).

    Attributes
    ----------
    ndim : int
        Dimensionality (2 for uniaxial, 3 for biaxial).
    hull : scipy.spatial.ConvexHull
        Convex hull of the resistance domain in **normalised
        coordinates** (see :meth:`eta_norm` for the construction).
        All ray-cast queries (:meth:`eta_norm`, :meth:`eta_path`,
        :meth:`is_inside`) operate on this hull.
    N_range : float
        :math:`N_{Rd,\max} - N_{Rd,\min}` [N]. Used by
        ``eta_path_2D`` to evaluate the :math:`\Delta N` tolerance.
    """

    def __init__(self, nm_3d):
        # Phase 45 G-8: a uniaxial dict (generate) carries "M" and its
        # alias "Mx" or "My"; only the biaxial one has both and no "M".
        if ("M" not in nm_3d and nm_3d.get("Mx") is not None
                and nm_3d.get("My") is not None):
            pts = np.column_stack([nm_3d["N"], nm_3d["Mx"],
                                   nm_3d["My"]])
            self.ndim = 3
        else:
            M = nm_3d.get("M", nm_3d.get("Mx"))
            pts = np.column_stack([nm_3d["N"], M])
            self.ndim = 2
        #: The (N, M) points of a 2-D domain [N, N*mm]: admissible
        #: states (Phase 40), read by the attained-moment check.
        self.cloud_NM = pts if self.ndim == 2 else None
        #: Rows (N, eps0, chi_x, chi_y) of a 3-D domain's points when
        #: their strain planes are kept (no axial cut made new points),
        #: else ``None``; read by the 3-D attained check.
        self.cloud_planes = (
            np.column_stack([pts[:, 0], nm_3d["eps0"], nm_3d["chi_x"],
                             nm_3d["chi_y"]])
            if self.ndim == 3 and "chi_x" in nm_3d else None)
        #: Bending direction of a 2-D domain (``'x'`` or ``'y'``), as
        #: :meth:`~gensec.solver.capacity.NMDiagram.generate` states it;
        #: ``None`` when the cloud does not say (its concavity is then
        #: not measured, and the result says so).
        self.direction = (nm_3d["direction"]
                          if self.ndim == 2 and "direction" in nm_3d
                          else None)

        # Axial range — needed both for normalisation and for the
        # delta_N tolerance check used by eta_path_2D.
        self.N_range = float(pts[:, 0].max() - pts[:, 0].min())

        # ----------------------------------------------------------
        #  Anisotropic normalisation factors.
        # ----------------------------------------------------------
        # Goal: rescale the resistance domain so that the bounding
        # box becomes numerically isotropic — every axis has the
        # same span.  Picking ``Mx`` as the reference span:
        #
        #     u_x = ΔMx / ΔN          (rescales N → Mx-equivalent)
        #     v_y = ΔMx / ΔMy         (rescales My → Mx-equivalent)
        #
        # In the resulting space, ΔN·u_x = ΔMx, ΔMy·v_y = ΔMx, so
        # all three dimensions span the same numeric extent.  This
        # makes euclidean distances physically meaningful even for
        # strongly anisotropic sections (e.g. walls 187x30 cm,
        # where ΔMx/ΔMy can exceed 30).
        Mx_span = float(pts[:, 1].max() - pts[:, 1].min())
        if self.ndim == 3:
            My_span = float(pts[:, 2].max() - pts[:, 2].min())
        else:
            My_span = 0.0

        if self.N_range > 1e-9:
            self._u_x = Mx_span / self.N_range
        else:
            # Degenerate axial range: skip N rescaling.
            self._u_x = 1.0

        if self.ndim == 3 and My_span > 1e-9:
            self._v_y = Mx_span / My_span
        else:
            self._v_y = 1.0

        # ----------------------------------------------------------
        #  Build the (single) hull in normalised coordinates.
        # ----------------------------------------------------------
        pts_norm = pts.copy()
        pts_norm[:, 0] *= self._u_x
        if self.ndim == 3:
            pts_norm[:, 2] *= self._v_y

        from scipy.spatial import QhullError
        try:
            self.hull = ConvexHull(pts_norm)
        except QhullError as exc:
            # R-59: e.g. a one-fibre section whose bars are deactivated
            # in a stage -- every point lies on the N axis.  A domain
            # without interior cannot verify anything; say so instead
            # of letting the Qhull traceback through.
            raise ValueError(
                f"resistance domain is degenerate: its {len(pts)} points "
                f"span fewer than {self.ndim} dimensions (N range "
                f"{self.N_range / 1e3:.6g} kN, Mx span "
                f"{Mx_span / 1e6:.6g} kNm"
                + (f", My span {My_span / 1e6:.6g} kNm"
                   if self.ndim == 3 else "")
                + ").  The section, or the stage's active part of it, "
                f"has no capacity in at least one of the checked "
                f"directions, so no demand can be verified on it."
            ) from exc
        self._equations = self.hull.equations
        self._pts_norm = pts_norm

        # ----------------------------------------------------------
        #  D_max: radius of the largest sphere inscribed in the
        #  normalised hull (Chebyshev radius).  Used as the
        #  reference scale for ``eta_norm`` (alpha formulation):
        #  the demand's d_min is normalised against D_max so that
        #  eta_norm = 0 corresponds to the geometric "centre" of
        #  the domain (the Chebyshev centre) and eta_norm = 1 to
        #  the boundary itself.
        #
        #  D_max is intrinsic to the domain — it does not depend on
        #  the demand — so it is computed once at construction.
        # ----------------------------------------------------------
        self._D_max = self._compute_chebyshev_radius()

        # Phase 46 E-2 (R-7): the base of eta_norm_ray and eta_norm_beta,
        # in the normalised space.  ``is_inside`` is the verdict's test.
        self._origin_inside = self.is_inside(0.0, 0.0, 0.0)
        self._ref = _interior_reference(self.hull, self._origin_inside)

    @property
    def eta_reference(self):
        r"""``'origin'`` or ``'domain_centroid'``: where
        :meth:`eta_norm_ray` and :meth:`eta_norm_beta` measure from.
        From the centroid eta is a position between centre and boundary,
        not a load multiplier (no multiplier exists: zero load is not
        admissible)."""
        return "origin" if self._origin_inside else "domain_centroid"

    def _inside_norm(self, q):
        r"""``is_inside`` for a point already in the normalised space."""
        return bool(np.all(self._equations[:, :-1] @ q
                           + self._equations[:, -1] <= 1e-6))

    # ------------------------------------------------------------------
    #  Point queries
    # ------------------------------------------------------------------

    def _in_plane(self, Mx, My):
        r"""
        ``(in-plane moment, off-plane moment, its name)`` of a 2-D domain.

        A 2-D domain is N-Mx (``direction`` ``'x'`` or unset) or N-My
        (``'y'``, built by ``generate(direction='y')``).  Until Phase 42
        :meth:`_make_point` took ``Mx`` for both, so on an N-My domain a
        demand ``(N, 0, My)`` was checked at ``(N, 0)``: the hull metrics
        never saw ``My`` (found by the S-5 stop on the Phase 41 M-7 test).
        """
        if self.direction == "y":
            return My, Mx, "Mx"
        return Mx, My, "My"

    def _make_point(self, N, Mx, My=0.0):
        """Build a point array consistent with hull dimensionality.

        On a 2-D domain the in-plane moment is taken by direction
        (:meth:`_in_plane`); the off-plane one is not part of the point.
        Refusing a demand that carries it is the verification engine's
        job (Phase 42 S-5), because helpers such as
        :meth:`boundary_point_along_ray` pass it through by design.
        """
        if self.ndim == 3:
            return np.array([N, Mx, My], dtype=float)
        return np.array([N, self._in_plane(Mx, My)[0]], dtype=float)

    def _to_norm(self, p):
        """
        Map a raw point ``(N, Mx, [My])`` into the normalised space
        used by the convex hull.

        The mapping rescales the axial coordinate by ``u_x`` and
        (in 3-D) the ``My`` coordinate by ``v_y`` so that the
        resulting bounding box is numerically isotropic.
        """
        q = p.astype(float, copy=True)
        q[0] *= self._u_x
        if self.ndim == 3:
            q[2] *= self._v_y
        return q

    def _compute_chebyshev_radius(self):
        r"""
        Compute the radius of the largest sphere inscribed in the
        normalised hull (Chebyshev radius :math:`D_{\max}`).

        Notes
        -----
        Given face equations :math:`A x + b \le 0` from
        :class:`scipy.spatial.ConvexHull`, where each face normal
        ``a_i`` is unit-length, the Chebyshev centre and radius
        satisfy the linear program

        .. math::

            \max_{x,\, r} r \quad \text{s.t.} \quad
            a_i^\top x + b_i + r \le 0 \quad \forall i,
            \quad r \ge 0.

        Solved here with :func:`scipy.optimize.linprog`.

        Returns
        -------
        float
            The radius :math:`D_{\max}`, in the units of the
            normalised space.  A degenerate hull (LP infeasible or
            unbounded) returns the bounding-box semi-diagonal as a
            conservative fallback.
        """
        A = self._equations[:, :-1]      # (n_faces, ndim), unit normals
        b = self._equations[:, -1]       # (n_faces,)
        n = self.ndim

        # Decision variables: [x_0, x_1, ..., x_{n-1}, r].
        # Objective: maximise r → minimise -r.
        c = np.zeros(n + 1)
        c[-1] = -1.0

        # Constraints: a_i^T x + r <= -b_i  (since ||a_i|| = 1).
        A_ub = np.hstack([A, np.ones((A.shape[0], 1))])
        b_ub = -b

        # Bounds: x_i free, r >= 0.
        bounds = [(None, None)] * n + [(0.0, None)]

        try:
            res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds,
                          method="highs")
            if res.success and res.x[-1] > 0:
                return float(res.x[-1])
        except Exception:
            pass

        # Fallback: bbox semi-diagonal in normalised space.
        spans = (self._pts_norm.max(axis=0)
                 - self._pts_norm.min(axis=0)) / 2
        return float(np.linalg.norm(spans))

    def is_inside(self, N, Mx, My=0.0):
        """
        Check whether a point lies inside the resistance domain.

        Parameters
        ----------
        N : float
            Axial force [N].
        Mx : float
            Bending moment about *x* [N·mm].
        My : float, optional
            Bending moment about *y* [N·mm]. Default 0.

        Returns
        -------
        bool
        """
        # Hull is in normalised coordinates → map the query point
        # through the same transform before testing the half-spaces.
        p = self._to_norm(self._make_point(N, Mx, My))
        return bool(np.all(
            self._equations[:, :-1] @ p + self._equations[:, -1] <= 1e-6
        ))

    # ------------------------------------------------------------------
    #  Ray-cast engine (shared by eta_norm and eta_path)
    #
    #  Operates on ``self._equations``, which describes the hull in
    #  the *normalised* coordinate system.  Callers must pass points
    #  already mapped through :meth:`_to_norm`.
    # ------------------------------------------------------------------

    def _ray_eta(self, base, target):
        r"""
        Cast a ray from *base* through *target* and return :math:`\eta`.

        .. math::

            \eta = \frac{|\mathbf{T} - \mathbf{B}|}
                        {|\mathbf{R} - \mathbf{B}|}

        where :math:`\mathbf{R}` is the **first** intersection of the
        ray with the hull boundary in the direction from *base* toward
        *target*.

        Parameters
        ----------
        base : numpy.ndarray
        target : numpy.ndarray

        Returns
        -------
        float
            :math:`\eta`.  ``0.0`` if *target* coincides with *base*
            and is inside; ``inf`` if outside and ray does not hit the
            hull.
        """
        return ray_eta(self._equations, base, target, 1e-12)

    def boundary_point_along_ray(self, N, Mx, My=0.0):
        r"""
        Point where the ray from the origin through a demand leaves the hull.

        The ray is cast from the origin :math:`\mathbf{B} = \mathbf{0}`
        through the demand :math:`\mathbf{T}`.  With :math:`\mathbf{R}`
        the exit point of that ray from the hull,

        .. math::

            \eta = \frac{|\mathbf{T}|}{|\mathbf{R}|}
            \qquad\Longrightarrow\qquad
            \mathbf{R} = \frac{\mathbf{T}}{\eta}.

        The normalisation applied by :meth:`_to_norm` is a diagonal
        linear map that fixes the origin, so it rescales
        :math:`\mathbf{T}` and :math:`\mathbf{R}` by the same factors
        and the ratio :math:`\eta` -- hence the relation above -- holds
        unchanged in the raw :math:`(N, M_x, M_y)` coordinates.

        Parameters
        ----------
        N : float
            Axial force [N].
        Mx : float
            Bending moment about *x* [N·mm].
        My : float, optional
            Bending moment about *y* [N·mm].  Ignored by a 2-D hull
            (uniaxial domain); it is then returned **unchanged**, not
            rescaled, because the hull carries no information about it.

        Returns
        -------
        dict
            ``{"N", "Mx", "My", "eta"}``: the boundary point in raw
            units [N, N·mm] and the ray utilisation :math:`\eta` of
            the demand.  Valid for a demand inside the hull as well
            (:math:`\eta \le 1`, so :math:`\mathbf{R}` lies beyond it).

        Raises
        ------
        ValueError
            If the origin is not inside the hull: the ray then has an
            entry and an exit, :meth:`_ray_eta` returns the nearest
            positive crossing, and that is not necessarily the exit.
            Also if the demand coincides with the origin (direction
            undefined) or if the ray meets no face (:math:`\eta`
            non-finite).  Nothing is substituted in any of these cases.

        Notes
        -----
        The hull is the convex envelope of the sampled domain.  A point
        on its boundary is therefore **not guaranteed** to be an
        attainable strain state of the section: where the true domain
        is not convex, or is coarsely sampled, the hull lies outside
        it.  Callers that need a strain state at :math:`\mathbf{R}`
        must check that the solver converges there and must report it
        when it does not.
        """
        if not self.is_inside(0.0, 0.0, 0.0):
            raise ValueError(
                "boundary_point_along_ray: the origin is not inside the "
                "resistance hull, so the exit point of a ray cast from "
                "it is not defined by the nearest-crossing rule.")
        p = self._to_norm(self._make_point(N, Mx, My))
        eta = self._ray_eta(np.zeros_like(p), p)
        if eta == 0.0:
            raise ValueError(
                "boundary_point_along_ray: the demand coincides with the "
                "origin; the ray direction is undefined.")
        if not np.isfinite(eta):
            raise ValueError(
                "boundary_point_along_ray: the ray through the demand "
                "meets no face of the hull (eta is not finite).")
        R_N, R_Mx = N / eta, Mx / eta
        R_My = My / eta if self.ndim == 3 else float(My)
        return {"N": float(R_N), "Mx": float(R_Mx),
                "My": float(R_My), "eta": float(eta)}

    # ------------------------------------------------------------------
    #  Public η methods
    #
    #  All 3-D metrics operate in the anisotropy-corrected normalised
    #  coordinate system (axis-isotropic bounding box).  Five
    #  geometric primitives, five independent answers:
    #
    #    eta_norm          — alpha formulation: linear distance from
    #                        the demand to the boundary, normalised
    #                        by D_max.  A true distance.
    #
    #    eta_norm_beta     — composite ratio F_SU / (F_SU + d_min).
    #                        Sensitivity of the demand to a small
    #                        perturbation, weighted by its magnitude.
    #
    #    eta_norm_ray      — ray-cast from the origin to the demand:
    #                        proportional growth of all three force
    #                        components.
    #
    #    eta_path_norm_ray — ray-cast from the previous stage's
    #                        cumulative demand to the current one:
    #                        directional consumption along the
    #                        actual load path.
    #
    #    eta_path_norm_beta — composite ratio L / (L + d_seg) along
    #                        the stage segment B->T.  Path analogue
    #                        of eta_norm_beta: stage sensitivity in
    #                        proportion to its own magnitude.
    # ------------------------------------------------------------------

    def eta_norm(self, N, Mx, My=0.0):
        r"""
        Minimum-distance utilization ratio (alpha formulation).

        Computed in anisotropy-corrected normalised space, where the
        resistance domain has an isotropic bounding box.  The metric
        is the euclidean distance from the demand to the nearest
        face of the boundary, expressed as a fraction of the
        Chebyshev radius :math:`D_{\max}` of the domain (the radius
        of the largest sphere that fits inside the domain):

        .. math::

            \mathbf{S}_u
              &= (N\cdot u_x,\; M_x,\; M_y\cdot v_y),

            d_{\min}
              &= \min_{\text{faces}}
                 \big| \mathbf{n}^\top \mathbf{S}_u + d \big|,

            \eta_{\text{norm}}
              &= 1 - \frac{d_{\min}}{D_{\max}}
                 \quad \text{(if interior)},

            \eta_{\text{norm}}
              &= 1 + \frac{d_{\min}}{D_{\max}}
                 \quad \text{(if exterior)}.

        Geometrically, :math:`\eta_{\text{norm}}` answers
        "what fraction of the available reserve has the demand
        consumed in the *worst* direction?"  Reading:

        - :math:`\eta_{\text{norm}} = 0` — demand at the Chebyshev
          centre of the domain (the geometric "deepest" point).
        - :math:`\eta_{\text{norm}} = 1` — demand exactly on the
          boundary.
        - :math:`\eta_{\text{norm}} > 1` — demand outside, with the
          excess proportional to the penetration depth.

        Linear and monotone in distance to the boundary, with no
        dependence on :math:`|OS|`: this is the sense in which the
        metric is a "true distance" rather than a composite ratio.

        **A depth index, not a utilisation** (Phase 46 E-3, REVIEW_02
        R-41): it measures how deep the demand lies in the domain,
        relative to the deepest point, not how much of the capacity a
        load consumes from the unloaded state.  At zero load it is
        generally not 0 (0.50 on the ellipsoid of the review probe
        ``v01``), at the centre it is 0, and along a load path from the
        origin it need not grow.  The verdict does not read it apart from
        the other metrics (D1(i)); a utilisation from a declared
        reference state is deferred (D1(iv)).

        The formula above for :math:`d_{\min}` holds inside.  Outside,
        :math:`d_{\min}` is the exact distance from the polytope
        (:func:`hull_distance`, Phase 46 E-1): the nearest plane
        under-reads it near edges and vertices (REVIEW_02 R-2).

        Parameters
        ----------
        N, Mx, My : float
            Demand forces [N, N·mm].

        Returns
        -------
        float
        """
        p = self._to_norm(self._make_point(N, Mx, My))
        d_min, is_inside = self._boundary_distance(p)

        D_max = self._D_max
        if D_max <= 0:
            return float("inf")

        if is_inside:
            return 1.0 - d_min / D_max
        return 1.0 + d_min / D_max

    def _boundary_distance(self, p):
        r"""
        ``(d, inside)``: distance of the normalised point *p* from the
        boundary.  Inside, the minimum over the facet planes (for a convex
        hull it is the exact distance; unchanged since Phase 9).  Outside,
        the exact distance from the polytope (Phase 46 E-1, REVIEW_02 R-2):
        the nearest-plane distance under-reads it near edges and vertices,
        and it is not monotone in the exceedance.
        """
        signed = self._equations[:, :-1] @ p + self._equations[:, -1]
        if np.all(signed <= 1e-6):
            return float(np.min(np.abs(signed))), True
        return hull_distance(self.hull, p), False

    def eta_norm_beta(self, N, Mx, My=0.0):
        r"""
        Composite-ratio utilization (beta formulation).

        Same anisotropy-corrected normalised space as
        :meth:`eta_norm`, but combines the demand norm and the
        face-distance into a single ratio:

        .. math::

            \mathbf{S}_u
              &= (N\cdot u_x,\; M_x,\; M_y\cdot v_y),

            F_{SU}
              &= \lVert \mathbf{S}_u \rVert,

            d_{\min}
              &= \min_{\text{faces}}
                 \big| \mathbf{n}^\top \mathbf{S}_u + d \big|,

            \eta_{\text{norm,\beta}}
              &= \frac{F_{SU}}{F_{SU} + d_{\min}}
                 \quad \text{(if interior)},

            \eta_{\text{norm,\beta}}
              &= \frac{F_{SU}}{F_{SU} - d_{\min}}
                 \quad \text{(if exterior)}.

        Notes
        -----
        :math:`\mathbf{S}_u` is taken from the reference
        (:attr:`eta_reference`: the origin, or the domain centroid when
        the origin is outside, Phase 46 E-2) and :math:`d_{\min}` is
        exact outside (E-1).  :math:`F_{SU} \le d_{\min}` outside raises
        :class:`NotComputable`.

        This metric is **not** a distance.  It is a composite ratio
        whose value depends both on the demand's position relative
        to the boundary and on its position relative to the
        coordinate origin.  For a fixed face-distance :math:`d_{\min}`,
        the metric grows with :math:`F_{SU}` — so demands far from
        the origin get larger values than demands close to the
        origin even at the same boundary distance.

        The semantic reading is "load-amplification sensitivity":
        if you perturb the demand by a small absolute amount, the
        metric estimates how big that perturbation is *in proportion
        to the magnitude of the demand itself*.  This is not the
        same question as "how close is the demand to failure", which
        is what :meth:`eta_norm` answers.  Both metrics are
        legitimate; they answer different questions and a strict
        ordering between them does not exist in general.

        Equivalent or near-equivalent formulations are documented in
        commercial reinforced-concrete analysis tools, so this
        metric is also useful for cross-software validation.

        Parameters
        ----------
        N, Mx, My : float
            Demand forces [N, N·mm].

        Returns
        -------
        float
            ``0.0`` if the demand coincides with the origin.
        """
        p = self._to_norm(self._make_point(N, Mx, My))
        # F from the reference (origin, or centroid if the origin is
        # outside: R-7); d is the exact distance (E-1).
        F_SU = float(np.linalg.norm(p - self._ref))
        if F_SU < 1e-12:
            return 0.0

        d_min, is_inside = self._boundary_distance(p)

        if is_inside:
            return F_SU / (F_SU + d_min)
        # With an interior reference F > d always holds outside; if the
        # numbers say otherwise there is no ratio (never inf, never < 0).
        if F_SU - d_min <= 0:
            raise NotComputable(
                f"the demand's distance from the domain ({d_min:.6g}) is "
                f"not below its distance from the reference "
                f"({F_SU:.6g}), so F/(F - d) has no value")
        return F_SU / (F_SU - d_min)

    def eta_norm_ray(self, N, Mx, My=0.0):
        r"""
        Radial-growth utilization ratio: ray-cast from the origin.

        Same anisotropy-corrected normalised space as
        :meth:`eta_norm`, but uses the ray-cast primitive instead of
        the sphere-based distance:

        .. math::

            \eta_{\text{norm,ray}}
              = \frac{|\mathbf{S}_u|}{|\mathbf{R}_u|}

        where :math:`\mathbf{R}_u` is the first hit of the ray
        :math:`O \to \mathbf{S}_u` with the hull boundary.

        Geometrically, this metric answers "if I scale the demand
        proportionally in all three components, when does it exit
        the domain?".  This is the right question for proportional
        load amplification (overall load factor analyses).

        Note
        ----
        Unlike :meth:`eta_norm`, this metric **does not** satisfy
        :math:`\eta \le \eta_{\text{2D}}` in general.  The two
        metrics measure different geometric quantities and neither
        dominates the other.  For a worst-case verification, the
        governing :math:`\eta` is the maximum across all enabled
        metrics — :meth:`eta_norm` and :meth:`eta_norm_ray` are
        complementary, not redundant.

        Parameters
        ----------
        N, Mx, My : float
            Demand forces [N, N·mm].

        Returns
        -------
        float
        """
        target = self._to_norm(self._make_point(N, Mx, My))
        return self._ray_eta(self._ref, target)      # R-7 reference

    def eta_path_norm_ray(self, N_base, Mx_base, My_base,
                          N_target, Mx_target, My_target):
        r"""
        Path-based utilization ratio: ray-cast from an arbitrary
        base point to the target, in anisotropy-corrected
        normalised space.

        .. math::

            \eta_{\text{path,norm,ray}}
              = \frac{|\mathbf{T}_u - \mathbf{B}_u|}
                     {|\mathbf{R}_u - \mathbf{B}_u|}

        where :math:`\mathbf{B}_u` and :math:`\mathbf{T}_u` are the
        base and target mapped through the same anisotropy
        correction as :meth:`eta_norm`, and :math:`\mathbf{R}_u` is
        the first hit of the segment with the boundary.

        Used by staged combinations: the base is the cumulative
        demand at the previous stage, the target the cumulative
        demand at the current stage.  The ray direction is the
        actual load path between the two stages — taking the ray
        from the origin would not represent the physical history
        of the structure.

        Parameters
        ----------
        N_base, Mx_base, My_base : float
            Base point [N, N·mm].
        N_target, Mx_target, My_target : float
            Target point [N, N·mm].

        Returns
        -------
        float
        """
        base = self._to_norm(
            self._make_point(N_base, Mx_base, My_base))
        target = self._to_norm(
            self._make_point(N_target, Mx_target, My_target))
        self._require_base_inside(base)
        return self._ray_eta(base, target)

    def _require_base_inside(self, base):
        r"""R-7 rule 2 (D1(iii)): a path metric from a base outside the
        domain is not computable -- the previous stage already fails, and
        its verdict says so."""
        if not self._inside_norm(base):
            raise NotComputable("base_outside")

    def _segment_to_hull_min_distance(self, base, target):
        r"""
        Minimum (signed) distance between the segment
        :math:`B \to T` and the boundary of the normalised hull.

        For each face :math:`a_i^\top x + b_i \le 0` of the hull
        (with :math:`\|a_i\| = 1`), the signed distance from a
        point :math:`x` to the face is :math:`-(a_i^\top x + b_i)`
        (positive = inside, negative = outside).  Along the segment
        :math:`x(t) = B + t(T - B)`, :math:`t \in [0,1]`, the signed
        distance is **affine** in :math:`t`, so it attains its
        minimum at one of the endpoints.

        The metric returned is

        .. math::

            d_{\min,\text{seg}} =
            \min_{i,\,t\in\{0,1\}}
            \big(-(a_i^\top x(t) + b_i)\big),

        i.e. the minimum signed distance over both endpoints and
        all faces.  When :math:`d_{\min,\text{seg}} > 0` the entire
        segment is interior to the hull; when :math:`< 0` at least
        one endpoint is outside.

        Cost is :math:`O(n_{\text{faces}})`.

        Parameters
        ----------
        base, target : numpy.ndarray
            Segment endpoints in normalised coordinates.

        Returns
        -------
        float
            Minimum signed distance of the segment from the
            boundary, in the units of the normalised space.
        """
        A = self._equations[:, :-1]      # unit normals
        b = self._equations[:, -1]
        # Signed distance at each endpoint, for each face.
        s_base = A @ base + b            # negative = inside
        s_target = A @ target + b
        # Inside-distance (positive when inside): -s.
        # The minimum along the segment for a given face is the min
        # of the two endpoint values, since the function is affine.
        d_along_face = np.minimum(-s_base, -s_target)
        # Across all faces, take the minimum (= worst clearance).
        return float(np.min(d_along_face))

    def eta_path_norm_beta(self, N_base, Mx_base, My_base,
                            N_target, Mx_target, My_target):
        r"""
        Path-based composite-ratio utilization (staged beta).

        The staged analogue of :meth:`eta_norm_beta`: combines the
        magnitude of the path increment with the path's clearance
        from the boundary, both in anisotropy-corrected normalised
        space.

        .. math::

            \mathbf{B}_u, \mathbf{T}_u
              &= \text{base, target in normalised coords},

            L
              &= \lVert \mathbf{T}_u - \mathbf{B}_u \rVert,

            d_{\min,\text{seg}}
              &= \text{min signed distance of segment } B_u \to T_u
                 \text{ from the boundary},

            \eta_{\text{path,norm,\beta}}
              &= \frac{L}{L + d_{\min,\text{seg}}}
                 \quad \text{(segment interior)},

            \eta_{\text{path,norm,\beta}}
              &= \frac{L}{L - |d_{\min,\text{seg}}|}
                 \quad \text{(segment crosses or beyond boundary)}.

        Geometric reading: for a *staged* increment of magnitude
        :math:`L`, the metric reports how close the path approaches
        the boundary in proportion to its own size.

        - Small increment in a region already near the boundary
          (gravity stage already saturated, mild seismic
          increment): :math:`L` small, :math:`d_{\min,\text{seg}}`
          small → metric close to 1.  Correctly flags that the
          structure is critical despite the small new load.
        - Large increment far from the boundary: :math:`L` large,
          :math:`d_{\min,\text{seg}}` large → metric moderate.
          Significant load consumption in safe zone.
        - Large increment that approaches the boundary: both
          :math:`L` and the closeness contribute → metric close
          to 1.  Stage near saturation.

        Useful in seismic verification when the gravity stage is
        applied first and the seismic increment is the second
        stage: this metric distinguishes "structure already at
        the limit for gravity" from "increment large in the
        seismic direction".

        Parameters
        ----------
        N_base, Mx_base, My_base : float
            Base (cumulative previous stage) in [N, N·mm].
        N_target, Mx_target, My_target : float
            Target (cumulative current stage) in [N, N·mm].

        Returns
        -------
        float
        """
        base = self._to_norm(
            self._make_point(N_base, Mx_base, My_base))
        target = self._to_norm(
            self._make_point(N_target, Mx_target, My_target))
        self._require_base_inside(base)

        L = float(np.linalg.norm(target - base))
        if L < 1e-12:
            # Zero-length segment: collapses to point β.
            return self.eta_norm_beta(N_target, Mx_target, My_target)

        d_seg = self._segment_to_hull_min_distance(base, target)
        if d_seg >= 0.0:
            return L / (L + d_seg)
        denom = L - abs(d_seg)
        if denom <= 0:
            return float("inf")
        return L / denom


# ==================================================================
#  MxMyContour — 2-D contour at fixed N
# ==================================================================

class MxMyContour:
    r"""
    Mx-My interaction contour at a fixed axial force.

    Wraps a 2-D ConvexHull in :math:`(M_x, M_y)` space and provides
    a ray-cast method for :math:`\eta_{\text{2D}}`.

    Parameters
    ----------
    mx_my_data : dict
        Output of :meth:`NMDiagram.generate_mx_my`.  Must contain
        ``Mx`` [N·mm], ``My`` [N·mm]; ``hull_Mx`` / ``hull_My``, when
        present, are used in their place.

    Attributes
    ----------
    N_fixed : float
        The axial force [N] at which this contour was generated.
    hull : scipy.spatial.ConvexHull
    """

    def __init__(self, mx_my_data):
        # The hull's own vertices when the generator gives them (Phase
        # 45 G-2): the resampled ``Mx``/``My`` polygon is inscribed in
        # the hull and under-reads it between its points.
        Mx = mx_my_data.get("hull_Mx", mx_my_data["Mx"])
        My = mx_my_data.get("hull_My", mx_my_data["My"])
        self.N_fixed = mx_my_data.get("N_fixed_kN", 0.0) * 1e3
        pts = np.column_stack([Mx, My])
        self.hull = ConvexHull(pts)
        self._equations = self.hull.equations
        # Phase 46 E-2 (R-7): eta_2D measures from the origin when it is
        # inside the contour, else from the contour's area centroid.
        self._origin_inside = self.is_inside(0.0, 0.0)
        self._ref = _interior_reference(self.hull, self._origin_inside)

    @property
    def eta_reference(self):
        r"""``'origin'`` or ``'domain_centroid'``: where :meth:`eta_2D`
        measures from (see :attr:`DomainChecker.eta_reference`)."""
        return "origin" if self._origin_inside else "domain_centroid"

    def _ray_eta_2d(self, base_mx, base_my, target_mx, target_my):
        r"""
        2-D ray-cast from (base_mx, base_my) through (target_mx,
        target_my) to the Mx-My contour.

        Parameters
        ----------
        base_mx, base_my : float
            Base point in Mx-My space [N·mm].
        target_mx, target_my : float
            Target point in Mx-My space [N·mm].

        Returns
        -------
        float
            :math:`\eta`.
        """
        base = np.array([base_mx, base_my], dtype=float)
        target = np.array([target_mx, target_my], dtype=float)
        return ray_eta(self._equations, base, target, 1e-6)

    def is_inside(self, Mx, My):
        """
        Check whether a point lies inside the Mx-My contour.

        Parameters
        ----------
        Mx, My : float
            Moment components [N·mm].

        Returns
        -------
        bool
        """
        p = np.array([Mx, My], dtype=float)
        return bool(np.all(
            self._equations[:, :-1] @ p + self._equations[:, -1] <= 1e-6
        ))

    def eta_2D(self, Mx, My):
        r"""
        :math:`\eta_{\text{2D}}`: ray from origin to demand in the
        :math:`M_x`-:math:`M_y` plane.

        Parameters
        ----------
        Mx, My : float
            Demand moments [N·mm].

        Returns
        -------
        float
        """
        return self._ray_eta_2d(*self._ref, Mx, My)

    def eta_path_2D(self, Mx_base, My_base, Mx_target, My_target):
        r"""
        :math:`\eta_{\text{path,2D}}`: ray from base to target in the
        :math:`M_x`-:math:`M_y` plane.

        Parameters
        ----------
        Mx_base, My_base : float
            Base moments [N·mm].
        Mx_target, My_target : float
            Target moments [N·mm].

        Returns
        -------
        float
        """
        if not self.is_inside(Mx_base, My_base):
            raise NotComputable("base_outside")    # R-7 rule 2
        return self._ray_eta_2d(Mx_base, My_base, Mx_target, My_target)


# ==================================================================
#  VerificationEngine — flag-driven orchestrator
# ==================================================================

class VerificationEngine:
    r"""
    Top-level orchestrator for demand verification.

    Resolves demands, combinations and envelopes, computes all
    enabled :math:`\eta` types, and manages a cache of
    :class:`MxMyContour` instances for the N-levels actually needed.

    Parameters
    ----------
    nm_3d : dict
        3-D point cloud from :meth:`NMDiagram.generate_biaxial`
        (or uniaxial :meth:`~NMDiagram.generate` fallback).
    nm_gen : NMDiagram
        Generator instance for on-demand Mx-My contour production.
    output_flags : dict
        Parsed output block from YAML.  Expected keys:

        Point metrics (4):

        - ``eta_norm`` (bool, default ``True``).  Linear distance
          to the boundary, expressed as a fraction of the Chebyshev
          radius of the normalised domain.  The principal 3-D
          metric: a true geometric distance, monotone in the
          demand's proximity to the boundary.
        - ``eta_norm_beta`` (bool, default ``True``).  Composite
          ratio :math:`F_{SU}/(F_{SU}+d_{\min})`.  Sensitivity of
          the demand to small perturbations, weighted by its
          magnitude.  Useful for cross-software validation.
        - ``eta_norm_ray`` (bool, default ``False``).  Ray-cast
          from the origin in the same normalised space.  Answers
          "proportional load amplification": when does the demand
          exit if all components scale equally?
        - ``eta_2D`` (bool, default ``False``).  Ray-cast in the
          :math:`(M_x, M_y)` plane at the demand's :math:`N`.
          Flexural verification at fixed axial force.  Requires a
          biaxial section.

        Path metrics (3, for staged combinations):

        - ``eta_path`` (bool, default ``False``).  3-D ray-cast in
          normalised space, from the cumulative previous-stage
          demand to the cumulative current-stage demand.  Stored
          under the key ``eta_path_norm_ray`` in per-stage results.
        - ``eta_path_norm_beta`` (bool, default ``False``).
          Composite-ratio analogue of ``eta_norm_beta`` along the
          stage segment :math:`B \to T`: :math:`L/(L+d_{seg})`,
          where :math:`L = |T-B|` and :math:`d_{seg}` is the
          minimum signed distance of the segment from the boundary.
          Useful in seismic verification with staged gravity:
          flags "structure already at the limit before the
          increment" distinctly from ``eta_path_norm_ray``.
        - ``eta_path_2D`` (bool, default ``False``).  2-D variant
          on the :math:`M_x`-:math:`M_y` contour at cumulative
          :math:`N`.  Skipped when the axial-force change between
          stages exceeds ``delta_N_tol``.

        Other:

        - ``delta_N_tol`` (float, default ``0.03``)
        - ``n_angles_mx_my`` (int, default ``72``)

        Each metric answers a distinct geometric question; no strict
        ordering between them holds in general.  All enabled metrics
        contribute to ``verified``, ``eta_max`` and
        ``eta_governing``: pass/fail is decided by the worst of the
        enabled metrics.

        Any other key in ``output_flags`` is silently ignored,
        including the legacy ``eta_3D`` flag which has been removed
        in v0.3.
    n_points : int, optional
        Resolution passed to ``generate_mx_my``. Default 200.
    staged_manager : StagedDomainManager or None, optional
        Phase-3 driver for section-state evolution across stages.
        ``None`` (default) keeps the legacy single-domain behaviour.
        When supplied, staged combinations rebuild/reuse a resistance
        domain per section state (keyed by the capacity state hash) and
        reset the demand path on every hash change.  A run of
        consecutive same-hash stages — e.g. seismic on the in-service
        section — keeps the path rays continuous and reproduces the
        legacy staged behaviour exactly.
    """

    def __init__(self, nm_3d, nm_gen, output_flags, n_points=200,
                 staged_manager=None):
        self.domain = DomainChecker(nm_3d)
        self.nm_gen = nm_gen
        self.n_points = n_points

        # Phase-3 staged section-state evolution.  When ``None`` the
        # engine behaves exactly as pre-Phase-3: a single fixed domain
        # (``self.domain``) for every stage.  When a
        # :class:`~gensec.solver.section_state.StagedDomainManager` is
        # supplied, each stage is verified against the resistance
        # domain of its own section state, and ``self.domain`` /
        # ``self._contour_cache`` are swapped per stage via
        # :meth:`_active_domain`.
        self.staged_manager = staged_manager

        # Parse flags with defaults.
        self.do_norm = output_flags.get("eta_norm", True)
        self.do_norm_beta = output_flags.get("eta_norm_beta", True)
        self.do_norm_ray = output_flags.get("eta_norm_ray", False)
        self.do_2D = output_flags.get("eta_2D", False)
        self.do_path = output_flags.get("eta_path_norm_ray", False)
        self.do_path_norm_beta = output_flags.get(
            "eta_path_norm_beta", False)
        self.do_path_2D = output_flags.get("eta_path_2D", False)
        self.delta_N_tol = float(output_flags.get("delta_N_tol", 0.03))
        self.n_angles = int(output_flags.get("n_angles_mx_my", 72))
        self.n_scan   = int(output_flags.get("n_scan_mx_my", 120))
        self.n_chi    = int(output_flags.get("n_chi_mx_my", 14))

        # Auto-disable 2-D contour operations when the resistance
        # domain is 2-D (uniaxial N-M only).  In that case every
        # Mx-My contour is degenerate (a single point or segment)
        # and QHull cannot build a 2-D convex hull.
        if self.domain.ndim == 2 and (self.do_2D or self.do_path_2D):
            import sys
            print("  INFO: eta_2D / eta_path_2D disabled — resistance "
                  "domain is 2-D (no My data): the section's "
                  "elements do not span both in-plane directions.",
                  file=sys.stderr)
            self.do_2D = False
            self.do_path_2D = False

        # Contour cache: N_level (float, in N) → MxMyContour or None.
        self._contour_cache = {}

        # Phase 40 (AUD-D-2, D0-3 (b)): the generator of the active
        # domain (swapped per stage by _active_domain), asked for the
        # attained moment at a demand's N.
        self._active_nm = nm_gen

    # ------------------------------------------------------------------
    #  Contour cache management
    # ------------------------------------------------------------------

    def _get_contour(self, N_fixed):
        r"""
        Return the :class:`MxMyContour` at *N_fixed*, generating it
        on demand and caching the result.

        If the contour is degenerate (e.g. at an extreme N near
        pure compression/tension where the cross-section collapses
        to a point), ``None`` is returned and cached so the
        expensive generation is not retried.

        Parameters
        ----------
        N_fixed : float
            Axial force [N].

        Returns
        -------
        MxMyContour or None
            ``None`` when the contour cannot be built (degenerate
            geometry at this N level).
        """
        return self._contour_and_reason(N_fixed)[0]

    def _contour_and_reason(self, N_fixed):
        r"""
        ``(contour, None)``, or ``(None, reason)`` when no contour exists
        at *N_fixed* (Phase 45 G-4, REVIEW_02 R-6: the reason is carried
        to the result, not dropped behind a ``None``).
        """
        from scipy.spatial import QhullError
        # Use a coarse key to avoid near-duplicate contours.
        key = round(N_fixed, 0)
        if key not in self._contour_cache:
            # The generator of the ACTIVE domain: the cache is swapped
            # per stage by _active_domain, and a stage's contour is its
            # own section's (Phase 45 G-2; it used to be the final one).
            mx_my_data = self._active_nm.generate_mx_my(
                N_fixed,
                n_angles=self.n_angles,
                n_points_per_angle=self.n_points,
                n_chi=self.n_chi,
                n_scan=self.n_scan,
            )
            if not np.isfinite(np.asarray(mx_my_data["Mx"], float)).all():
                entry = (None, mx_my_data.get("reason",
                                              "no admissible contour"))
            else:
                try:
                    entry = (MxMyContour(mx_my_data), None)
                except QhullError as exc:
                    entry = (None, f"degenerate contour: {exc}".split("\n")[0])
            self._contour_cache[key] = entry
        return self._contour_cache[key]

    # ------------------------------------------------------------------
    #  Demand resolution helpers
    # ------------------------------------------------------------------

    @staticmethod
    def resolve_ref(ref_name, demand_db, combination_results=None):
        r"""
        Look up a demand name and return the resolved force triple.

        Resolution order: ``demand_db`` first, then
        ``combination_results`` (using the combination resultant).

        Parameters
        ----------
        ref_name : str
        demand_db : dict
            ``{name: {"N": ..., "Mx": ..., "My": ...}}``.
        combination_results : dict or None
            ``{name: <combination result dict>}``.

        Returns
        -------
        tuple of float
            ``(N, Mx, My)`` in [N, N·mm, N·mm].

        Raises
        ------
        KeyError
            If *ref_name* is not found in either database.
        """
        if ref_name in demand_db:
            d = demand_db[ref_name]
            return d["N"], d["Mx"], d["My"]
        if combination_results and ref_name in combination_results:
            r = combination_results[ref_name]["resultant"]
            return r["N"], r["Mx"], r["My"]
        raise KeyError(
            f"Reference '{ref_name}' not found in demands or "
            f"combinations."
        )

    @staticmethod
    def resolve_components(components, demand_db):
        r"""
        Sum factored components into a single force triple.

        .. math::

            \mathbf{S} = \sum_i f_i \, \mathbf{d}_i

        Parameters
        ----------
        components : list of dict
            Each dict has ``ref`` (str) and optionally ``factor``
            (float, default 1.0).
        demand_db : dict
            ``{name: {"N": ..., "Mx": ..., "My": ...}}``.

        Returns
        -------
        dict
            ``{"N": float, "Mx": float, "My": float}`` in
            [N, N·mm, N·mm].
        """
        N_sum = 0.0
        Mx_sum = 0.0
        My_sum = 0.0
        for comp in components:
            ref = comp["ref"]
            f = float(comp.get("factor", 1.0))
            d = demand_db[ref]
            N_sum += f * d["N"]
            Mx_sum += f * d["Mx"]
            My_sum += f * d["My"]
        return {"N": N_sum, "Mx": Mx_sum, "My": My_sum}

    # ------------------------------------------------------------------
    #  Single-point η computation
    # ------------------------------------------------------------------

    def _compute_etas(self, N, Mx, My):
        r"""
        Compute all enabled :math:`\eta` for a single demand point
        (base = origin).

        Parameters
        ----------
        N, Mx, My : float
            Demand forces [N, N·mm].

        Returns
        -------
        dict
            Contains whichever of ``eta_norm``, ``eta_norm_beta``,
            ``eta_norm_ray``, ``eta_2D`` are enabled, plus
            ``inside`` and ``verified``.

        Notes
        -----
        Pass/fail (``verified``) is decided by the worst of the
        enabled metrics.  The four single-point metrics answer
        different geometric questions and are not redundant:

        - ``eta_norm`` (alpha) — fraction of the available reserve
          (Chebyshev radius) consumed by the demand in the worst
          direction.  Linear distance to the boundary.
        - ``eta_norm_beta`` — composite ratio
          :math:`F_{SU}/(F_{SU}+d_{\min})`.  Sensitivity of the
          demand to perturbations in proportion to its magnitude.
        - ``eta_norm_ray`` — ray-cast from the origin in the same
          normalised space.  Proportional load amplification.
        - ``eta_2D`` — ray-cast in the :math:`(M_x,M_y)` plane at
          fixed :math:`N`.  Flexural growth at fixed axial force.
        """
        # Phase 42 S-5 (REVIEW_02 R-5): on a 2-D domain the off-plane
        # moment is refused, not dropped.  Until then a triangle-meshed
        # or one-column section verified (N, Mx, My) as (N, Mx): a demand
        # at 3.8 times the biaxial capacity was reported verified.  A
        # non-finite component is not refused here: it makes the point
        # not verified, like any non-finite demand (S-1).
        if self.domain.ndim == 2:
            _inp, off, off_name = self.domain._in_plane(Mx, My)
            if np.isfinite(off) and off != 0.0:
                plane = "N-My" if off_name == "Mx" else "N-Mx"
                raise ValueError(
                    f"a demand with {off_name} = {off / 1e6:.6g} kNm "
                    f"cannot be checked on this resistance domain: it is "
                    f"two-dimensional ({plane}), so {off_name} would be "
                    f"dropped.  The domain is 2-D when the section's "
                    f"elements do not span both in-plane axes (one "
                    f"column or one row of points): there is no lever "
                    f"arm for {off_name}.")

        result = {}
        etas = []          # used for ``verified``

        if self.do_norm:
            _metric(result, etas, "eta_norm", self.domain.eta_norm, N, Mx, My)

        if self.do_norm_beta:
            _metric(result, etas, "eta_norm_beta", self.domain.eta_norm_beta,
                    N, Mx, My)

        if self.do_norm_ray:
            _metric(result, etas, "eta_norm_ray", self.domain.eta_norm_ray,
                    N, Mx, My)

        if self.do_norm_beta or self.do_norm_ray:
            # Phase 46 E-2 (R-7): where these two measure from.
            result["eta_reference"] = self.domain.eta_reference

        if self.do_2D:
            # Phase 45 G-4 (R-6): no contour at this N is "not
            # computable", said with its reason; the verdict reads it as
            # not verified (S-1).
            contour, why = self._contour_and_reason(N)
            if contour is not None:
                _metric(result, etas, "eta_2D", contour.eta_2D, Mx, My)
                result["eta_2D_reference"] = contour.eta_reference
            else:
                result["eta_2D"] = None
                result["eta_2D_not_computable"] = why
                etas.append(None)         # asked for, not computable

        result["inside"] = bool(self.domain.is_inside(N, Mx, My))
        # D0-3 (b): the hull may fill in a concavity of the domain.  A
        # demand inside the hull is verified only if some admissible
        # state attains its moment at its own N.
        convexity = None
        if result["inside"]:
            convexity = self._attained_check(N, Mx, My)
            if convexity is not None:
                result["convexity_verdict"] = convexity
        # Phase 42 S-1 (D1-i): the one verdict, from unrounded values.
        result["verified"] = issue_verdict(
            inside=result["inside"], etas=etas,
            attained_failure=convexity)
        return result

    def _attained_check(self, N, Mx, My):
        r"""
        ``None`` if an admissible state attains the demand's moment at
        its N, else the reason (Phase 40, AUD-D-2, D0-3 (b)).

        On a 3-D domain see :meth:`_attained_check_3d`.  On a 2-D
        one, first the domain's own cloud: its points are admissible
        states (Phase 40, AUD-D-1), so one in the same N slice
        (:data:`gensec.solver.convexity.BAND_FRAC` of the N range) with
        at least the demand's moment on that side settles it.  Else the
        attained moment at N is computed
        (:meth:`~gensec.solver.capacity.NMDiagram.attained_moment`) and
        a demand above it is not verified -- the hull fills in there.
        """
        from .convexity import ATTAINED_MARGIN_FRAC, BAND_FRAC
        dom = self.domain
        if self._active_nm is None:
            return None
        if dom.ndim == 3:
            return self._attained_check_3d(N, Mx, My)
        if dom.direction is None:
            return None
        M = Mx if dom.direction == 'x' else My
        side = 1 if M >= 0.0 else -1
        cloud = dom.cloud_NM
        band = BAND_FRAC * dom.N_range
        near = np.abs(cloud[:, 0] - N) <= band
        if near.any() and float((side * cloud[near, 1]).max()) >= side * M:
            return None
        # Resolution of the curvature sweep of attained_moment: a demand
        # within it of the attained moment is on the boundary, not in a
        # filled-in region.
        M_ref = float(np.abs(cloud[:, 1]).max())
        margin = ATTAINED_MARGIN_FRAC * M_ref
        att = self._active_nm.attained_moment(N, dom.direction, side)
        if att is not None and att + margin >= side * M:
            return None
        if att is None:
            return (f"not verified: inside the convex hull, but no "
                    f"admissible state was found at N = {N / 1e3:.3f} kN; "
                    f"the hull may fill in a region of the domain no "
                    f"state carries")
        return (f"not verified: domain not convex at N = {N / 1e3:.3f} "
                f"kN -- the largest moment an admissible state attains "
                f"there is {side * att / 1e6:.3f} kNm, the demand "
                f"{M / 1e6:.3f} kNm lies in the region the convex hull "
                f"fills in (hull overestimate here at least "
                f"{100 * (side * M - att) / M_ref:.2f} % of M_ref "
                f"{M_ref / 1e6:.3f} kNm)")

    def _attained_check_3d(self, N, Mx, My):
        r"""
        The attained check on a 3-D domain (Phase 45 G-2, REVIEW_02
        R-12; D0-3 (c)).

        The domain is read as a stack of N slices: the slice at the
        demand's N is the Mx-My contour of the admissible states at that
        N (:meth:`_contour_and_reason`, the contour of ``eta_2D``),
        convex within the slice, while the stack need not be convex
        across N.  The 3-D hull fills in a concavity in N (the strand
        slab of R-12 under tension: the hull verified a demand 0.4 %
        above the largest moment any state attains there); the slice
        does not.  A demand whose moment exceeds the slice's radius in
        its own direction by more than
        :data:`~gensec.solver.convexity.ATTAINED_MARGIN_FRAC` of that
        radius (the resolution of the sweep) is not verified.
        """
        from .convexity import ATTAINED_MARGIN_FRAC, BAND_FRAC
        m = float(np.hypot(Mx, My))
        if m == 0.0:
            return None         # a demand inside the hull at N, with no moment
        # The cloud first: the curvatures of its points near N, solved
        # again at N itself, are admissible states of the slice, so a
        # demand inside their Mx-My hull is carried (one Newton solve,
        # against the sweep the contour costs).
        pl = self.domain.cloud_planes
        if pl is not None:
            near = pl[np.abs(pl[:, 0] - N) <= 10 * BAND_FRAC
                      * self.domain.N_range]
            mx, my = self._active_nm.attained_points(
                N, near[:, 2], near[:, 3], eps0_init=near[:, 1])
            if mx.size >= 3:
                from scipy.spatial import QhullError
                try:
                    eq = ConvexHull(np.column_stack([mx, my])).equations
                except QhullError:
                    eq = None
                if eq is not None:
                    tol = 1e-9 * float(np.hypot(mx, my).max())
                    if np.all(eq[:, :2] @ (Mx, My) + eq[:, 2] <= tol):
                        return None
        contour, why = self._contour_and_reason(N)
        if contour is None:
            pts = self.domain.hull.points
            m_ref = float(np.hypot(pts[:, 1], pts[:, 2] / self.domain._v_y
                                   ).max())
            if m <= ATTAINED_MARGIN_FRAC * m_ref:
                return None
            return (f"not verified: inside the convex hull, but no Mx-My "
                    f"contour of admissible states exists at N = "
                    f"{N / 1e3:.3f} kN ({why}); the hull may fill in a "
                    f"region of the domain no state carries")
        e = contour.eta_2D(Mx, My)
        if m == 0.0 or e <= 1.0 + ATTAINED_MARGIN_FRAC:
            return None
        # m / e is the reach along the demand's direction only when the
        # slice's eta is measured from the origin (Phase 46 E-2).
        reach = (f"reach {m / e / 1e6:.3f} kNm in the demand's direction"
                 if contour.eta_reference == "origin" else
                 "do not include the zero moment (slice eta measured from "
                 "its centroid)")
        return (f"not verified: domain not convex at N = {N / 1e3:.3f} "
                f"kN -- the admissible states there {reach}, the "
                f"demand {m / 1e6:.3f} kNm lies in the region the convex "
                f"hull fills in (slice eta {e:.4f})")

    # ------------------------------------------------------------------
    #  Public: check a single demand
    # ------------------------------------------------------------------

    def check_demand(self, demand):
        r"""
        Verify a single demand point.

        Parameters
        ----------
        demand : dict
            ``{"name": str, "N": float, "Mx": float, "My": float}``.

        Returns
        -------
        dict
            Verification result with forces in kN/kN·m, enabled η
            values, ``inside``, ``verified``.
        """
        N, Mx, My = demand["N"], demand["Mx"], demand["My"]
        result = {
            "name": demand["name"],
            "N_kN": round(N / 1e3, 2),
            "Mx_kNm": round(Mx / 1e6, 4),
            "My_kNm": round(My / 1e6, 4),
        }
        try:
            result.update(self._compute_etas(N, Mx, My))
        except ValueError as exc:
            raise ValueError(f"demand {demand['name']!r}: {exc}") from exc
        return result

    def check_demands(self, demands):
        """
        Batch verification of demand points.

        Parameters
        ----------
        demands : list of dict

        Returns
        -------
        list of dict
        """
        return [self.check_demand(d) for d in demands]

    # ------------------------------------------------------------------
    #  Public: check a combination
    # ------------------------------------------------------------------

    def check_combination(self, combo, demand_db):
        r"""
        Verify a combination (simple or staged).

        For a **simple** combination (``components`` only), computes the
        factored resultant and returns :math:`\eta_{\text{3D}}` and
        :math:`\eta_{\text{2D}}` from the origin.

        For a **staged** combination, accumulates stages sequentially.
        Stage 0 is verified from the origin.  Stage :math:`k > 0` is
        verified from the cumulative point of stage :math:`k-1`:

        .. math::

            \eta_{\text{path},k}
            = \frac{|\mathbf{S}_k - \mathbf{S}_{k-1}|}
                   {|\mathbf{R} - \mathbf{S}_{k-1}|}

        :math:`\eta_{\text{path,2D}}` is computed only if the axial
        force jump satisfies:

        .. math::

            \frac{|N_{S_k} - N_{S_{k-1}}|}{N_{Rd,\max} - N_{Rd,\min}}
            < \delta_N

        Parameters
        ----------
        combo : dict
            Parsed combination spec with ``name`` and either
            ``components`` or ``stages``.
        demand_db : dict
            ``{name: {"N": ..., "Mx": ..., "My": ...}}``.

        Returns
        -------
        dict
            Structured result per §6 of the v2.1 spec.
        """
        name = combo["name"]

        if "stages" in combo:
            return self._check_staged(name, combo["stages"], demand_db)

        # Simple combination: flat factored sum.
        resultant = self.resolve_components(combo["components"],
                                            demand_db)
        N, Mx, My = resultant["N"], resultant["Mx"], resultant["My"]

        etas_dict = self._compute_etas(N, Mx, My)
        result = {
            "name": name,
            "type": "simple",
            "resultant": {
                "N_kN": round(N / 1e3, 2),
                "Mx_kNm": round(Mx / 1e6, 4),
                "My_kNm": round(My / 1e6, 4),
                "N": N, "Mx": Mx, "My": My,
            },
        }
        result.update(etas_dict)
        return result

    @contextlib.contextmanager
    def _active_domain(self, bundle):
        r"""
        Temporarily point ``self.domain`` and ``self._contour_cache``
        at *bundle* for the duration of a ``with`` block.

        This lets every existing metric method (:meth:`_compute_etas`,
        :meth:`_get_contour`, the ``domain.eta_path_*`` calls) operate
        on a stage-specific resistance domain **without changing their
        signatures**.  When *bundle* is ``None`` (legacy / static
        engine) the context is a no-op, so the swap never perturbs the
        single-domain code path and the staged output stays bit-
        identical to the pre-Phase-3 behaviour.

        Parameters
        ----------
        bundle : DomainBundle or None

        Notes
        -----
        The save/restore is synchronous and single-threaded; the
        previous domain is always restored in ``finally``.  A future
        parallel/re-entrant driver should switch to passing the domain
        explicitly instead of mutating ``self`` (see the design note on
        domain-swap vs parametrization).
        """
        if bundle is None:
            yield
            return
        prev_domain = self.domain
        prev_cache = self._contour_cache
        prev_nm = self._active_nm
        self.domain = bundle.domain
        self._contour_cache = bundle.contour_cache
        self._active_nm = bundle.nm_gen
        try:
            yield
        finally:
            self.domain = prev_domain
            self._contour_cache = prev_cache
            self._active_nm = prev_nm

    def _stage_path_and_point(self, sr, base, target, all_etas):
        r"""
        Compute the path metrics (base → target) and the cumulative
        point metrics on the **currently active** domain, appending
        every enabled value to *all_etas*.

        This is the exact body of the legacy ``_check_staged`` ``k>0``
        branch, factored out so that the static / single-hash path
        produces its numbers from the same code (guaranteeing
        regression identity) and the hash-boundary path can reuse it on
        the new domain.

        Parameters
        ----------
        sr : dict
            Per-stage result, mutated in place.
        base : tuple of float
            Path base ``(N, Mx, My)`` [N, N·mm].
        target : tuple of float
            Path target ``(N, Mx, My)`` (the cumulative demand).
        all_etas : list
            Governing-eta accumulator, appended to in place.
        """
        prev_N, prev_Mx, prev_My = base
        cum_N, cum_Mx, cum_My = target

        sr["base"] = {
            "N_kN": round(prev_N / 1e3, 2),
            "Mx_kNm": round(prev_Mx / 1e6, 4),
            "My_kNm": round(prev_My / 1e6, 4),
        }

        # Enabled path metrics of this step, unrounded, for the verdict
        # (Phase 42 S-1).  ``None`` = asked for and not computable.
        path_etas = []

        # eta_path_norm_ray (3D ray-cast in normalised space)
        if self.do_path:
            ep = _metric(sr, path_etas, "eta_path_norm_ray",
                         self.domain.eta_path_norm_ray,
                         prev_N, prev_Mx, prev_My, cum_N, cum_Mx, cum_My)
            if ep is not None:
                all_etas.append(ep)

        # eta_path_norm_beta (composite-ratio along segment)
        if self.do_path_norm_beta:
            epb = _metric(sr, path_etas, "eta_path_norm_beta",
                          self.domain.eta_path_norm_beta,
                          prev_N, prev_Mx, prev_My, cum_N, cum_Mx, cum_My)
            if epb is not None:
                all_etas.append(epb)

        # eta_path_2D (conditional on delta_N)
        if self.do_path_2D:
            delta_N_abs = abs(cum_N - prev_N)
            N_range = self.domain.N_range
            if N_range > 0:
                delta_N_ratio = delta_N_abs / N_range
            else:
                delta_N_ratio = 0.0

            if delta_N_ratio < self.delta_N_tol:
                contour, why = self._contour_and_reason(cum_N)
                if contour is not None:
                    ep2 = _metric(sr, path_etas, "eta_path_2D",
                                  contour.eta_path_2D,
                                  prev_Mx, prev_My, cum_Mx, cum_My)
                    if ep2 is not None:
                        all_etas.append(ep2)
                else:
                    sr["eta_path_2D"] = None
                    path_etas.append(None)    # not computable: fails
                    sr["warning"] = (
                        f"eta_path_2D not computable at "
                        f"N={cum_N/1e3:.1f} kN: {why}"
                    )
            else:
                # Not applicable by definition (the metric is defined
                # for a step at near-constant N only, delta_N_tol): the
                # step is judged by its other metrics.  Phase 42 S-1
                # keeps this documented skip distinct from "not
                # computable", which fails the verdict.
                sr["eta_path_2D"] = None
                sr["warning"] = (
                    f"delta_N={delta_N_ratio*100:.1f}% "
                    f"> tol={self.delta_N_tol*100:.1f}%, "
                    f"eta_path_2D skipped"
                )

        # Cumulative point metrics.  All enabled metrics contribute to
        # the governing eta_max.
        cum_etas = self._compute_etas(cum_N, cum_Mx, cum_My)
        for key in ("eta_norm", "eta_norm_beta", "eta_norm_ray", "eta_2D"):
            if key in cum_etas and cum_etas[key] is not None:
                sr[key] = cum_etas[key]
                all_etas.append(cum_etas[key])
        # Phase 46 E-2: the reference and every reason travel with them.
        for key, value in cum_etas.items():
            if key.endswith(("_not_computable", "_reference")):
                sr[key] = value
        if "convexity_verdict" in cum_etas:
            sr["convexity_verdict"] = cum_etas["convexity_verdict"]
        sr["inside"] = cum_etas["inside"]
        # Phase 42 S-1: the step is verified iff its cumulative point is
        # (on this stage's domain) and every computed path metric is a
        # finite number not above 1.
        sr["verified"] = (cum_etas["verified"] is True
                          and issue_verdict(inside=True, etas=path_etas))

    def _resolve_stage_states(self, stages):
        r"""
        Pass 1 of the staged driver: derive the per-stage section
        states, capacity hashes and resistance bundles.

        Delegates to
        :meth:`~gensec.solver.section_state.StagedDomainManager.resolve_stages`,
        the single source of truth for stage-operation interpretation
        (shared with :class:`~gensec.solver.analysis.AnalysisEngine`).

        Parameters
        ----------
        stages : list of dict

        Returns
        -------
        states, hashes, bundles, deact

        Raises
        ------
        RuntimeError
            If called without a :attr:`staged_manager`.
        """
        if self.staged_manager is None:
            raise RuntimeError(
                "_resolve_stage_states requires a staged_manager")
        return self.staged_manager.resolve_stages(stages)

    def _check_staged(self, name, stages, demand_db):
        r"""
        Internal: verify a staged combination, with optional
        section-state evolution (Phase 3).

        Two regimes:

        - **Static** (``staged_manager is None``): one fixed resistance
          domain for every stage.  Demand accumulates; the path base is
          the origin at stage 0 and the previous cumulative thereafter.
          Bit-identical to the pre-Phase-3 driver.
        - **Staged section state** (manager supplied): each stage is
          verified against the resistance domain of its own section
          state, keyed by the capacity state hash.  The demand state is
          *continuous* across stages (the structure does not unload when
          its section changes), but a **hash change** switches the
          normalising domain, so the per-stage path metric is measured
          on the new domain from the carried-over cumulative demand.  A
          run of consecutive same-hash stages keeps the path continuous
          and reproduces the static behaviour exactly.

        Parameters
        ----------
        name : str
        stages : list of dict
            Each stage has ``name`` and ``components``; under a staged
            manager it may also carry ``section_ops`` (see
            :meth:`_resolve_stage_states`) and ``_prestress_actions``
            (a list of :class:`~gensec.solver.section_state.PrestressAction`).
            A stage carrying ``section_ops`` **requires** a staged
            manager (a static run raises rather than silently freezing
            the capacity).  An optional ``report`` payload is echoed
            verbatim into the per-stage result; an optional ``time`` is
            consumed by
            :meth:`~gensec.solver.section_state.StagedDomainManager.resolve_stages`
            (informational, never hashed).
        demand_db : dict

        Returns
        -------
        dict
        """
        from .section_state import path_schedule

        mgr = self.staged_manager
        static = mgr is None

        # ---- Pass 1: per-stage domains + path schedule ----
        # States/hashes/bundles depend only on the section, never on
        # loads, so they are resolved before the demand walk.
        if static:
            # No-silent-no-op guard: a stage carrying ``section_ops``
            # demands section-state evolution.  Running it against the
            # single frozen domain would silently drop the ops — the
            # capacity would not reflect the declared construction
            # sequence.  The wiring layers (cli/api) build a manager
            # whenever ``io_yaml.staged_ops_present`` is true, so this
            # fires only on a mis-wired programmatic call.
            for stage in stages:
                if "section_ops" in stage:
                    raise RuntimeError(
                        f"Staged combination '{name}': stage "
                        f"'{stage.get('name', '?')}' carries "
                        f"'section_ops' but the engine has no "
                        f"staged_manager — the ops would be silently "
                        f"ignored. Construct the engine with "
                        f"VerificationEngine(..., staged_manager="
                        f"StagedDomainManager(section, ...))."
                    )
            hashes = ["__STATIC__"] * len(stages)
            bundles = [None] * len(stages)         # None => self.domain
            deact = [([], False)] * len(stages)
        else:
            _states, hashes, bundles, deact = \
                self._resolve_stage_states(stages)

        sched = path_schedule(hashes)

        # History-capture warning: only when no path metric is enabled
        # AND the run is single-hash (no section-state evolution).
        # Multi-hash staging *does* capture history (per-stage domain),
        # so the legacy "history not analysed" caveat does not apply.
        single_hash = len(set(hashes)) <= 1
        if (len(stages) > 1 and single_hash
                and not (self.do_path
                         or self.do_path_norm_beta
                         or self.do_path_2D)):
            import sys
            print(
                f"  INFO: staged combination '{name}' has "
                f"{len(stages)} stages but no path-aware metric is "
                "enabled (eta_path, eta_path_norm_beta, "
                "eta_path_2D).  The report will contain only "
                "point metrics at each cumulative state; the load "
                "history is not analysed.  Enable at least one "
                "eta_path_* flag to characterise the path.",
                file=sys.stderr,
            )

        # ---- Pass 2: demand walk ----
        cum_N = 0.0
        cum_Mx = 0.0
        cum_My = 0.0

        stage_results = []
        all_etas = []

        for k, stage in enumerate(stages):
            bundle = bundles[k]
            prev_N, prev_Mx, prev_My = cum_N, cum_Mx, cum_My

            # Demand increment: factored components ...
            inc = self.resolve_components(
                stage.get("components", []), demand_db)
            dN, dMx, dMy = inc["N"], inc["Mx"], inc["My"]

            # ... plus force-release actions from elements deactivated
            # at this stage (evaluated on the PRE-removal bundle at the
            # demand carried into the stage, so equilibrium of the
            # reduced section is preserved) ...
            release_unconverged = False
            if not static:
                d_idx, release = deact[k]
                if d_idx and k > 0:
                    for act in mgr.deactivation_actions(
                            bundles[k - 1], d_idx,
                            (prev_N, prev_Mx, prev_My),
                            release=release):
                        # R-58 #4 (Phase 43): a zero action standing for
                        # a pre-removal state that did not converge was
                        # summed like any other; the tag is consumed.
                        if act.origin == "release_unconverged":
                            release_unconverged = True
                        aN, aMx, aMy = act.triple()
                        dN += aN
                        dMx += aMx
                        dMy += aMy

            # ... plus any explicit prestress actions on the stage.
            for act in stage.get("_prestress_actions", []):
                aN, aMx, aMy = act.triple()
                dN += aN
                dMx += aMx
                dMy += aMy

            cum_N += dN
            cum_Mx += dMx
            cum_My += dMy

            sr = {
                "name": stage["name"],
                "increment": {
                    "N_kN": round(dN / 1e3, 2),
                    "Mx_kNm": round(dMx / 1e6, 4),
                    "My_kNm": round(dMy / 1e6, 4),
                },
                "cumulative": {
                    "N_kN": round(cum_N / 1e3, 2),
                    "Mx_kNm": round(cum_Mx / 1e6, 4),
                    "My_kNm": round(cum_My / 1e6, 4),
                },
            }
            # Per-stage domain provenance (staged runs only, so the
            # static output dict stays byte-for-byte legacy).
            if not static:
                sr["domain_hash"] = hashes[k]
                sr["domain_reset"] = sched[k]["reset"]

            # Opaque per-stage reporting payload from YAML (``report``):
            # echoed verbatim for the reporting layer.  Inert when the
            # stage declares none, so legacy output is unchanged.
            if "report" in stage:
                sr["report"] = stage["report"]

            # Evaluate metrics on this stage's domain.  The context
            # manager is a no-op when ``bundle is None`` (static), so the
            # legacy single-domain path is untouched.
            with self._active_domain(bundle):
                if k == 0:
                    # Stage 0: base is origin → point metrics only, all
                    # enabled metrics contribute to the governing eta.
                    etas_dict = self._compute_etas(cum_N, cum_Mx, cum_My)
                    sr.update(etas_dict)
                    for key in ("eta_norm", "eta_norm_beta",
                                "eta_norm_ray", "eta_2D"):
                        if key in sr and sr[key] is not None:
                            all_etas.append(sr[key])
                else:
                    # Stage k>0: path metric (carried cumulative ->
                    # current cumulative) on the active domain, plus the
                    # cumulative point metrics.  At a hash boundary the
                    # only change is which domain is active — the base is
                    # still the carried cumulative, because the demand is
                    # continuous across the section change.
                    self._stage_path_and_point(
                        sr,
                        (prev_N, prev_Mx, prev_My),
                        (cum_N, cum_Mx, cum_My),
                        all_etas,
                    )

            if release_unconverged:
                # The released force is unknown, so this stage's demand
                # is: not computable, hence not verified (D0-4).
                sr["not_computable"] = (
                    "the equilibrium before the deactivation did not "
                    "converge, so the force released by the removed "
                    "element(s) is unknown")
                sr["verified"] = issue_verdict(
                    inside=sr.get("inside"), etas=(),
                    not_computable=sr["not_computable"])

            stage_results.append(sr)

        # Governing η.
        numeric_etas = [e for e in all_etas
                        if e is not None and np.isfinite(e)]
        eta_gov = max(numeric_etas) if numeric_etas else float("inf")

        # ``inside`` is evaluated on the final stage's domain.
        final_domain = self.domain if static else bundles[-1].domain
        inside = final_domain.is_inside(cum_N, cum_Mx, cum_My)
        # D0-3 (b): a stage whose demand lies where the hull fills in a
        # concavity is not verified, and neither is the combination.
        convexity = [f"{sr['name']}: {sr['convexity_verdict']}"
                     for sr in stage_results
                     if "convexity_verdict" in sr]
        out = {
            "name": name,
            "type": "staged",
            "stages": stage_results,
            "resultant": {
                "N_kN": round(cum_N / 1e3, 2),
                "Mx_kNm": round(cum_Mx / 1e6, 4),
                "My_kNm": round(cum_My / 1e6, 4),
                "N": cum_N, "Mx": cum_Mx, "My": cum_My,
            },
            "eta_governing": round(eta_gov, 4),
            "inside": bool(inside),
            # Phase 42 S-1: every stage verified on its own domain (a
            # NaN stage, an exterior stage, a non-computable metric or a
            # filled-in concavity each fail it).
            "verified": all_verified(stage_results),
        }
        if convexity:
            out["convexity_verdict"] = convexity
        return out

    # ------------------------------------------------------------------
    #  Public: check an envelope
    # ------------------------------------------------------------------

    def check_envelope(self, envelope, demand_db,
                       combination_results=None):
        r"""
        Verify an envelope: report max :math:`\eta` among members.

        Each member can be a ``ref`` to a demand or combination, or an
        inline demand.  An optional ``factor`` scales the resolved
        resultant.

        Parameters
        ----------
        envelope : dict
            ``{"name": str, "members": [...]}``.
        demand_db : dict
            ``{name: {"N": ..., "Mx": ..., "My": ...}}``.
        combination_results : dict or None
            ``{name: <combination result dict>}``.

        Returns
        -------
        dict
            ``name``, ``eta_max``, ``governing_member``, ``verified``,
            ``members`` (list of per-member results).
        """
        env_name = envelope["name"]
        member_results = []
        all_etas = []

        for i, member in enumerate(envelope["members"]):
            factor = float(member.get("factor", 1.0))

            if "ref" in member:
                ref_name = member["ref"]
                N, Mx, My = self.resolve_ref(
                    ref_name, demand_db, combination_results)
                m_name = ref_name
            else:
                # Inline demand.
                N = float(member.get("N_kN", 0)) * 1e3
                Mx = float(member.get("Mx_kNm", 0)) * 1e6
                My = float(member.get("My_kNm", 0)) * 1e6
                m_name = member.get("name", f"{env_name}[{i}]")

            # Apply envelope-level factor.
            N *= factor
            Mx *= factor
            My *= factor

            mr = {
                "name": m_name,
                "N_kN": round(N / 1e3, 2),
                "Mx_kNm": round(Mx / 1e6, 4),
                "My_kNm": round(My / 1e6, 4),
            }
            mr.update(self._compute_etas(N, Mx, My))
            member_results.append(mr)

            # Collect numeric η for governing.  All enabled ray-cast
            # metrics contribute; the governing member is the one
            # with the worst (largest) eta across all enabled types.
            for key in ("eta_norm", "eta_norm_beta", "eta_norm_ray", "eta_2D"):
                if key in mr and mr[key] is not None:
                    all_etas.append((mr[key], m_name))

        # Governing member.
        if all_etas:
            eta_max, gov_name = max(all_etas, key=lambda x: x[0])
        else:
            eta_max = 0.0
            gov_name = ""

        # D0-3 (b): a member in a filled-in region is not verified.
        convexity = [f"{mr['name']}: {mr['convexity_verdict']}"
                     for mr in member_results
                     if "convexity_verdict" in mr]
        out = {
            "name": env_name,
            "eta_max": round(eta_max, 4),
            "governing_member": gov_name,
            # Phase 42 S-1: at least one member and every member
            # verified (an exterior member whose eta rounds to 1.0000,
            # a NaN member and an empty envelope all fail).
            "verified": all_verified(member_results),
            "members": member_results,
        }
        if convexity:
            out["convexity_verdict"] = convexity
        return out