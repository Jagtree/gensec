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
# along with GenSec. If not, see <https://www.gnu.org/licenses/>.
# ---------------------------------------------------------------------------

r"""
Resistance surface generator — N-Mx-My interaction domain.

Phase 2: generates a 3D point cloud in (N, Mx, My) space by
scanning ultimate strain configurations across all curvature
directions.

For uniaxial analysis (chi_y=0), produces the classic N-M diagram.

Performance notes
-----------------
All capacity generators use :meth:`FiberSolver.integrate_batch` to
evaluate hundreds or thousands of strain configurations in a single
vectorized NumPy call, eliminating Python-loop overhead.  The
moment-curvature scanner uses
:meth:`FiberSolver.integrate_with_tangent` for the inner Newton
iteration, halving the cost compared to a finite-difference Jacobian.
"""

import warnings
import numpy as np
from scipy.spatial import ConvexHull, QhullError
from .integrator import FiberSolver

# --- Equilibrium feasibility guard ---------------------------------
# A (eps0, chi) state is physically valid only if the axial residual
#   |N(eps0, chi) - N_target|
# stays below this tolerance. Beyond it the target N is unreachable at
# that curvature: the solver returns the closest non-equilibrium state,
# whose moment is meaningless and must be discarded (set to NaN).
# Absolute + relative form: the 10 N floor dominates as N_target -> 0
# (near-pure bending); the relative term avoids false positives at high
# |N_target|, where 10 N is below the Newton noise.
_FEAS_ABS_TOL = 10.0      # [N]
_FEAS_REL_TOL = 1.0e-4    # [-]


def _feas_tol(N_target):
    """Axial-equilibrium feasibility tolerance [N] for a given target."""
    return max(_FEAS_ABS_TOL, _FEAS_REL_TOL * abs(N_target))


# --- Batch memory budget -------------------------------------------
#: Largest number of ``(config, fibre)`` elements a single
#: :meth:`~gensec.solver.integrator.FiberSolver.integrate_batch` call
#: may materialise, per array.
#:
#: ``integrate_batch`` builds dense ``(n_configs, n_fibers)`` arrays of
#: ``float64`` and holds several of them live at once — strain, stress
#: and fibre force at the peak.  Measurement on a 20 000-fibre section
#: gives 0.458 MiB of resident memory per configuration, against
#: 0.469 MiB predicted for three such arrays, so **three** is the
#: multiplier to reason with.  At the budget below, one chunk therefore
#: costs about
#:
#: .. math::
#:
#:    3 \cdot 12 \cdot 10^{6} \cdot 8\ \text{bytes} \approx 275\ \text{MiB}
#:
#: irrespective of how finely the section is meshed or how many
#: configurations the caller asked for.  That independence is the whole
#: point: before this budget existed, the peak was set by the input
#: document, and two distributed examples asked for about 6.4 GiB and
#: were killed by the kernel with ``SIGKILL``.
MAX_BATCH_ELEMENTS = 12_000_000


def max_configs_for(n_fibers):
    r"""Configurations per integration chunk for a given fibre count.

    Parameters
    ----------
    n_fibers : int
        Number of fibres the section integrates over.

    Returns
    -------
    int
        :math:`\max(1, \text{MAX\_BATCH\_ELEMENTS} / n_{\text{fibers}})`.

    Notes
    -----
    The floor is **one configuration**, not a comfortable minimum
    batch.  A floor chosen for throughput would override the budget on
    exactly the sections where the budget matters — the very finely
    meshed ones — which would make the bound a suggestion rather than a
    bound.  A section so fine that one configuration exceeds the budget
    is still integrated, one configuration at a time, and pays in time
    rather than in being killed.
    """
    return max(1, MAX_BATCH_ELEMENTS // max(int(n_fibers), 1))


def _integrate_chunked(solver, eps0, chi_x, chi_y):
    r"""Integrate a batch in chunks that respect the memory budget.

    A pass-through to
    :meth:`~gensec.solver.integrator.FiberSolver.integrate_batch` when
    the batch already fits, and a loop over slices when it does not.

    Parameters
    ----------
    solver : gensec.solver.integrator.FiberSolver
        The solver whose section fixes the fibre count.
    eps0, chi_x, chi_y : numpy.ndarray
        One entry per configuration.

    Returns
    -------
    N, Mx, My : numpy.ndarray
        Stress resultants, one entry per configuration [N], [N·mm].

    Notes
    -----
    Each configuration is integrated independently of every other, so
    slicing the batch changes the order of allocation and nothing else:
    the returned values are bit-identical to those of a single call.
    This is what makes the chunking a change of memory schedule rather
    than of physics, and it is asserted directly in
    ``tests/test_phase35_batch_chunking.py``.
    """
    total = len(eps0)
    cap = max_configs_for(solver.sec.n_fibers)
    if total <= cap:
        return solver.integrate_batch(eps0, chi_x, chi_y)

    N = np.empty(total)
    Mx = np.empty(total)
    My = np.empty(total)
    for s in range(0, total, cap):
        e = min(s + cap, total)
        N[s:e], Mx[s:e], My[s:e] = solver.integrate_batch(
            eps0[s:e], chi_x[s:e], chi_y[s:e])
    return N, Mx, My


def _integrate_chunked_parallel(solver, eps0, chi_x, chi_y, workers=4):
    r""":func:`_integrate_chunked` with the chunks spread over threads.

    Phase 41 (M-8): the dense concavity cloud spends 87 % of its time
    integrating (measured: 10.0 of 11.5 s on 1500 fibres, 217 918
    planes), elementwise numpy work that releases the GIL.  Each
    configuration is integrated independently (the property
    :func:`_integrate_chunked` documents and test_phase35 asserts), so
    spreading the chunks over threads leaves every value bit-identical.
    The chunk is ``max_configs_for / workers``: the *workers* chunks in
    flight together stay within the same memory budget as one serial
    chunk.  Four workers: measured 4 -> 1.45x, 8 -> 1.40x (memory
    bandwidth bound).
    """
    from concurrent.futures import ThreadPoolExecutor
    total = len(eps0)
    size = max(1, max_configs_for(solver.sec.n_fibers) // max(workers, 1))
    if total <= size or workers <= 1:
        return _integrate_chunked(solver, eps0, chi_x, chi_y)
    bounds = [(s, min(s + size, total)) for s in range(0, total, size)]
    N = np.empty(total)
    Mx = np.empty(total)
    My = np.empty(total)

    def _one(ab):
        a, b = ab
        N[a:b], Mx[a:b], My[a:b] = solver.integrate_batch(
            eps0[a:b], chi_x[a:b], chi_y[a:b])

    with ThreadPoolExecutor(max_workers=workers) as ex:
        list(ex.map(_one, bounds))
    return N, Mx, My


# --- Mx-My domain degeneracy ---------------------------------------
# The interaction domain is declared collapsed (axial limit, M_Rd ~ 0)
# when its outer radius falls below this fraction of a section plastic
# moment scale  M_ref = f_cd * B * H**2 / 4.  The 3+ order-of-magnitude
# gap between a real domain (~1e8 N*mm) and limit noise (<=1e3 N*mm)
# makes the exact coefficient non-critical.
_DOMAIN_DEGEN_FRAC = 1.0e-3


def _ultimate_by_group(sv, eb, er, et, band=0.99):
    r"""
    Has any element passed **its own** limit? (N-2, Phase 16.)

    Parameters
    ----------
    sv : FiberSolver
    eb, er, et : numpy.ndarray
        Bulk, rebar and tendon strains, each already at the argument its
        own constitutive law is evaluated at, shaped
        ``(n_points, n_k)``.  An absent class is passed as
        ``(n_points, 0)``.
    band : float, optional
        Fraction of the limit at which the event is declared.  Kept at
        the historical ``0.99`` so that what changes is *which*
        comparison is made, not *how close* it must get.

    Returns
    -------
    numpy.ndarray
        Boolean, shape ``(n_points,)``.

    Notes
    -----
    Until Phase 16 the criterion pooled bulk and rebar into a single
    array and compared its minimum against the **concrete** crushing
    strain and its maximum against the pool's largest limit, which on a
    reinforced section is the **steel's**; the tendons did not enter at
    all.  A tendon carries :math:`\varepsilon_{pe}` on top of the
    section strain, so it is the element closest to its own limit at
    every curvature, and it was the one nobody asked.

    Per **group**, not per class: two bulk zones of different concrete
    have different crushing strains and the tighter is not the limit of
    the looser.  The groups and their limits come from
    :meth:`~gensec.solver.integrator.FiberSolver.element_limit_groups`.
    """
    return _limit_ratio_by_group(sv, eb, er, et) >= band


def _limit_ratio_by_group(sv, eb, er, et):
    r"""
    Largest ratio of an element's strain to **its own** limit, per
    point (Phase 45 G-6): 1 is the limit reached.  Same groups and
    arguments as :func:`_ultimate_by_group`, which is this ratio
    compared with its band.
    """
    arrays = {"bulk": eb, "rebar": er, "tendon": et}
    ratio = np.full(eb.shape[0], -np.inf)
    for kind, idx, emin, emax in sv.element_limit_groups():
        arr = arrays[kind]
        if arr.shape[1] == 0 or len(idx) == 0:
            continue
        sub = arr[:, idx]
        if emin < 0.0:
            ratio = np.maximum(ratio, sub.min(axis=1) / emin)
        if emax > 0.0:
            ratio = np.maximum(ratio, sub.max(axis=1) / emax)
    return ratio


def hull_slice_at_N(hull_pts, simplices, N_level):
    r"""
    Section of a 3-D convex hull by the plane :math:`N = N_{level}`
    (Phase 45 G-3: moved here from ``output.plots``, vectorised, and
    used by :meth:`NMDiagram.slice_mx_my_at_N` as well as by the 3-D
    plot).

    Every hull edge that crosses the level contributes its intersection
    point, every vertex on it the vertex itself; the outer boundary of
    those points is the slice.

    Parameters
    ----------
    hull_pts : numpy.ndarray
        ``(n, 3)`` with columns ``[Mx, My, N]``.
    simplices : numpy.ndarray
        ``(m, 3)`` hull triangles.
    N_level : float

    Returns
    -------
    numpy.ndarray or None
        ``(k, 2)`` boundary points ``[Mx, My]``, counter-clockwise, or
        ``None`` if fewer than 3 points are found.
    """
    v = hull_pts[simplices]                       # (m, 3, 3)
    w = np.roll(v, -1, axis=1)                     # edge ends
    na, nb = v[..., 2], w[..., 2]
    cross = (na - N_level) * (nb - N_level) < 0
    with np.errstate(divide="ignore", invalid="ignore"):
        t = (N_level - na) / (nb - na)
    p = v + t[..., None] * (w - v)
    on = np.abs(na - N_level) < 1e-6
    pts_2d = np.concatenate([p[cross][:, :2], v[on][:, :2]])
    if len(pts_2d) < 3:
        return None
    try:
        return pts_2d[ConvexHull(pts_2d).vertices]
    except QhullError:
        cx, cy = pts_2d[:, 0].mean(), pts_2d[:, 1].mean()
        return pts_2d[np.argsort(np.arctan2(pts_2d[:, 1] - cy,
                                            pts_2d[:, 0] - cx))]


class NMDiagram:
    r"""
    Material-agnostic resistance domain generator.

    For **uniaxial** bending, generates the N-Mx interaction diagram
    (chi_y = 0). For **biaxial** bending, generates a 3D point cloud
    in (N, Mx, My) space by scanning curvature directions in the
    :math:`(\chi_x, \chi_y)` plane.

    The strain plane at any point is:

    .. math::

        \varepsilon(x, y) = \varepsilon_0
            + \chi_x\,(y - y_{\text{ref}})
            - \chi_y\,(x - x_{\text{ref}})

    For the 3D scan, the curvature direction angle :math:`\theta` is:

    .. math::

        \chi_x = \chi \cos\theta, \quad \chi_y = \chi \sin\theta

    and the curvature magnitude :math:`\chi` is determined by the
    strain limits at the extreme fibers for that direction.

    Parameters
    ----------
    solver : FiberSolver
        Configured fiber solver with section and materials.
    include_pivot_a : bool, optional
        If True, include **Pivot A** configurations (steel at
        :math:`\varepsilon_{ud}`, concrete below
        :math:`\varepsilon_{cu2}`) in the biaxial strain template.
        This adds the "bridge branch" that covers the
        axial-force gap between crush-limited and tension
        branches, producing a larger (less conservative) domain
        near :math:`N \approx 0`.

        These planes respect every strain limit, so they are
        admissible ultimate states; the compression rule that bounds
        them is the norm module's ``compression_pivot`` slot.  Many
        commercial tools only consider **Pivot B** configurations
        (:math:`\varepsilon_c = \varepsilon_{cu2}`), giving a smaller
        domain.

        Default ``True`` (the full admissible domain); ``False`` keeps
        Pivot B only.

    Notes
    -----
    Strain limits and lever arms are computed once at construction
    and cached for the lifetime of the object.  This avoids
    redundant loops over materials and rebars in every method call.
    If the section or material properties change, a new
    :class:`NMDiagram` instance must be created.
    """

    def __init__(self, solver, include_pivot_a=True, confinement=None,
                 capacity_format=True):
        self.solver = solver
        self.include_pivot_a = include_pivot_a
        # Phase 45 N-3 (REVIEW_02 R-3): the code that reduces at the
        # capacity, if any (solver.capacity_format).  Every verdict
        # domain this generator builds -- the N-M and N-Mx-My clouds,
        # the Mx-My contour at N, the attained moment -- is then the
        # factored and cut one.  *confinement* is the transverse
        # confinement the code's slots may read; None = not declared,
        # and a code that needs it must say so (never assumed here).
        # capacity_format=False: the nominal generator, asked for by name
        # (the factoring itself, a characteristic domain).
        from .capacity_format import capacity_code
        self.confinement = confinement
        self._cap = (capacity_code(self._section_materials(solver.sec))
                     if capacity_format else None)
        self._cap_N = None

        # ----- cached strain limits (immutable during object life) -----
        sec = solver.sec
        b = sec.bulk_material
        emin_g, emax_g = b.eps_min, b.eps_max
        # R-28 (Phase 44 L-6): every bulk group, the material zones
        # included.  Until Phase 44 only the base bulk entered here, so a
        # steel plate declared as a zone of a concrete section left the
        # tensile half of the sweep at the concrete's limit (0): the
        # domain stopped at N = 0 and the plate never carried tension.
        for zmat, _zidx in solver._bulk_groups:
            emin_g = min(emin_g, float(zmat.eps_min))
            emax_g = max(emax_g, float(zmat.eps_max))
        for r in sec.rebars:
            emin_g = min(emin_g, r.material.eps_min)
            emax_g = max(emax_g, r.material.eps_max)
        # --- Tendons (N-14) ---
        # The envelope is the range of *section* strain the sweep must
        # cover, so a tendon's own limits enter it shifted by the
        # locked-in strain its law is evaluated on top of:
        #
        #     eps_p = eps_sec + eps_init   =>   eps_sec = eps_p - eps_init
        #
        # Before this, the envelope walked bulk and rebar only while its
        # accessor's docstring promised "all materials".  On a section
        # with strands and no ordinary rebar -- a hollow-core or
        # double-tee slab -- ``emax_g`` collapsed to the bulk's tensile
        # limit, i.e. the tensile half of the sweep did not exist and the
        # N-M domain was computed over a range no tendon could reach.
        # Phase 16 gave the *criterion* one home
        # (``FiberSolver.element_limit_groups``); this is the *domain*
        # the criterion is applied over, and it was still blind.
        for _mat, _bulk_mat, _idx, eps_init in solver._tendon_groups:
            e0_min = float(np.min(eps_init))
            e0_max = float(np.max(eps_init))
            emin_g = min(emin_g, float(_mat.eps_min) - e0_max)
            emax_g = max(emax_g, float(_mat.eps_max) - e0_min)
        self._emg = emin_g        # eps_min_global
        self._exg = emax_g        # eps_max_global
        # eps_min_bulk (crush) -- L-10 (Phase 44, ex R-6 of roadmap 01):
        # the templates put the bulk's most compressed point at this
        # strain without knowing which zone lies there, so it is the
        # crushing strain EVERY zone that carries compression admits:
        # the least compressive of their eps_min.  Until Phase 44 it was
        # the primary law's alone; with a zone crushing at -0.0026 on a
        # -0.0035 base, uniform compression was never generated
        # (measured on section_trave_getto2: N_min -10 % against a
        # brute-force sweep).  The per-zone crushing fan of
        # _extra_planes (Phase 41) puts each zone's own edge at its own
        # eps_min.
        crush = [float(m.eps_min) for m, _i in solver._bulk_groups
                 if float(m.eps_min) < 0.0
                 and not getattr(m, "slack_in_compression", False)]
        self._emb = max(crush) if crush else b.eps_min
        self._exb = b.eps_max     # eps_max_bulk
        self._fcd_bulk = getattr(b, 'fcd', None)  # design strength [N/mm²]

        # ----- cached lever arms -----
        # --- Tendons (N-16) ---
        # The lever-arm arrays are the SCAN HULL: every consumer
        # projects them onto a curvature direction and divides the
        # strain envelope by the resulting depth,
        #
        #     span(theta) = max_i p_i - min_i p_i,
        #     p_i         = ly_i cos(theta) - lx_i sin(theta),
        #     chi_max     = (eps_max_global - eps_min_bulk) / span,
        #
        # so an element missing from the hull is an element the sweep
        # believes the section does not have to reach.  Before this,
        # the hull walked bulk fibres and rebars only.  An *embedded*
        # tendon lies inside the fibre hull and changes nothing; a
        # *non-embedded* one -- an external tendon deviated below the
        # soffit -- can lie outside it, and then the span is short and
        # chi_max correspondingly too large.  Measured on
        # ``examples/example_external_tendon.yaml``: span 594 mm where
        # the geometry supports 747 mm, chi_max too large by exactly
        # 747/594 = 1.257576.
        #
        # This is the twin of N-14 in the same constructor and shares
        # its cause: a section-wide quantity assembled from two of the
        # three element classes.  N-14 was the strain ENVELOPE
        # (numerator); this is the projected DEPTH (denominator).
        # Every tendon is included, embedded or not: the embedded case
        # is a numeric no-op by construction, and enumerating all
        # three classes unconditionally is the same contract
        # ``FiberSolver.element_limit_groups`` has carried since
        # Phase 16.
        self._all_lx = np.concatenate([
            sec.x_fibers - solver.x_ref,
            sec.x_rebars - solver.x_ref,
            sec.x_tendons - solver.x_ref,
        ])
        self._all_ly = np.concatenate([
            sec.y_fibers - solver.y_ref,
            sec.y_rebars - solver.y_ref,
            sec.y_tendons - solver.y_ref,
        ])

        # ----- admissibility (Phase 40, AUD-D-1 / D0-2) -----
        # Per bulk group, the compression shape constraint its code
        # states (pivot C), and where the answer came from.  Read once;
        # the kernel only evaluates it.
        from ..materials.codes import compression_pivot_of
        self._pivots = {}
        #: ``[(bulk group index, source)]`` -- what constrained the
        #: compressed planes of each zone, for the report.
        self.compression_rules = []
        for g, (mat, _idx) in enumerate(solver._bulk_groups):
            rule, why = compression_pivot_of(mat)
            if rule is not None:
                self._pivots[g] = (rule.eps_c, rule.eps_cu)
            self.compression_rules.append((g, why))
        self._multi_zone = len(solver._bulk_groups) > 1

        # ----- cached rebar yield strains -----
        self._rebar_eps_yd = []
        for rb in sec.rebars:
            if hasattr(rb.material, 'eps_yd'):
                self._rebar_eps_yd.append(rb.material.eps_yd)
        self._eps_yd_min = (min(self._rebar_eps_yd)
                           if self._rebar_eps_yd else None)

    # ------------------------------------------------------------------
    #  Strain limits accessor (backward-compatible tuple interface)
    # ------------------------------------------------------------------

    def _collect_strain_limits(self):
        """
        Global strain envelope from all materials.

        Returns the cached values computed at construction time.

        Returns
        -------
        eps_min_global : float
            Most compressive strain across all materials.
        eps_max_global : float
            Most tensile strain across all materials.
        eps_min_bulk : float
            Bulk material compressive limit.
        eps_max_bulk : float
            Bulk material tensile limit.
        """
        return self._emg, self._exg, self._emb, self._exb

    # ------------------------------------------------------------------
    #  Input validation
    # ------------------------------------------------------------------

    @staticmethod
    def _validate_positive_int(value, name):
        """
        Raise ``ValueError`` if *value* is not a positive integer.

        Parameters
        ----------
        value : int
            Value to check.
        name : str
            Parameter name for error messages.

        Raises
        ------
        ValueError
        """
        if not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError(
                f"{name} must be a positive integer, got {value!r}")

    @staticmethod
    def _validate_finite_float(value, name):
        """
        Raise ``ValueError`` if *value* is not a finite float.

        Parameters
        ----------
        value : float
            Value to check.
        name : str
            Parameter name for error messages.

        Raises
        ------
        ValueError
        """
        if not np.isfinite(value):
            raise ValueError(
                f"{name} must be finite, got {value!r}")

    # ==================================================================
    #  Configuration builders (return arrays, not lists of tuples)
    # ==================================================================

    def _admissible(self, eps0, chi_x, chi_y):
        r"""
        Mask of the planes that are admissible states: every element
        group within its own law's limits, plus the code's compression
        shape constraint per zone
        (:meth:`~gensec.solver.integrator.FiberSolver.admissible_batch`).
        """
        return self.solver.admissible_batch(eps0, chi_x, chi_y,
                                            self._pivots)

    def _extra_planes(self, cos_t, sin_t, n):
        r"""
        Planes the edge templates do not contain, for curvature
        direction :math:`(\cos\theta, \sin\theta)`.

        Strain on the plane is :math:`\varepsilon = \varepsilon_0 +
        \chi\,p` with :math:`p = l_y\cos\theta - l_x\sin\theta`.

        1. **Pivot-C fan** (per code constraint, on the SECTION's bulk
           depth, as the code states it): the strain at the fraction
           :math:`f = 1 - \varepsilon_c/\varepsilon_{cu}` of that depth
           held at :math:`\varepsilon_c`, the less compressed face from
           0 to :math:`\varepsilon_c`.  This is the boundary the filter
           would otherwise only cut: without it the domain between the
           pivot-B planes and uniform :math:`\varepsilon_c` would be a
           chord.
        2. **Crushing edge per zone** (sections with more than one bulk
           zone, residue R-6, or with an imposed bulk strain, or with a
           point element outside the bulk along this direction): the
           zone's own most compressed edge at its own ``eps_min``, the
           far face of the section from the tensile envelope to that
           strain.  The templates pivot on the primary bulk law at the
           section edges only -- and the biaxial template's edges are
           the scan hull's, which a non-embedded element below the
           soffit (an external tendon) moves off the concrete: measured
           in Phase 41 (M-6) on ``example_external_tendon``, no bottom
           crushing plane, biaxial Mx,max 0.806 x the uniaxial one.

        3. **Element-limit fan** (Phase 41): each bar group's outermost
           bar and each tendon held at its own limit (a tendon's in
           section strain, ``eps_max - eps_init``), the far bulk face
           swept -- pivot A at the reinforcement, which the templates
           miss when the global envelope is wider than a bar's limit.

        The first two families are anchored on the zone's MECHANICAL
        strain (section strain plus the zone's offset at that edge).

        Returns
        -------
        eps0, chi : numpy.ndarray
        """
        sv = self.solver
        p_all = self._all_ly * cos_t - self._all_lx * sin_t
        P_lo, P_hi = float(p_all.min()), float(p_all.max())
        e0s, chis = [], []

        def _line(pa, ea, pb, eb):
            if abs(pb - pa) < 1e-9:
                return
            chi = (eb - ea) / (pb - pa)
            e0s.append(ea - chi * pa)
            chis.append(np.broadcast_to(chi, np.shape(e0s[-1])).copy())

        extremes = sv._bulk_extreme_points()
        # A zone with an imposed strain (a locked-in datum plane, a
        # prestrain) is limited on its MECHANICAL strain eps + off, so
        # its boundary planes are anchored there: the section strain at
        # a face is the mechanical target minus the offset at that
        # face.  The templates anchor the section strain and miss it.
        offset = any(np.any(off != 0.0) for _lx, _ly, off in extremes)
        # A point element beyond the bulk along this direction: the scan
        # hull's faces are then not the concrete's (Phase 41, M-6).
        pb = np.concatenate([lye * cos_t - lxe * sin_t
                             for lxe, lye, _o in extremes])
        outside = (P_lo < float(pb.min()) - 1e-9
                   or P_hi > float(pb.max()) + 1e-9)
        for g, ((mat, _idx), (lxe, lye, off)) in enumerate(
                zip(sv._bulk_groups, extremes)):
            pz = lye * cos_t - lxe * sin_t
            k_lo, k_hi = int(np.argmin(pz)), int(np.argmax(pz))
            lo, hi = float(pz[k_lo]), float(pz[k_hi])
            o_lo, o_hi = float(off[k_lo]), float(off[k_hi])
            if hi - lo < 1e-9:
                continue
            if self._multi_zone or offset or outside:
                emz = float(mat.eps_min)
                _line(P_lo, np.linspace(self._exg, emz - o_hi, n),
                      hi, np.full(n, emz - o_hi))
                _line(P_hi, np.linspace(self._exg, emz - o_lo, n),
                      lo, np.full(n, emz - o_lo))
        # Pivot-C fan on the SECTION's bulk depth, one per distinct
        # code rule (the norm module's compression_pivot slot cites
        # its clause; the kernel does not).
        if self._pivots:
            pts = [(lye * cos_t - lxe * sin_t, off)
                   for lxe, lye, off in extremes]
            pz = np.concatenate([p for p, _o in pts])
            oz = np.concatenate([o for _p, o in pts])
            k_lo, k_hi = int(np.argmin(pz)), int(np.argmax(pz))
            lo, hi = float(pz[k_lo]), float(pz[k_hi])
            o_lo, o_hi = float(oz[k_lo]), float(oz[k_hi])
            if hi - lo >= 1e-9:
                for ec, ecu in {tuple(v) for v in self._pivots.values()}:
                    f = 1.0 - ec / ecu
                    et = np.linspace(0.0, ec, n)
                    ef = (ec - f * et) / (1.0 - f)
                    _line(lo, et - o_lo, hi, ef - o_hi)   # compressed at hi
                    _line(hi, et - o_hi, lo, ef - o_lo)   # compressed at lo
        # Element-limit fan (Phase 41, M-7): a point element held at its
        # OWN limit, the far bulk face swept.  The templates anchor the
        # global envelope at the section's faces; when a tendon's shifted
        # limit widens that envelope past a bar's, every plane that takes
        # the bar to its ultimate strain (pivot A at the reinforcement)
        # takes it past, and the filter drops it.  Measured on
        # example_composite_losses (top bars at eps_su, concrete at
        # -0.72 permil): attained 321 kNm at N = -145 kN against a hull
        # of 262, at any resolution.  Bars: the outermost of each group
        # on each side; tendons: each, at eps_max - eps_init.
        B_lo, B_hi = float(pb.min()), float(pb.max())
        e_crush = min(float(m.eps_min) for m, _i in sv._bulk_groups)
        anchors = set()
        groups = [(m, np.asarray(i, dtype=int), sv._ly_rebar, sv._lx_rebar,
                   None) for m, _b, i in sv._rebar_groups]
        if sv._has_tendons:
            groups += [(m, np.asarray(i, dtype=int), sv._ly_tendon,
                        sv._lx_tendon, np.asarray(ei, dtype=float))
                       for m, _b, i, ei in sv._tendon_groups]
        for mat, idx, ly, lx, e_init in groups:
            if idx.size == 0:
                continue
            p = ly[idx] * cos_t - lx[idx] * sin_t
            ks = (range(idx.size) if e_init is not None
                  else {int(np.argmax(p)), int(np.argmin(p))})
            for k in ks:
                shift = 0.0 if e_init is None else float(e_init[k])
                anchors.add((round(float(p[k]), 9),
                             float(mat.eps_max) - shift))
                if not mat.slack_in_compression:
                    anchors.add((round(float(p[k]), 9),
                                 float(mat.eps_min) - shift))
        if B_hi - B_lo >= 1e-9:
            for pa, ea in sorted(anchors):
                far = B_lo if pa - B_lo >= B_hi - pa else B_hi
                sweep = (np.linspace(e_crush, ea, n) if ea > 0.0
                         else np.linspace(self._exg, ea, n))
                _line(pa, np.full(n, ea), far, sweep)
        if not e0s:
            return np.empty(0), np.empty(0)
        return np.concatenate(e0s), np.concatenate(chis)

    def _ultimate_strain_configs_1d(self, direction='x', n_points=200):
        r"""
        Generate arrays of ``(eps0, chi)`` for single-axis bending.

        For ``direction='x'`` (bending about x-axis, curvature
        :math:`\chi_x`), the section depth is ``H`` and the reference
        lever arm is ``y_ref``.

        For ``direction='y'`` (bending about y-axis, curvature
        :math:`\chi_y`), the section depth is ``B`` and the reference
        lever arm is ``x_ref``.

        Four branches cover the full :math:`(N, M)` space:

        1. **Crush-limited** (positive and negative curvature):
           one edge at :math:`\varepsilon_{cu}`, the other sweeps
           from max tension to crush.
        2. **Near-uniform compression**: both edges near
           :math:`\varepsilon_{cu}`, with small perturbations.
        3. **Pure tension**: both edges in the tensile range.
           Avoids the trivial :math:`\varepsilon = 0` configuration
           to prevent degeneracies in the solver.
        4. **Bridge** (Pivot A): one edge at max steel strain
           :math:`\varepsilon_{ud}`, the other sweeps from zero to
           bulk crush.  Fills the axial-force gap between
           crush-limited and tension branches for sections with
           large :math:`A_c / A_s` ratios.

        Parameters
        ----------
        direction : ``'x'`` or ``'y'``
        n_points : int

        Returns
        -------
        eps0_arr : numpy.ndarray
        chi_arr : numpy.ndarray
            Curvature arrays ready for :meth:`integrate_batch`.
        """
        emg = self._emg
        exg = self._exg
        emb = self._emb
        sec = self.solver.sec

        # Bbox edges along the bending direction (``sec.bbox`` returns
        # ``(minx, miny, maxx, maxy)``).  We need the *physical* lever
        # arm from the bottom edge of the section to the integrator's
        # reference point (``y_ref`` for direction='x', ``x_ref`` for
        # direction='y'); using ``y_ref`` directly is correct only when
        # ``y_min == 0``, which holds for every standard primitive but
        # not for custom polygons defined on a centred frame.
        minx, miny, maxx, maxy = sec.bbox
        if direction == 'x':
            depth = sec.H
            lever = self.solver.y_ref - miny
        else:
            depth = sec.B
            lever = self.solver.x_ref - minx

        eps0_list = []
        chi_list = []

        def _append(ei, es):
            r"""
            Convert (bot, top) edge strains to (eps0, chi) and append.

            Strain field along the bending direction:

            .. math::

                \varepsilon(\xi)
                = \varepsilon_i + \chi\,(\xi - \xi_{\min})

            with :math:`\chi = (\varepsilon_s - \varepsilon_i) / H`.
            Evaluating at :math:`\xi = \xi_{\text{ref}}` gives:

            .. math::

                \varepsilon_0
                = \varepsilon_i + \chi\,(\xi_{\text{ref}} - \xi_{\min}).

            The lever arm is the *physical* distance from the bottom
            edge of the section to the reference point, which makes
            the conversion invariant under translations of the
            coordinate frame.  This is what guarantees a
            mirror-symmetric N-M cloud for a doubly symmetric section
            defined on a centred frame.
            """
            chi = (es - ei) / depth if depth > 0 else 0.0
            eps0 = ei + chi * lever
            eps0_list.append(eps0)
            chi_list.append(chi)

        # Branch 1: crush-limited
        # Positive curvature: "top" (max coord) compressed
        for ei in np.linspace(exg, emg, n_points):
            _append(ei, emb)
        for es in np.linspace(emb, emb * 0.5, n_points // 2):
            _append(emb, es)

        # Negative curvature: "bottom" (min coord) compressed
        for es in np.linspace(exg, emg, n_points):
            _append(emb, es)
        for ei in np.linspace(emb, emb * 0.5, n_points // 2):
            _append(ei, emb)

        # Branch 2: near-uniform compression
        for ev in np.linspace(emb * 0.5, emb, n_points // 4):
            _append(ev, ev)
            span = abs(emb) * 0.15
            for d in np.linspace(-span, span, 5):
                _append(ev + d, ev - d)

        # Branch 3: pure tension (no zero-strain point)
        eps_min_t = exg / max(n_points // 4, 1)
        for ev in np.linspace(eps_min_t, exg, n_points // 4):
            _append(ev, eps_min_t)
            _append(eps_min_t, ev)
            _append(exg, ev)
            _append(ev, exg)

        # Branch 4: bridge — variable compression at one edge,
        # max steel strain at the other.  Fills the N-gap between
        # crush-limited and tension branches for sections with
        # large Ac/As ratio.  Only included when include_pivot_a=True.
        if self.include_pivot_a:
            n_bridge = n_points // 2
            for comp in np.linspace(0, emb, n_bridge):
                _append(exg, comp)      # bottom tension, top crush
                _append(comp, exg)      # bottom crush, top tension

        eps0_arr = np.array(eps0_list)
        chi_arr = np.array(chi_list)

        # Phase 40 (AUD-D-1): the branches above sweep the global
        # envelope, so they reach planes on which an element is past
        # its own limit (bottom concrete at the steel's -eps_su,
        # uniform compression at eps_cu2 against pivot C, a strand in
        # compression).  Add the boundary planes the branches lack,
        # then keep only admissible states: the hull is built on what
        # the section can carry.
        ct, st = (1.0, 0.0) if direction == 'x' else (0.0, 1.0)
        xe, xc = self._extra_planes(ct, st, n_points)
        eps0_arr = np.concatenate([eps0_arr, xe])
        chi_arr = np.concatenate([chi_arr, xc])
        zeros = np.zeros_like(chi_arr)
        keep = (self._admissible(eps0_arr, chi_arr, zeros)
                if direction == 'x'
                else self._admissible(eps0_arr, zeros, chi_arr))
        if int(keep.sum()) < 3:
            raise ValueError(
                f"NMDiagram: {int(keep.sum())} of {keep.size} strain "
                f"planes are admissible (direction {direction!r}); a "
                f"domain needs at least 3.  Every swept plane takes "
                f"some element past the limit of its own law.")
        return eps0_arr[keep], chi_arr[keep]

    # ==================================================================
    #  Uniaxial N-M diagram (batch)
    # ==================================================================

    def generate(self, n_points=200, direction='x'):
        r"""
        Generate the N-M interaction diagram for a single bending
        direction.

        For ``direction='x'``: N-Mx diagram (:math:`\chi_y = 0`).
        For ``direction='y'``: N-My diagram (:math:`\chi_x = 0`).

        All strain configurations are evaluated in a **single batch
        call**, avoiding per-configuration Python-loop overhead.

        Parameters
        ----------
        n_points : int, optional
            Base resolution. Default 200.
        direction : ``'x'`` or ``'y'``, optional
            Bending direction. Default ``'x'``.

        Returns
        -------
        dict
            ``N``, ``M`` [N, N*mm], ``N_kN``, ``M_kNm``.
            Also ``Mx`` or ``My`` alias depending on direction.
            ``eps0``, ``chi``: the admissible plane behind each point,
            index-aligned with ``N`` (curvature about *direction*, the
            other curvature zero) -- Phase 41, M-6.

        Raises
        ------
        ValueError
            If *n_points* < 1 or *direction* not in ``{'x', 'y'}``.
        """
        self._validate_positive_int(n_points, "n_points")
        if direction not in ('x', 'y'):
            raise ValueError(
                f"direction must be 'x' or 'y', got {direction!r}")

        eps0_arr, chi_arr = self._ultimate_strain_configs_1d(
            direction, n_points)
        n = len(eps0_arr)

        if direction == 'x':
            Na, Mxa, Mya = self.solver.integrate_batch(
                eps0_arr, chi_arr, np.zeros(n))
            Ma = Mxa
        else:
            Na, Mxa, Mya = self.solver.integrate_batch(
                eps0_arr, np.zeros(n), chi_arr)
            Ma = Mya

        M_key = "Mx" if direction == 'x' else "My"
        return self._reduce({
            "N": Na, "M": Ma, M_key: Ma,
            "N_kN": Na / 1e3, "M_kNm": Ma / 1e6,
            f"{M_key}_kNm": Ma / 1e6,
            "direction": direction,
            "eps0": eps0_arr, "chi": chi_arr,
        }, ["M"])

    def attained_points(self, N_fixed, chi_x, chi_y, eps0_init=None):
        r"""
        ``(Mx, My)`` of the admissible design states at *N_fixed* on the
        curvatures ``(chi_x, chi_y)`` (Phase 45 G-2): each pair is
        solved for :math:`\varepsilon_0` at *N_fixed*, and only the
        converged, admissible states are returned.
        """
        cx = np.asarray(chi_x, dtype=float)
        cy = np.asarray(chi_y, dtype=float)
        if self._beyond_cap(N_fixed):
            return np.empty(0), np.empty(0)
        ftol = _feas_tol(N_fixed)
        e0, Na, Mx, My = self._solve_N_design(
            N_fixed, cx, cy, eps0_init=eps0_init, tol=ftol)
        ok = (np.abs(Na - N_fixed) <= ftol) & self._admissible(e0, cx, cy)
        return Mx[ok], My[ok]

    def attained_moment(self, N_fixed, direction='x', side=1, n_chi=200):
        r"""
        The largest moment an **admissible** state attains at axial
        force *N_fixed*, on one side, in *direction* (Phase 40,
        AUD-D-2).

        Curvatures of sign *side* are swept up to the direction's
        :math:`\chi_{\max}`, :math:`\varepsilon_0` is solved for
        :math:`N` (:meth:`_vectorized_solve_N`), the converged planes
        are filtered by :meth:`_admissible`, and the sweep is refined
        once around the best curvature.  A Newton that settles on one
        branch of a non-monotone :math:`N(\varepsilon_0)` can only
        miss a state, so the value is a lower bound of the attainable
        moment: a demand above it may be attainable, never the
        reverse.

        Returns
        -------
        float or None
            ``side * M`` of the best admissible state [N*mm], ``None``
            if no plane was found converging admissibly at *N_fixed*.
        """
        if direction == 'x':
            ct, st = 1.0, 0.0
        else:
            ct, st = 0.0, 1.0
        chi_max, _span, _p = self._chi_max_for_direction(
            ct, st, self._all_lx, self._all_ly)
        if chi_max < 1e-15 or self._beyond_cap(N_fixed):
            return None
        ftol = _feas_tol(N_fixed)
        sgn = float(side)
        chi_max = float(self._reach(N_fixed, sgn * ct, sgn * st,
                                    chi_max, design=True)[0])

        # Keep the best admissible state over every Newton start.
        starts = self._newton_starts()

        def _best(chis):
            cx, cy = chis * ct, chis * st
            m_best = np.full(chis.size, -np.inf)
            for e_start in starts:
                init = (None if e_start is None
                        else np.full(chis.size, float(e_start)))
                e0, Na, Mx, My = self._solve_N_design(
                    N_fixed, cx, cy, eps0_init=init, tol=ftol)
                ok = ((np.abs(Na - N_fixed) <= ftol)
                      & self._admissible(e0, cx, cy))
                m = side * (Mx if direction == 'x' else My)
                m_best = np.maximum(m_best, np.where(ok, m, -np.inf))
            if not np.isfinite(m_best).any():
                return None, None
            k = int(np.argmax(m_best))
            return float(m_best[k]), k

        frac = np.linspace(0.0, 1.0, n_chi) ** 2
        chis = side * chi_max * frac
        best, k = _best(chis)
        if best is None:
            return None
        lo = chis[max(k - 1, 0)]
        hi = chis[min(k + 1, n_chi - 1)]
        fine, _k = _best(np.linspace(lo, hi, n_chi))
        return best if fine is None else max(best, fine)

    def measure_concavity(self, direction='x', n_grid=None):
        r"""
        Measured non-convexity of the N-M domain in *direction*
        (Phase 40, AUD-D-2, decision D0-3 (b)).

        A dense cloud of **admissible** states -- planes on an
        ``n_grid x n_grid`` grid of edge strains over this domain's own
        strain envelope, filtered by :meth:`_admissible` -- integrated
        and handed to :func:`gensec.solver.convexity.measure_concavity`
        (method of AUDIT_ENG_01 addendum A §A.1).

        Parameters
        ----------
        direction : ``'x'`` or ``'y'``
        n_grid : int or None
            Grid size per edge; ``None`` is
            :data:`gensec.solver.convexity.N_GRID`.

        Returns
        -------
        gensec.solver.convexity.ConcavityReport
        """
        from .convexity import N_GRID, measure_concavity
        if direction not in ('x', 'y'):
            raise ValueError(
                f"direction must be 'x' or 'y', got {direction!r}")
        n_grid = N_GRID if n_grid is None else int(n_grid)
        minx, miny, maxx, maxy = self.solver.sec.bbox
        if direction == 'x':
            depth, lever = maxy - miny, self.solver.y_ref - miny
        else:
            depth, lever = maxx - minx, self.solver.x_ref - minx
        g = np.unique(np.concatenate([
            np.linspace(self._emg, self._exg, n_grid),
            np.linspace(self._emb, 0.0, n_grid // 3),
            np.linspace(0.0, min(self._exg, 0.003), n_grid // 3)]))
        EB, ET = np.meshgrid(g, g)
        EB, ET = EB.ravel(), ET.ravel()
        chi = (ET - EB) / depth
        e0 = EB + chi * lever
        zero = np.zeros_like(chi)
        cx, cy = (chi, zero) if direction == 'x' else (zero, chi)
        keep = self._admissible(e0, cx, cy)
        N, Mx, My = _integrate_chunked_parallel(
            self.solver, e0[keep], cx[keep], cy[keep])
        return measure_concavity(N, Mx if direction == 'x' else My,
                                 n_planes=e0.size)

    # ==================================================================
    #  Shared helpers for biaxial generators
    # ==================================================================

    def _build_edge_template(self, n_points):
        r"""
        Pre-build the edge-strain template shared by all curvature
        directions.

        The pattern of ``(eps_bot, eps_top)`` pairs is identical for
        every angle — only the projection parameters differ.
        Building it once eliminates per-angle Python loops.

        Four (or five) branches cover the full :math:`(N, M)` space:

        1. **Top at crush**: bottom varies from max tension to crush.
        2. **Bottom at crush**: top varies from max tension to crush.
        3. **Near-uniform compression**: both edges near crush strain.
        4. **Pure tension**: both edges in the tensile range, with
           multiple gradient variants for thorough coverage of the
           tension-dominated region.
        5. **Bridge** (optional, ``include_pivot_a=True``): one edge
           at max steel strain, the other sweeps from zero to bulk
           crush.  Bridges the axial-force gap between crush-limited
           and tension branches — critical for sections with high
           :math:`A_c / A_s` ratios.

        Parameters
        ----------
        n_points : int
            Base resolution per branch.

        Returns
        -------
        ebot : numpy.ndarray
        etop : numpy.ndarray
        """
        emg = self._emg
        exg = self._exg
        emb = self._emb
        n = n_points

        ebot_parts = []
        etop_parts = []

        # Branch 1: top at bulk crush
        b1 = np.linspace(exg, emg, n)
        ebot_parts.append(b1)
        etop_parts.append(np.full(n, emb))

        # Branch 2: bottom at bulk crush
        b2 = np.linspace(exg, emg, n)
        ebot_parts.append(np.full(n, emb))
        etop_parts.append(b2)

        # Branch 3: near-uniform compression
        n3 = n // 4
        ev3 = np.linspace(emb * 0.5, emb, n3)
        sp = abs(emb) * 0.15
        d3 = np.linspace(-sp, sp, 3)
        for ev in ev3:
            ebot_parts.append(np.array([ev]))
            etop_parts.append(np.array([ev]))
            ebot_parts.append(ev + d3)
            etop_parts.append(ev - d3)

        # Branch 4: pure tension — full coverage with gradient
        # variants to ensure thorough sampling of the tension-
        # dominated region.
        n4 = n // 2
        ev4 = np.linspace(0, exg, n4)
        # Uniform tension
        ebot_parts.append(ev4)
        etop_parts.append(ev4.copy())
        # Gradient variants
        ebot_parts.append(ev4)
        etop_parts.append(np.zeros(n4))
        ebot_parts.append(np.zeros(n4))
        etop_parts.append(ev4)
        ebot_parts.append(ev4)
        etop_parts.append(ev4 * 0.5)
        ebot_parts.append(ev4 * 0.5)
        etop_parts.append(ev4)
        # One edge at the tensile envelope, the other swept: the family
        # the uniaxial sweep has (its branch 3) and this template did
        # not.  Phase 41 (M-6): on example_staged_injection the largest
        # tension is such a plane (bottom at eps_max, top at 0.0088,
        # each element near its own limit), and the biaxial N_max was
        # 0.988 x the uniaxial one at every resolution.
        ebot_parts.append(np.full(n4, exg))
        etop_parts.append(ev4.copy())
        ebot_parts.append(ev4.copy())
        etop_parts.append(np.full(n4, exg))

        # Branch 5: bridge — variable compression at one edge,
        # max steel strain at the other.
        # Only included when include_pivot_a=True (full domain).
        if self.include_pivot_a:
            n5 = n // 2
            comp_sweep = np.linspace(0, emb, n5)
            ebot_parts.append(np.full(n5, exg))
            etop_parts.append(comp_sweep)
            ebot_parts.append(comp_sweep.copy())
            etop_parts.append(np.full(n5, exg))

        return np.concatenate(ebot_parts), np.concatenate(etop_parts)

    def _build_edge_template_mx_my(self, n_points):
        r"""
        **Asymmetric** edge-strain template for :meth:`generate_mx_my`.

        This template is deliberately **one-sided**: each branch
        produces curvatures of a single sign.  The opposite curvature
        sign is obtained naturally when the angle :math:`\theta`
        advances by :math:`\pi` — the projection axis
        :math:`p(\theta) = l_y \cos\theta - l_x \sin\theta` flips,
        swapping "bottom" and "top" fibers for the same edge-strain
        pair.

        A **symmetric** template (containing both ``(a, b)`` and
        ``(b, a)`` for every pair) makes :math:`\theta` and
        :math:`\theta + \pi` produce identical ``(N, M_x, M_y)``
        triplets.  The interpolated Mx-My contour then covers only
        one half of the moment plane — which is incorrect.

        Five branches:

        1. **Crush-limited**: bottom varies from max tension to
           crush; top fixed at :math:`\varepsilon_{cu}`.
           Covers the deep-compression N range.
        2. **Near-uniform compression**: both edges near
           :math:`\varepsilon_{cu}`, with small perturbations.
        3. **Tension**: bottom varies from 0 to max tension;
           top fixed at 0.  Covers the pure-tension N range.
        4. **Bridge**: bottom at :math:`\varepsilon_{ud}`;
           top sweeps from 0 to :math:`\varepsilon_{cu}`.
           Provides N-crossings near :math:`N \approx 0` with
           significant moments — essential for sections with
           large :math:`A_c / A_s` ratios.

        Parameters
        ----------
        n_points : int
            Base resolution per branch.

        Returns
        -------
        ebot : numpy.ndarray
        etop : numpy.ndarray
        """
        emg = self._emg
        exg = self._exg
        emb = self._emb
        n = n_points

        ebot_parts = []
        etop_parts = []

        # Branch 1: crush-limited — ONE-SIDED (no mirror).
        # Bottom edge varies from max tension to max compression;
        # top edge fixed at bulk crush.
        b1 = np.linspace(exg, emg, n)
        ebot_parts.append(b1)
        etop_parts.append(np.full(n, emb))

        # Branch 2: near-uniform compression.
        # Inherently near-symmetric (chi ≈ 0) — no issue.
        n3 = n // 4
        ev3 = np.linspace(emb * 0.5, emb, n3)
        sp = abs(emb) * 0.15
        d3 = np.linspace(-sp, sp, 5)
        for ev in ev3:
            ebot_parts.append(np.array([ev]))
            etop_parts.append(np.array([ev]))
            ebot_parts.append(ev + d3)
            etop_parts.append(ev - d3)

        # Branch 3: tension — ONE-SIDED.
        # Bottom from 0 to max tension; top at 0.
        n4 = n // 4
        ev4 = np.linspace(0, exg, n4)
        ebot_parts.append(ev4)
        etop_parts.append(np.zeros(n4))

        # Branch 4: bridge — ONE-SIDED.
        # Bottom at max steel strain; top sweeps from 0
        # to bulk crush.  Only included when include_pivot_a=True.
        if self.include_pivot_a:
            n5 = n // 2
            comp_sweep = np.linspace(0, emb, n5)
            ebot_parts.append(np.full(n5, exg))
            etop_parts.append(comp_sweep)

        return np.concatenate(ebot_parts), np.concatenate(etop_parts)

    def _chi_max_for_direction(self, cos_t, sin_t, all_lx, all_ly):
        r"""
        Maximum curvature magnitude for a given curvature direction.

        The maximum curvature is determined by the strain range that
        does not violate material limits divided by the projected
        section depth along that direction:

        .. math::

            \chi_{\max}(\theta) = \frac{\varepsilon_{\max,\text{global}}
                - \varepsilon_{\min,\text{bulk}}}
                {\text{span}(\theta)}

        where :math:`\text{span}(\theta)` is the distance between the
        extreme fibers projected onto direction :math:`\theta`.

        Parameters
        ----------
        cos_t, sin_t : float
            Direction cosines of the curvature direction angle.
        all_lx, all_ly : numpy.ndarray
            Lever arms of all fibers and rebars.

        Returns
        -------
        chi_max : float
            Maximum curvature magnitude [1/mm].
        span : float
            Projected depth [mm].
        p_min : float
            Minimum projection coordinate [mm].
        """
        proj = all_ly * cos_t - all_lx * sin_t
        p_min = proj.min()
        p_max = proj.max()
        span = p_max - p_min
        if span < 1e-10:
            return 0.0, span, p_min
        chi_max = (self._exg - self._emb) / span
        return chi_max, span, p_min

    @staticmethod
    def _section_materials(sec):
        r"""The materials of every element of *sec* (bulk zones, rebars,
        tendons): the ones whose code may reduce at the capacity."""
        out = list(sec.get_all_bulk_materials()) if hasattr(
            sec, "get_all_bulk_materials") else [sec.bulk_material]
        for group in (getattr(sec, "rebars", None) or [],
                      getattr(sec, "tendons", None) or []):
            out += [e.material for e in group
                    if getattr(e, "material", None) is not None]
        return out

    def _phi(self, e0, cx, cy):
        r"""The capacity code's factor at each plane (N-3)."""
        sv = self.solver
        return np.array([
            float(self._cap.capacity_factor(sv.sectional_state(
                float(e), float(a), float(b),
                confinement=self.confinement)).value)
            for e, a, b in zip(e0, cx, cy)], dtype=float)

    def _solve_N_design(self, N_fixed, cx, cy, eps0_init=None, tol=1e3,
                        n_fp=12, **kw):
        r"""
        :meth:`_vectorized_solve_N` at a **design** axial force (Phase
        45 N-3).

        Without a capacity code, the plain solve.  With one, the
        factor :math:`\phi` of a plane depends on its state, so each
        configuration is solved at the nominal force
        :math:`N/\phi` and :math:`\phi` re-read on the converged plane,
        until it stops moving (fixed point, at most *n_fp* passes).
        Returns the plane and its **factored** forces, so that the
        caller's test :math:`|N - N_{fixed}| \le tol` is the design
        equilibrium.
        """
        if self._cap is None:
            return self._vectorized_solve_N(N_fixed, cx, cy,
                                            eps0_init=eps0_init, tol=tol,
                                            **kw)
        phi = np.ones(cx.size)
        e0 = eps0_init
        for _ in range(n_fp):
            e0, Nn, Mx, My = self._vectorized_solve_N(
                N_fixed / phi, cx, cy, eps0_init=e0, tol=tol, **kw)
            new = self._phi(e0, cx, cy)
            moved = np.max(np.abs(new - phi)) if new.size else 0.0
            phi = new
            if moved <= 1e-9:
                break
        return e0, Nn * phi, Mx * phi, My * phi

    def _reduce(self, dom, cols):
        r"""
        The factored and cut verdict domain (Phase 45 N-3): *dom* as
        :meth:`generate` / :meth:`generate_biaxial` build it, *cols* the
        moment keys.  Unchanged without a capacity code.

        The factor is :func:`~gensec.solver.capacity_format.factor_domain`
        (per point, on its plane), the cut
        :func:`~gensec.solver.capacity_format.cut_axial`.  A cut makes
        new points (edge intersections) that are no plane's, so the
        plane keys are dropped then; the cap is kept in ``N_cap`` and
        read by the slices at N (:meth:`generate_mx_my`,
        :meth:`attained_moment`).
        """
        if self._cap is None:
            return dom
        from .capacity_format import cut_axial, factor_domain
        f = factor_domain(self._cap, self.solver, dom, self.confinement)
        P = np.column_stack([f["N"]] + [f[c] for c in cols])
        cap = self._cap.axial_cap(float(P[:, 0].min()), self.confinement)
        Pc = cut_axial(self._cap, P, self.confinement)
        if cap is not None and cap > float(P[:, 0].min()):
            self._cap_N = float(cap)
        f["capacity_format"] = self._cap.title
        f["N_cap"] = self._cap_N
        if Pc is P:
            return f
        out = {k: v for k, v in f.items()
               if k not in ("eps0", "chi", "chi_x", "chi_y", "factor")}
        out["N"], out["N_kN"] = Pc[:, 0], Pc[:, 0] / 1e3
        for j, c in enumerate(cols, start=1):
            out[c], out[f"{c}_kNm"] = Pc[:, j], Pc[:, j] / 1e6
        if "M" in cols:
            key = "Mx" if dom.get("direction", "x") == "x" else "My"
            out[key], out[f"{key}_kNm"] = Pc[:, 1], Pc[:, 1] / 1e6
        return out

    def _beyond_cap(self, N_fixed):
        r"""True when *N_fixed* is more compressive than the capacity
        code's axial cap (N-3): the cut domain has no state there."""
        if self._cap is None:
            return False
        if self._cap_N is None:
            self.generate(n_points=60)          # sets _cap_N if any
        return self._cap_N is not None and N_fixed < self._cap_N

    def _newton_starts(self):
        r"""
        Starting strains for the solve at fixed :math:`N`.

        :math:`N(\varepsilon_0)` is not monotone when a law softens or
        cracks, so one Newton start finds one branch: the elastic
        guess, compressed, and in tension.
        """
        starts = [None] + [f * self._emb for f in (0.9, 0.5, 0.1)]
        if self._exb > 0.0:
            starts.append(0.5 * self._exb)
        starts += [f * self._exg for f in (0.01, 0.1, 0.5)]
        return starts

    def _any_admissible(self, N_fixed, cx, cy, design=False):
        r"""Mask: some start converges at *N_fixed* to an admissible
        state for each curvature pair ``(cx, cy)``; at the design axial
        force (:meth:`_solve_N_design`) when *design*, else nominal."""
        solve = self._solve_N_design if design else self._vectorized_solve_N
        ftol = _feas_tol(N_fixed)
        ok = np.zeros(cx.size, dtype=bool)
        for e_start in self._newton_starts():
            init = (None if e_start is None
                    else np.full(cx.size, float(e_start)))
            e0, Na, _mx, _my = solve(
                N_fixed, cx, cy, eps0_init=init, tol=ftol)
            ok |= ((np.abs(Na - N_fixed) <= ftol)
                   & self._admissible(e0, cx, cy))
        return ok

    def _reach(self, N_fixed, cos_t, sin_t, chi0, max_doublings=12,
               design=False):
        r"""
        Curvature bound per direction at *N_fixed*, from the states the
        section actually attains (Phase 45 G-5, REVIEW_02 R-24, R-26).

        :meth:`_chi_max_for_direction` divides the whole strain
        envelope by the depth of every element, but the strain limits
        that bind are those of the elements at the extremes of the
        plane: a no-tension concrete has no tensile limit, and the
        concrete cover below the last rebar is not held to the steel
        limit.  That quotient is then below the ultimate curvature
        (plain 300x800 at -500 kN: 4.4e-6 against 2.9e-5 1/mm;
        300x500 with steel at d = 450 mm: 2.71e-5 against 2.94e-5).

        Starting from *chi0*, the curvature of each direction is
        doubled while an admissible state at *N_fixed* still exists
        there.  The result is the first curvature without one (so the
        ultimate lies above half of it), or *chi0* when *chi0* has
        none: a sweep up to it never covers less than up to *chi0*.

        Parameters
        ----------
        cos_t, sin_t, chi0 : array_like
            Direction cosines and starting curvature magnitude [1/mm].
        max_doublings : int
            Cap on the growth (factor :math:`2^{12}`), for a direction
            whose admissible states never end (a no-tension section in
            pure tension).
        design : bool
            States at the design axial force (the verdict paths:
            attained moment, Mx-My contour); else nominal (the
            sectional responses: m-chi, ductility, polar curvature).

        Returns
        -------
        numpy.ndarray
        """
        cos_t, sin_t, chi = np.broadcast_arrays(
            np.atleast_1d(np.asarray(cos_t, dtype=float)),
            np.atleast_1d(np.asarray(sin_t, dtype=float)),
            np.atleast_1d(np.asarray(chi0, dtype=float)))
        chi = chi.copy()
        grow = chi > 1e-15
        for _ in range(max_doublings):
            idx = np.flatnonzero(grow)
            if idx.size == 0:
                break
            ok = self._any_admissible(
                N_fixed, chi[idx] * cos_t[idx], chi[idx] * sin_t[idx],
                design=design)
            chi[idx[ok]] *= 2.0
            grow[idx[~ok]] = False
        return chi

    def _compute_angle_params(self, thetas, all_lx, all_ly):
        r"""
        Compute projection parameters for each curvature direction.

        Parameters
        ----------
        thetas : numpy.ndarray
            Curvature direction angles [rad].
        all_lx, all_ly : numpy.ndarray
            Lever arms of all fibers + rebars.

        Returns
        -------
        list of tuple
            ``(cos_t, sin_t, p_min, span)`` for each valid angle.
            Degenerate angles (zero span) are skipped.
        """
        params = []
        for theta in thetas:
            cos_t, sin_t = np.cos(theta), np.sin(theta)
            proj = all_ly * cos_t - all_lx * sin_t
            p_max = proj.max()
            p_min = proj.min()
            span = p_max - p_min
            if span < 1e-10:
                continue
            params.append((cos_t, sin_t, p_min, span))
        return params

    def _mega_batch_integrate(self, ebot_tmpl, etop_tmpl, angle_params):
        r"""
        Build configs for all angles and integrate in chunked
        mega-batches.

        Instead of calling :meth:`integrate_batch` once per angle
        (high per-call overhead), this method concatenates configs
        across multiple angles and processes them in large chunks.

        Parameters
        ----------
        ebot_tmpl, etop_tmpl : numpy.ndarray
            Edge-strain template arrays (identical for every angle).
        angle_params : list of tuple
            ``(cos_t, sin_t, p_min, span)`` per angle.

        Returns
        -------
        list of tuple
            ``(N_array, Mx_array, My_array)`` per angle, in the
            same order as *angle_params*.
        """
        n_per = len(ebot_tmpl)
        n_angles = len(angle_params)
        total = n_per * n_angles

        # Pre-allocate flat config arrays
        all_eps0 = np.empty(total)
        all_chi_x = np.empty(total)
        all_chi_y = np.empty(total)

        for i, (cos_t, sin_t, p_min, span) in enumerate(angle_params):
            s = i * n_per
            e = s + n_per
            chi = (etop_tmpl - ebot_tmpl) / span
            all_eps0[s:e] = ebot_tmpl - chi * p_min
            all_chi_x[s:e] = chi * cos_t
            all_chi_y[s:e] = chi * sin_t

        # Chunked integration to limit memory usage.  The cap and the
        # budget behind it live in one place, :func:`max_configs_for`,
        # so that this path and the fixed-N Newton solve cannot drift
        # apart.  The floor differs from the one written here before
        # Phase 35: it was 500 configurations, which overrode the
        # budget on finely meshed sections and so removed the bound
        # exactly where it was needed.
        max_configs = max_configs_for(self.solver.sec.n_fibers)

        all_N = np.empty(total)
        all_Mx = np.empty(total)
        all_My = np.empty(total)

        for cs in range(0, total, max_configs):
            ce = min(cs + max_configs, total)
            N_c, Mx_c, My_c = self.solver.integrate_batch(
                all_eps0[cs:ce], all_chi_x[cs:ce], all_chi_y[cs:ce])
            all_N[cs:ce] = N_c
            all_Mx[cs:ce] = Mx_c
            all_My[cs:ce] = My_c

        # Split by angle
        results = []
        for i in range(n_angles):
            s = i * n_per
            e = s + n_per
            results.append((all_N[s:e], all_Mx[s:e], all_My[s:e]))
        return results

    # ==================================================================
    #  Biaxial 3-D surface (mega-batch)
    # ==================================================================

    def generate_biaxial(self, n_angles=36, n_points_per_angle=80):
        r"""
        Generate the 3D resistance surface (N, Mx, My).

        Scans curvature directions :math:`\theta` in
        :math:`[0, 2\pi)` and, for each direction, scans curvature
        magnitudes through ultimate strain configurations.

        All directions are integrated in **chunked mega-batches**,
        reducing Python-loop overhead by an order of magnitude
        compared to per-angle batching.

        Parameters
        ----------
        n_angles : int, optional
            Number of curvature direction angles. Default 36
            (every 10°).
        n_points_per_angle : int, optional
            Strain configurations per angle. Default 80.

        Returns
        -------
        dict
            ``N`` [N], ``Mx``, ``My`` [N*mm], and ``_kN``/``_kNm``
            variants.

        Raises
        ------
        ValueError
            If *n_angles* or *n_points_per_angle* < 1.
        """
        self._validate_positive_int(n_angles, "n_angles")
        self._validate_positive_int(n_points_per_angle,
                                    "n_points_per_angle")

        thetas = np.linspace(0, 2 * np.pi, n_angles, endpoint=False)
        ebot, etop = self._build_edge_template(n_points_per_angle)
        # Phase 40 (D-1): the template's edge strains sit on the extreme
        # projections, and the admissibility filter reads the bulk at
        # the vertices of each zone region -- the geometric edges.  The
        # projections are therefore taken on those vertices too (plus
        # the point elements), not on the outermost fibre centroids:
        # anchored half a fibre inside, every crush-limited plane put
        # the true edge past eps_cu and the filter dropped it
        # (measured on the Phase 34 retrofit bench: 12240 -> 8060
        # points, Mx,max 2794 -> 1875 kNm).
        geo_x = [self._all_lx] + [lx for lx, _ly, _o
                                  in self.solver._bulk_extreme_points()]
        geo_y = [self._all_ly] + [ly for _lx, ly, _o
                                  in self.solver._bulk_extreme_points()]
        angle_params = self._compute_angle_params(
            thetas, np.concatenate(geo_x), np.concatenate(geo_y))

        # Phase 40 (AUD-D-1): the template planes of every angle, plus
        # the boundary planes it lacks, filtered to admissible states
        # BEFORE integration (a plane past a limit is not integrated).
        e0p, cxp, cyp = [], [], []
        for cos_t, sin_t, p_min, span in angle_params:
            chi = (etop - ebot) / span
            xe, xc = self._extra_planes(cos_t, sin_t, n_points_per_angle)
            chi = np.concatenate([chi, xc])
            e0p.append(np.concatenate([ebot - (etop - ebot) / span * p_min,
                                       xe]))
            cxp.append(chi * cos_t)
            cyp.append(chi * sin_t)
        all_e0 = np.concatenate(e0p)
        all_cx = np.concatenate(cxp)
        all_cy = np.concatenate(cyp)
        keep = self._admissible(all_e0, all_cx, all_cy)
        if int(keep.sum()) < 4:
            raise ValueError(
                f"NMDiagram.generate_biaxial: {int(keep.sum())} of "
                f"{keep.size} strain planes are admissible; a surface "
                f"needs at least 4.  Every swept plane takes some "
                f"element past the limit of its own law.")
        Na, Mxa, Mya = _integrate_chunked(
            self.solver, all_e0[keep], all_cx[keep], all_cy[keep])

        # Phase 44 L-3: the strain plane of every point, as generate()
        # already returns them -- a state-dependent capacity factor
        # (solver.capacity_format) is evaluated per point on its plane.
        return self._reduce({
            "eps0": all_e0[keep], "chi_x": all_cx[keep],
            "chi_y": all_cy[keep],
            "N": Na, "Mx": Mxa, "My": Mya,
            "N_kN": Na / 1e3,
            "Mx_kNm": Mxa / 1e6,
            "My_kNm": Mya / 1e6,
        }, ["Mx", "My"])

    # ==================================================================
    #  Vectorized Newton solve for fixed N
    # ==================================================================

    def _vectorized_solve_N(self, N_fixed, chi_x_arr, chi_y_arr,
                            eps0_init=None, n_iter=15, tol=1e3,
                            delta=1e-7):
        r"""
        Solve for :math:`\varepsilon_0` at fixed :math:`N` for many
        curvature configurations simultaneously.

        Uses a fully vectorized Newton–Raphson iteration: each
        iteration consists of two :meth:`integrate_batch` calls
        (one for the residual, one for the numerical Jacobian
        :math:`dN/d\varepsilon_0`), with no Python loops over
        configurations.

        The iteration exits early when all residuals satisfy
        :math:`|N - N_{\text{fixed}}| < \text{tol}`, avoiding
        unnecessary batch calls when convergence is fast.

        Both calls go through :func:`_integrate_chunked`, so neither
        the residual nor the Jacobian can materialise more than
        :data:`MAX_BATCH_ELEMENTS` elements at a time.  Chunking the
        Jacobian matters as much as chunking the residual: the
        perturbed batch is the same size as the active set, so bounding
        only the first would leave the peak untouched.

        Parameters
        ----------
        N_fixed : float
            Target axial force [N].
        chi_x_arr, chi_y_arr : numpy.ndarray
            Curvature components for each configuration [1/mm].
        eps0_init : numpy.ndarray or None
            Initial guesses.  If None, computed from elastic theory.
        n_iter : int, optional
            Maximum number of Newton iterations.  Default 15.
        tol : float, optional
            Convergence tolerance on :math:`|N - N_{\text{fixed}}|`
            [N].  Default 1000 N (= 1 kN).
        delta : float, optional
            Finite-difference step for :math:`dN/d\varepsilon_0`.
            Default 1e-7.

        Returns
        -------
        eps0 : numpy.ndarray
            Converged :math:`\varepsilon_0` for each configuration.
        N_arr : numpy.ndarray
            Axial force at convergence [N].
        Mx_arr, My_arr : numpy.ndarray
            Moments at convergence [N·mm].
        """
        sv = self.solver
        n = len(chi_x_arr)
        emb = self._emb
        # One target per configuration (Phase 45 N-3: the capacity
        # format solves each at its own nominal force N / phi).
        N_t = np.broadcast_to(np.asarray(N_fixed, dtype=float), (n,))

        # Initial guess
        if eps0_init is None:
            sec = sv.sec
            A_gross = getattr(sec, 'ideal_gross_area', sec.B * sec.H)
            E_est = 15000.0  # rough estimate for initial guess
            eps0 = N_t / max(A_gross * E_est, 1.0)
            eps0 = np.clip(eps0, emb * 1.2, -emb * 1.2)
        else:
            eps0 = eps0_init.copy()

        # Active-set Newton: only integrate non-converged configs.
        n = len(chi_x_arr)
        N_arr  = np.empty(n)
        Mx_arr = np.empty(n)
        My_arr = np.empty(n)
        active = np.ones(n, dtype=bool)

        for _ in range(n_iter):
            idx = np.nonzero(active)[0]
            if idx.size == 0:
                break
            Na, Mxa, Mya = _integrate_chunked(
                sv, eps0[idx], chi_x_arr[idx], chi_y_arr[idx])
            N_arr[idx], Mx_arr[idx], My_arr[idx] = Na, Mxa, Mya

            residual = Na - N_t[idx]
            conv = np.abs(residual) < tol
            todo = ~conv
            if todo.any():
                sub = idx[todo]
                N_pert, _, _ = _integrate_chunked(
                    sv, eps0[sub] + delta, chi_x_arr[sub], chi_y_arr[sub])
                dNde = (N_pert - Na[todo]) / delta
                good = np.abs(dNde) > 1.0
                step = np.zeros_like(dNde)
                step[good] = -residual[todo][good] / dNde[good]
                eps0[sub] += np.clip(step, -0.002, 0.002)
                active[sub[~good]] = False  # collapsed tangent → drop
            active[idx[conv]] = False       # converged → drop

        return eps0, N_arr, Mx_arr, My_arr

    # ==================================================================
    #  Mx-My contour at fixed N (mega-batch + interpolation)
    # ==================================================================

    def generate_mx_my(self, N_fixed, n_angles=72,
                       n_points_per_angle=200, n_chi=20, n_scan=None):
        # TODO: remove anything that concerns n_points_per_angle from the API, since it's not used internally.
        r"""
        Generate the Mx-My interaction contour at a fixed axial force.

        Algorithm:

        1. For each curvature direction :math:`\theta \in [0, 2\pi)`,
           sweeps curvature magnitude :math:`\chi` and solves
           :math:`\varepsilon_0` via vectorized Newton so that
           :math:`N = N_{\text{fixed}}`.
        2. Collects **all** converged :math:`(M_x, M_y)` points
           across all angles and curvatures.
        3. Builds the 2-D convex hull of the converged cloud.
        4. Resamples the hull boundary at ``n_angles`` evenly-spaced
           angular positions to produce a smooth, closed contour
           with exactly ``n_angles`` points.

        This approach guarantees that the contour is the true
        outer boundary of the capacity at :math:`N_{\text{fixed}}`,
        not limited to a single "best" point per angle.

        Parameters
        ----------
        N_fixed : float
            Fixed axial force [N].
        n_angles : int, optional
            Number of output contour points. Default 72.
        n_points_per_angle : int, optional
            Kept for API compatibility; not used internally.
        n_chi : int, optional
            Curvature magnitudes per direction. Default 20.

        Returns
        -------
        dict
            ``Mx`` [N*mm], ``My`` [N*mm], ``Mx_kNm``, ``My_kNm``,
            ``N_fixed_kN``.

        Raises
        ------
        ValueError
            If *n_angles* < 1 or *N_fixed* is not finite.

        Warnings
        --------
        RuntimeWarning
            If fewer than 3 points converge (cannot build hull).
        """
        from scipy.spatial import ConvexHull, QhullError

        self._validate_finite_float(N_fixed, "N_fixed")
        self._validate_positive_int(n_angles, "n_angles")

        all_lx = self._all_lx
        all_ly = self._all_ly

        if n_scan is None:
            n_scan = min(max(n_angles, 72), 120)
        thetas = np.linspace(0, 2 * np.pi, n_scan, endpoint=False)

        chi_x_parts = []
        chi_y_parts = []
        dirs = []

        # Phase 45 G-4 (REVIEW_02 R-6): the sweep starts at zero and is
        # dense near it.  It used to start at (1/n_chi)^0.7 of chi_max
        # (16 % at n_chi = 14): with a large steel limit chi_max is the
        # pivot-A curvature, every sample crushed the concrete under
        # ordinary compression and the contour was empty.
        # Phase 45 N-3: past the capacity code's axial cap the cut
        # domain has no state.
        if self._beyond_cap(N_fixed):
            nan = np.full(n_angles, np.nan)
            reason = (f"N = {N_fixed / 1e3:.1f} kN is beyond the axial "
                      f"cap of {self._cap.title} "
                      f"({self._cap_N / 1e3:.1f} kN): the cut domain has "
                      f"no state there")
            warnings.warn(f"generate_mx_my: {reason}.",
                          RuntimeWarning, stacklevel=2)
            return {"Mx": nan, "My": nan, "Mx_kNm": nan, "My_kNm": nan,
                    "N_fixed_kN": N_fixed / 1e3, "reason": reason}

        frac = np.linspace(0.0, 1.0, n_chi + 1) ** 2
        # Phase 45 G-5: the bound of each direction from the attained
        # states (:meth:`_reach`), not the envelope quotient alone.
        cos_all, sin_all = np.cos(thetas), np.sin(thetas)
        chi_all = self._reach(N_fixed, cos_all, sin_all, [
            self._chi_max_for_direction(c, s, all_lx, all_ly)[0]
            for c, s in zip(cos_all, sin_all)], design=True)
        for cos_t, sin_t, chi_max in zip(cos_all, sin_all, chi_all):
            if chi_max < 1e-15:
                continue
            chis = chi_max * frac
            chi_x_parts.append(chis * cos_t)
            chi_y_parts.append(chis * sin_t)
            dirs.append((cos_t, sin_t, chis))

        if len(chi_x_parts) == 0:
            Mxa = np.full(n_angles, np.nan)
            Mya = np.full(n_angles, np.nan)
            reason = "all curvature directions degenerate"
            warnings.warn(f"generate_mx_my: {reason}.",
                          RuntimeWarning, stacklevel=2)
            return {
                "Mx": Mxa, "My": Mya,
                "Mx_kNm": Mxa / 1e6, "My_kNm": Mya / 1e6,
                "N_fixed_kN": N_fixed / 1e3, "reason": reason,
            }

        all_chi_x = np.concatenate(chi_x_parts)
        all_chi_y = np.concatenate(chi_y_parts)

        # Vectorized Newton: solve eps0 for all configs at once.
        ftol = _feas_tol(N_fixed)
        eps0_sol, N_arr, Mx_arr, My_arr = self._solve_N_design(
            N_fixed, all_chi_x, all_chi_y, tol=ftol)

        # Filter converged points -- and, Phase 40 (AUD-D-1), only
        # admissible states: a curvature up to chi_max solved for N can
        # take an element past its own limit.
        conv = ((np.abs(N_arr - N_fixed) <= ftol)
                & self._admissible(eps0_sol, all_chi_x, all_chi_y))
        Mx_conv = Mx_arr[conv]
        My_conv = My_arr[conv]

        # Phase 45 G-4: second pass between the largest admissible
        # sample of each direction and the next one, so that the
        # contour reaches the ultimate state of that direction and not
        # the last coarse sample before it.
        ok = conv.reshape(len(dirs), n_chi + 1)
        rx, ry = [], []
        sub = np.linspace(0.0, 1.0, n_chi + 2)[1:-1]
        for (cos_t, sin_t, chis), row in zip(dirs, ok):
            k = np.flatnonzero(row)
            if k.size == 0 or k[-1] == n_chi:
                continue
            c = chis[k[-1]] + sub * (chis[k[-1] + 1] - chis[k[-1]])
            rx.append(c * cos_t)
            ry.append(c * sin_t)
        if rx:
            rcx, rcy = np.concatenate(rx), np.concatenate(ry)
            e0r, Nr, Mxr, Myr = self._solve_N_design(
                N_fixed, rcx, rcy, tol=ftol)
            okr = ((np.abs(Nr - N_fixed) <= ftol)
                   & self._admissible(e0r, rcx, rcy))
            Mx_conv = np.concatenate([Mx_conv, Mxr[okr]])
            My_conv = np.concatenate([My_conv, Myr[okr]])

        if len(Mx_conv) < 3:
            Mxa = np.full(n_angles, np.nan)
            Mya = np.full(n_angles, np.nan)
            reason = (f"only {len(Mx_conv)} converged points (admissible "
                      f"states) at N = {N_fixed / 1e3:.1f} kN (need >= 3): "
                      f"no state "
                      f"of the section carries this axial force with a "
                      f"moment")
            warnings.warn(f"generate_mx_my: {reason}.",
                          RuntimeWarning, stacklevel=2)
            return {
                "Mx": Mxa, "My": Mya,
                "Mx_kNm": Mxa / 1e6, "My_kNm": Mya / 1e6,
                "N_fixed_kN": N_fixed / 1e3, "reason": reason,
            }

        # Collapsed domain check: the domain degenerates at the axial limits.
        sec = self.solver.sec
        f_cd = abs(self._fcd_bulk) if self._fcd_bulk is not None else 0.0
        M_ref = f_cd * sec.B * sec.H ** 2 / 4.0
        R = float(np.hypot(Mx_conv, My_conv).max())
        if M_ref > 0 and R < _DOMAIN_DEGEN_FRAC * M_ref:
            Mxa = np.full(n_angles, np.nan)
            Mya = np.full(n_angles, np.nan)
            reason = (f"collapsed domain at N = {N_fixed / 1e3:.1f} kN "
                      f"(R = {R:.2e} N*mm < "
                      f"{_DOMAIN_DEGEN_FRAC * M_ref:.2e}); M_Rd ~ 0 at "
                      f"the axial limit")
            warnings.warn(f"generate_mx_my: {reason}.",
                          RuntimeWarning, stacklevel=2)
            return {"Mx": Mxa, "My": Mya,
                    "Mx_kNm": Mxa / 1e6, "My_kNm": Mya / 1e6,
                    "N_fixed_kN": N_fixed / 1e3, "degenerate": True,
                    "reason": reason}

        # Build convex hull of converged cloud.
        pts = np.column_stack([Mx_conv, My_conv])
        try:
            hull = ConvexHull(pts)
        except QhullError:
            Mxa = np.full(n_angles, np.nan)
            Mya = np.full(n_angles, np.nan)
            reason = f"degenerate hull at N = {N_fixed / 1e3:.1f} kN"
            warnings.warn(f"generate_mx_my: {reason}.",
                          RuntimeWarning, stacklevel=2)
            return {
                "Mx": Mxa, "My": Mya,
                "Mx_kNm": Mxa / 1e6, "My_kNm": Mya / 1e6,
                "N_fixed_kN": N_fixed / 1e3, "reason": reason,
            }

        # Extract ordered hull boundary (closed polygon).
        hv = hull.vertices
        hull_Mx = pts[hv, 0]
        hull_My = pts[hv, 1]

        # Centroid for angular parameterization.
        cx = hull_Mx.mean()
        cy = hull_My.mean()

        # Compute angle of each hull vertex from centroid.
        angles_hull = np.arctan2(hull_My - cy, hull_Mx - cx)
        order = np.argsort(angles_hull)
        hull_Mx = hull_Mx[order]
        hull_My = hull_My[order]
        angles_hull = angles_hull[order]

        # Close the polygon.
        hull_Mx = np.append(hull_Mx, hull_Mx[0])
        hull_My = np.append(hull_My, hull_My[0])
        angles_hull = np.append(angles_hull,
                                angles_hull[0] + 2 * np.pi)

        # Resample at n_angles evenly-spaced angular positions.
        target_angles = np.linspace(
            angles_hull[0], angles_hull[0] + 2 * np.pi,
            n_angles, endpoint=False)

        Mxa = np.interp(target_angles, angles_hull, hull_Mx,
                         period=2 * np.pi)
        Mya = np.interp(target_angles, angles_hull, hull_My,
                         period=2 * np.pi)

        # Phase 45 G-2: the hull vertices themselves, for the verdicts.
        # The resampled polygon is inscribed in the hull (its points are
        # on the hull's edges, its chords inside): on D1_plastic_rho4 at
        # N = -1000 kN it reaches 605.2 kNm along Mx where a state
        # attains 610.7, more than the attained check's tolerance.
        return {
            "Mx": Mxa, "My": Mya,
            "Mx_kNm": Mxa / 1e6, "My_kNm": Mya / 1e6,
            "hull_Mx": pts[hv, 0], "hull_My": pts[hv, 1],
            "N_fixed_kN": N_fixed / 1e3,
            "degenerate": False,
        }

    # ==================================================================
    #  Fast Mx-My slice from pre-computed 3D surface
    # ==================================================================

    @staticmethod
    def slice_mx_my_at_N(nm_3d, N_fixed_kN, n_angles=72,
                         band_kN=None):
        r"""
        Slice the 3D resistance surface at a fixed N level.

        Instead of re-running the full vectorised Newton solve (as
        :meth:`generate_mx_my` does), the convex hull of the existing
        ``(N, Mx, My)`` point cloud is cut by the plane at
        ``N_fixed_kN`` (:func:`hull_slice_at_N`).

        Phase 45 G-3 (REVIEW_02 R-37): the slice is exact.  It used to
        be the 2-D hull of the cloud points within a band of N (5 % of
        the N range): near the compression limit the band takes in
        points of lower |N|, whose moments are larger, and the slice
        overstated the contour by 22 % at N = -2400 kN on a 400 x 600
        column (review s12).

        Typical cost: a few ms (3-D ConvexHull of the cloud + edge
        intersections), versus ~200 ms for a fresh ``generate_mx_my``.
        Designed for the GUI N-slider.

        Parameters
        ----------
        nm_3d : dict
            Output of :meth:`generate_biaxial`.  Must contain
            ``N_kN``, ``Mx_kNm``, ``My_kNm``.
        N_fixed_kN : float
            Target axial force [kN].
        n_angles : int, optional
            Angular resolution of the output contour.  Default 72.
        band_kN : float or None, optional
            Ignored since Phase 45 (the slice is exact); kept so that
            existing callers do not break.

        Returns
        -------
        dict or None
            Same shape as :meth:`generate_mx_my` output (``Mx``,
            ``My``, ``Mx_kNm``, ``My_kNm``, ``hull_Mx``, ``hull_My``,
            ``N_fixed_kN``), or ``None`` if the plane misses the hull.
        """
        del band_kN
        P = np.column_stack([np.asarray(nm_3d["Mx_kNm"], float),
                             np.asarray(nm_3d["My_kNm"], float),
                             np.asarray(nm_3d["N_kN"], float)])
        try:
            hull3 = ConvexHull(P)
        except QhullError:
            return None
        bnd = hull_slice_at_N(P, hull3.simplices, float(N_fixed_kN))
        if bnd is None or len(bnd) < 3:
            return None
        hull_Mx, hull_My = bnd[:, 0], bnd[:, 1]

        # Centroid for angular parameterization.
        cx = hull_Mx.mean()
        cy = hull_My.mean()
        angles_hull = np.arctan2(hull_My - cy, hull_Mx - cx)
        order = np.argsort(angles_hull)
        hull_Mx = hull_Mx[order]
        hull_My = hull_My[order]
        angles_hull = angles_hull[order]

        # Close polygon.
        hull_Mx = np.append(hull_Mx, hull_Mx[0])
        hull_My = np.append(hull_My, hull_My[0])
        angles_hull = np.append(angles_hull,
                                angles_hull[0] + 2 * np.pi)

        # Resample at n_angles evenly-spaced positions.
        target = np.linspace(angles_hull[0],
                             angles_hull[0] + 2 * np.pi,
                             n_angles, endpoint=False)
        Mxa = np.interp(target, angles_hull, hull_Mx,
                         period=2 * np.pi)
        Mya = np.interp(target, angles_hull, hull_My,
                         period=2 * np.pi)

        # Return in Nmm + kNm for consistency with generate_mx_my.
        return {
            "Mx": Mxa * 1e6, "My": Mya * 1e6,
            "Mx_kNm": Mxa, "My_kNm": Mya,
            "hull_Mx": bnd[:, 0] * 1e6, "hull_My": bnd[:, 1] * 1e6,
            "N_fixed_kN": float(N_fixed_kN),
        }

    # ==================================================================
    #  Per-demand utilization ratio
    # ==================================================================

    def eta_demand(self, N_demand, Mx_demand, My_demand,
                   n_angles=72, n_points_per_angle=200):
        r"""
        Utilization ratio and ductility for a single demand point.

        Generates the Mx-My contour at :math:`N = N_d` via
        :meth:`generate_mx_my` (sweep + interpolation), builds a
        2-D convex hull, and computes the ray-cast intersection
        to find :math:`\eta_{2D}`.

        Using the same contour algorithm as the plotted contour
        guarantees that the :math:`\eta` value is **consistent**
        with the visual output.

        Parameters
        ----------
        N_demand : float
            Design axial force [N].
        Mx_demand, My_demand : float
            Design moments [N·mm].
        n_angles : int, optional
            Number of curvature directions for the contour.
            Default 72.
        n_points_per_angle : int, optional
            Strain scan resolution per direction.  Default 200.

        Returns
        -------
        dict
            ``eta`` — utilization ratio (:math:`\eta_{2D}` at
            :math:`N = N_d`; < 1 safe, > 1 unsafe).
            ``M_Rd_kNm`` — capacity on the contour boundary in
            the demand direction [kN·m].
            ``M_Ed_kNm`` — demand resultant [kN·m].
            ``alpha_deg`` — demand moment direction [°].
            ``ductility`` — :math:`\mu = \chi_u / \chi_y` at
            :math:`N_d` in the curvature direction closest to
            :math:`\alpha`.

        Raises
        ------
        ValueError
            If any input is non-finite.
        """
        from scipy.spatial import ConvexHull, QhullError

        self._validate_finite_float(N_demand, "N_demand")
        self._validate_finite_float(Mx_demand, "Mx_demand")
        self._validate_finite_float(My_demand, "My_demand")

        M_Ed = np.sqrt(Mx_demand**2 + My_demand**2)
        alpha = np.arctan2(My_demand, Mx_demand)

        # Generate Mx-My contour at N = N_demand using the same
        # sweep + interpolation algorithm used for plotting.  First,
        # whatever the moment (Phase 45 G-7, REVIEW_02 R-52): an N no
        # state carries has no contour, and a demand there is not
        # computable -- a pure axial overload is not eta = 0.
        mxmy = self.generate_mx_my(
            N_demand, n_angles=n_angles,
            n_points_per_angle=n_points_per_angle)
        Mxa = mxmy.get("hull_Mx", mxmy["Mx"])
        Mya = mxmy.get("hull_My", mxmy["My"])

        # Filter NaN points (directions with no N-crossing)
        valid = np.isfinite(Mxa) & np.isfinite(Mya)
        Mxa = Mxa[valid]
        Mya = Mya[valid]

        if len(Mxa) < 3:
            reason = mxmy.get("reason", "fewer than 3 valid contour points")
            warnings.warn(
                f"eta_demand: no Mx-My contour at "
                f"N={N_demand / 1e3:.1f} kN ({reason}); not computable.",
                RuntimeWarning,
                stacklevel=2,
            )
            return {"eta": float('inf'), "M_Rd_kNm": 0.0,
                    "M_Ed_kNm": M_Ed / 1e6,
                    "alpha_deg": np.degrees(alpha),
                    "ductility": None,
                    "not_computable": True, "reason": reason}

        if M_Ed < 1e-6:
            return {"eta": 0.0, "M_Rd_kNm": 0.0,
                    "M_Ed_kNm": 0.0, "alpha_deg": 0.0,
                    "ductility": None}

        # 2-D convex hull and ray-cast.
        pts = np.column_stack([Mxa, Mya])
        try:
            hull = ConvexHull(pts)
        except QhullError:
            # Degenerate hull: all points are collinear or
            # coincident.  This can happen for very thin sections
            # or pathological N levels.
            warnings.warn(
                f"eta_demand: convex hull degenerate at "
                f"N={N_demand / 1e3:.1f} kN (points may be "
                f"collinear). Returning eta=inf.",
                RuntimeWarning,
                stacklevel=2,
            )
            return {"eta": float('inf'), "M_Rd_kNm": 0.0,
                    "M_Ed_kNm": M_Ed / 1e6,
                    "alpha_deg": np.degrees(alpha),
                    "ductility": None}

        d = np.array([Mx_demand, My_demand], dtype=float)
        eqs = hull.equations
        A = eqs[:, :-1]
        c = eqs[:, -1]
        denom = A @ d
        numer = -c
        valid_mask = np.abs(denom) > 1e-15
        t = np.full_like(denom, np.inf)
        t[valid_mask] = numer[valid_mask] / denom[valid_mask]
        t[t <= 1e-12] = np.inf
        t_bnd = float(np.min(t))

        if t_bnd == np.inf or t_bnd <= 0:
            eta = float('inf')
            M_Rd = 0.0
        else:
            eta = 1.0 / t_bnd
            M_Rd = M_Ed / eta

        # Ductility at the curvature direction closest to α.
        ductility = self._ductility_at_direction(N_demand, alpha)

        return {
            "eta": eta,
            "M_Rd_kNm": M_Rd / 1e6,
            "M_Ed_kNm": M_Ed / 1e6,
            "alpha_deg": np.degrees(alpha),
            "ductility": ductility,
        }

    def _ductility_at_direction(self, N_demand, theta, n_chi=30):
        r"""
        Compute ductility :math:`\mu = \chi_u / \chi_y` at a given
        curvature direction and axial force.

        Sweeps curvature from zero to the strain-limit-derived
        maximum along direction :math:`\theta`, solving for
        :math:`\varepsilon_0` at each step.  Detects the first
        rebar yield and the first material strain limit violation.

        Parameters
        ----------
        N_demand : float
            Axial force [N].
        theta : float
            Curvature direction [rad].
        n_chi : int, optional
            Number of curvature steps.  Default 30.

        Returns
        -------
        float or None
            Ductility ratio, or None if yield or ultimate cannot
            be detected.
        """
        sv = self.solver
        exg = self._exg
        emb = self._emb

        cos_t = np.cos(theta)
        sin_t = np.sin(theta)
        proj = self._all_ly * cos_t - self._all_lx * sin_t
        span = proj.max() - proj.min()
        if span < 1e-10:
            return None
        chi_max = float(self._reach(N_demand, cos_t, sin_t,
                                    (exg - emb) / span)[0])
        chis = np.linspace(chi_max / n_chi, chi_max, n_chi)
        cx = chis * cos_t
        cy = chis * sin_t

        eps0_arr, N_arr, _, _ = self._vectorized_solve_N(
            N_demand, cx, cy, n_iter=15)
        conv = np.abs(N_arr - N_demand) < 1e3

        if self._eps_yd_min is None:
            return None

        chi_yield = None
        chi_ult = None
        for j in range(len(chis)):
            if not conv[j]:
                continue
            eb, er = sv.strain_field(eps0_arr[j], cx[j], cy[j])
            # The ultimate is a material limit, so the bulk is measured
            # at the argument its law reads (F-M3); the rebar is not,
            # its law reads the section strain.
            eb = eb + sv.bulk_strain_offset()
            all_eps = (np.concatenate([eb, er])
                       if len(er) > 0 else eb)

            # Yield detection: single comparison against
            # pre-computed minimum yield strain.
            if chi_yield is None and len(er) > 0:
                if np.abs(er).max() >= self._eps_yd_min * 0.99:
                    chi_yield = chis[j]

            if chi_ult is None:
                if (all_eps.min() <= emb * 0.99
                        or all_eps.max() >= exg * 0.99):
                    chi_ult = chis[j]

        if chi_yield is not None and chi_ult is not None:
            return abs(chi_ult / chi_yield)
        return None

    # ==================================================================
    #  Moment-curvature diagram (analytical Jacobian in Newton)
    # ==================================================================

    def generate_moment_curvature(self, N_fixed, chi_max=None,
                                  n_chi=100, direction='x'):
        r"""
        Generate the moment-curvature diagram at fixed axial force.

        Scans curvature :math:`\chi` from 0 to the ultimate value
        (where a material strain limit is reached), tracking the
        moment response.  Key points (first yield, ultimate) are
        identified.

        The inner Newton iteration for :math:`\varepsilon_0` at each
        curvature step uses the **analytical tangent** from
        :meth:`FiberSolver.integrate_with_tangent`, halving the
        integrate calls compared to a finite-difference approach.

        Parameters
        ----------
        N_fixed : float
            Fixed axial force [N]. Negative = compression.
        chi_max : float, optional
            Maximum curvature to scan [1/mm]. If ``None``, computed
            automatically from strain limits.
        n_chi : int, optional
            Number of curvature steps. Default 100.
        direction : str, optional
            ``'x'`` for Mx-chi_x (default) or ``'y'`` for My-chi_y.

        Returns
        -------
        dict
            ``chi`` [1/mm], ``M`` [N*mm], ``M_kNm``, ``chi_km``
            [1/km], ``eps_min``, ``eps_max`` (extreme strains at each
            step), ``N_fixed_kN``, ``direction``,
            cracking/yield/ultimate points for both positive and
            negative curvature branches, and ductility ratios
            ``ductility_pos``, ``ductility_neg``.

        Raises
        ------
        ValueError
            If *N_fixed* is not finite, *n_chi* < 1, or
            *direction* not in ``{'x', 'y'}``.
        """
        self._validate_finite_float(N_fixed, "N_fixed")
        self._validate_positive_int(n_chi, "n_chi")
        if direction not in ('x', 'y'):
            raise ValueError(
                f"direction must be 'x' or 'y', got {direction!r}")

        sec = self.solver.sec

        # Default window (Phase 45 G-5, REVIEW_02 R-26): the envelope
        # quotient of :meth:`_chi_max_for_direction` grown per sign by
        # :meth:`_reach` to the first curvature with no admissible
        # state at N_fixed.  The quotient alone is not an upper bound
        # of the ultimate curvature: the cover below the last rebar is
        # not held to the steel limit (300x500, d = 450: 2.71e-5
        # against chi_u = 2.94e-5), and the ultimate fell outside.
        if chi_max is None:
            cos_t, sin_t = (1.0, 0.0) if direction == 'x' else (0.0, 1.0)
            chi_max, span, _ = self._chi_max_for_direction(
                cos_t, sin_t, self._all_lx, self._all_ly)
            if not np.isfinite(chi_max) or chi_max <= 0.0:
                # R-58 #6 (Phase 43): a degenerate projection (zero span
                # in this direction) has no ultimate curvature; the
                # heuristic |eps_cu| / (0.3 d) * 1.5 that stood here
                # scanned a window of no physical meaning.
                raise ValueError(
                    f"moment-curvature in direction {direction!r}: the "
                    f"section has no extent across it (scan limit "
                    f"{chi_max!r}), so no ultimate curvature exists.  "
                    f"Pass chi_max explicitly to scan anyway.")
            chi_pos, chi_neg = self._reach(
                N_fixed, [cos_t, -cos_t], [sin_t, -sin_t], chi_max)
            to_ultimate = True
        else:
            chi_pos = chi_neg = chi_max
            to_ultimate = False

        # Cracking strain, resolved **per bulk zone** (F-M1).  See
        # :meth:`_cracking_strain_field` for the sourcing chain and for
        # why the threshold cannot be a single number on a section that
        # has more than one concrete.
        eps_cr = self._cracking_strain_field(sec)

        # Scan both positive and negative curvature
        results_pos = self._scan_window(
            N_fixed, chi_pos, n_chi, direction, eps_cr, to_ultimate)
        results_neg = self._scan_window(
            N_fixed, -chi_neg, n_chi, direction, eps_cr, to_ultimate)

        # Merge: negative reversed + positive
        chi_all = np.concatenate([
            results_neg["chi"][::-1], results_pos["chi"][1:]])
        M_all = np.concatenate([
            results_neg["M"][::-1], results_pos["M"][1:]])
        eps_min_all = np.concatenate([
            results_neg["eps_min"][::-1],
            results_pos["eps_min"][1:]])
        eps_max_all = np.concatenate([
            results_neg["eps_max"][::-1],
            results_pos["eps_max"][1:]])

        # Ductility ratios: μ = χ_ultimate / χ_yield
        mu_pos = None
        mu_neg = None
        y_pos = results_pos.get("yield_chi")
        u_pos = results_pos.get("ultimate_chi")
        y_neg = results_neg.get("yield_chi")
        u_neg = results_neg.get("ultimate_chi")
        if (y_pos is not None and u_pos is not None
                and abs(y_pos) > 0):
            mu_pos = abs(u_pos / y_pos)
        if (y_neg is not None and u_neg is not None
                and abs(y_neg) > 0):
            mu_neg = abs(u_neg / y_neg)

        return {
            "chi": chi_all,
            "M": M_all,
            "M_kNm": M_all / 1e6,
            "chi_km": chi_all * 1e6,  # 1/mm -> 1/km
            "eps_min": eps_min_all,
            "eps_max": eps_max_all,
            "N_fixed_kN": N_fixed / 1e3,
            "direction": direction,
            "cracking_chi_pos": results_pos.get("cracking_chi"),
            "cracking_M_pos": results_pos.get("cracking_M"),
            "cracking_chi_neg": results_neg.get("cracking_chi"),
            "cracking_M_neg": results_neg.get("cracking_M"),
            "yield_chi_pos": y_pos,
            "yield_M_pos": results_pos.get("yield_M"),
            "ultimate_chi_pos": u_pos,
            "ultimate_M_pos": results_pos.get("ultimate_M"),
            "yield_chi_neg": y_neg,
            "yield_M_neg": results_neg.get("yield_M"),
            "ultimate_chi_neg": u_neg,
            "ultimate_M_neg": results_neg.get("ultimate_M"),
            "ductility_pos": mu_pos,
            "ductility_neg": mu_neg,
            "diagnostics_pos": results_pos.get("diagnostics"),
            "diagnostics_neg": results_neg.get("diagnostics"),
        }

    # ------------------------------------------------------------------
    # Cracking threshold — one per bulk zone
    # ------------------------------------------------------------------

    @staticmethod
    def _zone_cracking_strain(material):
        r"""
        Mean cracking strain of one bulk material.

        Sourcing chain, first hit wins:

        1. the code-neutral ``mean_cracking_strain`` the material's
           bridge attaches (the mean :math:`f_{ct}/E_c` of its code's
           table).  Kept first because the **mean** values are the appropriate
           model for the first-cracking serviceability event on the
           uncracked section — independently of whether the *design*
           constitutive law models tension (``enable_tension``);
        2. the material's own declared tensile law: a custom
           :class:`~gensec.materials.concrete.Concrete` with
           ``fct > 0`` and ``Ec > 0`` exposes
           :math:`\varepsilon_{ct} = f_{ct}/E_c`.  By definition this
           is the cracking model the user intends — whether they fed
           mean or design values is their declaration;
        3. neither available (e.g. ``fct = 0``): this material carries
           no cracking information.  ``None`` is returned rather than a
           guess.

        Parameters
        ----------
        material : Material
            A bulk material.

        Returns
        -------
        float or None
            :math:`\varepsilon_{cr}`, or ``None`` when the material
            declares no cracking information.
        """
        # Phase 44 L-3 (D8): a code-neutral attribute the material's
        # bridge attaches (the mean f_ct / E_c of its code's table), not
        # the code's property bundle.
        eps_cr = getattr(material, 'mean_cracking_strain', None)
        if eps_cr is not None and eps_cr > 0:
            return float(eps_cr)
        eps_ct = getattr(material, 'eps_ct', None)
        if eps_ct is not None and eps_ct > 0:
            return float(eps_ct)
        return None

    def _cracking_strain_field(self, sec):
        r"""
        Per-fiber cracking threshold for the whole bulk mesh.

        A cross-section with a cast sequence has more than one
        concrete: the zone cast later is a different mix at a different
        age, hence a different :math:`f_{ctm}` and a different
        :math:`E_{cm}`.  Resolving a single :math:`\varepsilon_{cr}`
        from ``sec.bulk_material`` — zone 0 — and comparing it against
        the pooled fibres of every zone therefore asks the wrong
        question of every fibre outside zone 0 (**F-M1**).  On the
        C45 + C30 composite of ``example_composite_topping`` the
        threshold applied to the topping was 18.6 % too high, and the
        resulting cracking moment non-conservative.

        Each zone is resolved independently through
        :meth:`_zone_cracking_strain` and broadcast onto its own
        fibres via :attr:`~gensec.geometry.GenericSection.mat_indices`.
        A zone that declares no cracking information gets
        :math:`+\infty`, which never triggers: its silence is confined
        to its own fibres instead of suppressing detection for the
        whole section.

        Parameters
        ----------
        sec : GenericSection

        Returns
        -------
        numpy.ndarray or None
            Threshold per bulk fiber, shape ``(n_fibers,)``.  ``None``
            when **no** zone declares cracking information — the
            honest case, in which no marker is drawn and the diagnosis
            reports ``no_cracking_properties``.
        """
        materials = [sec.bulk_material] + [
            entry[1] for entry in sec.bulk_materials]
        per_zone = [self._zone_cracking_strain(m) for m in materials]
        if all(value is None for value in per_zone):
            return None

        # ``mat_indices`` and ``bulk_materials`` are declared attributes
        # of :class:`~gensec.geometry.GenericSection`, so they are read
        # directly: a ``getattr`` default here could never fire and
        # would only hide a section that violated its own contract.
        mat_indices = np.asarray(sec.mat_indices, dtype=int)
        table = np.array(
            [np.inf if value is None else value for value in per_zone],
            dtype=float)
        if mat_indices.size and int(mat_indices.max()) >= table.size:
            raise ValueError(
                f"mat_indices references zone "
                f"{int(mat_indices.max())} but only {table.size} bulk "
                f"materials are declared; the zone map and the material "
                f"list disagree."
            )
        return table[mat_indices]

    # ------------------------------------------------------------------
    # METHOD 1 — _scan_chi  (fallback)
    # ------------------------------------------------------------------

    def _scan_chi(self, N_fixed, chi_start, chi_end, n_points,
                  direction, eps_cr=None):
        r"""
        Internal: scan curvature from chi_start to chi_end,
        solving for eps0 at each step to maintain N = N_fixed.

        Uses Newton iteration with warm-start from previous step,
        falling back to scan-and-bisect if Newton fails.  The
        Newton step uses the **analytical tangent** from
        :meth:`FiberSolver.integrate_with_tangent`.

        Yield detection uses the pre-computed minimum yield strain
        :math:`\varepsilon_{yd,\min}` and a single
        ``np.abs(er).max()`` comparison per step, avoiding inner
        loops over rebar groups.

        Parameters
        ----------
        N_fixed : float
            Target axial force [N].
        chi_start, chi_end : float
            Curvature range [1/mm].
        n_points : int
            Number of curvature steps.
        direction : str
            ``'x'`` or ``'y'``.
        eps_cr : float or None
            Cracking strain of concrete (positive, tensile).
            If provided, the first-cracking point is detected.

        Returns
        -------
        dict
            Curvature scan results with the following keys:

            ``chi`` : numpy.ndarray
                Scanned curvatures [1/mm], shape ``(n_points,)``.
            ``M`` : numpy.ndarray
                Bending moment about the requested direction at
                each step [N.mm].
            ``eps_min`` : numpy.ndarray
                Most compressive fibre strain at each step.
            ``eps_max`` : numpy.ndarray
                Most tensile fibre strain at each step.
            ``yield_chi`` : float or None
                Curvature at first rebar yield, or ``None`` if not
                reached within the scan.
            ``yield_M`` : float or None
                Moment at first rebar yield.
            ``ultimate_chi`` : float or None
                Curvature at which a material strain limit is first
                reached (concrete crushing or steel rupture), or
                ``None`` if not reached.
            ``ultimate_M`` : float or None
                Moment at the ultimate curvature.
            ``cracking_chi`` : float or None
                Curvature at first concrete cracking, or ``None``
                (requires ``eps_cr``).
            ``cracking_M`` : float or None
                Moment at first cracking.
        """
        sec = self.solver.sec
        exg = self._exg
        emb = self._emb
        sv = self.solver

        chis = np.linspace(chi_start, chi_end, n_points)
        Ms = np.zeros(n_points)
        eps_mins = np.zeros(n_points)
        eps_maxs = np.zeros(n_points)

        yield_chi = None
        yield_M = None
        ultimate_chi = None
        ultimate_M = None
        cracking_chi = None
        cracking_M = None

        # Initial eps0 estimate
        if abs(chi_start) < 1e-15:
            A_ideal_gross = getattr(sec, 'ideal_gross_area',
                                    sec.B * sec.H)
            eps0_guess = N_fixed / (A_ideal_gross * 15000)
            eps0_guess = np.clip(eps0_guess, emb, -emb)
        else:
            eps0_guess = 0.0

        for k, chi in enumerate(chis):
            if direction == 'x':
                chi_x, chi_y = chi, 0.0
            else:
                chi_x, chi_y = 0.0, chi

            # Solve for eps0 such that N(eps0, chi_x, chi_y) = N_fixed
            eps0 = self._solve_eps0_for_N(
                sv, N_fixed, chi_x, chi_y, eps0_guess, emb)

            N, Mx, My = sv.integrate(eps0, chi_x, chi_y)
            if abs(N - N_fixed) > _feas_tol(N_fixed):
                # Target N unreachable at this curvature: drop the point.
                Ms[k] = np.nan
                eps_mins[k] = np.nan
                eps_maxs[k] = np.nan
                continue          # keep previous eps0_guess; skip event detection
            M = Mx if direction == 'x' else My
            Ms[k] = M
            eps0_guess = eps0  # warm-start

            # Track extreme strains.  The bulk is measured at the
            # argument its own law reads — cracking, crushing and the
            # ultimate are all material properties (F-M3) — and the
            # rebar at the section strain, which is what its law reads.
            # The two scan methods must not be able to disagree about
            # an event, so this line mirrors the vectorized one exactly.
            eb, er = sv.strain_field(eps0, chi_x, chi_y)
            eb = eb + sv.bulk_strain_offset()
            all_eps = (np.concatenate([eb, er])
                       if len(er) > 0 else eb)
            eps_mins[k] = all_eps.min()
            eps_maxs[k] = all_eps.max()
            # The tendon at its own argument, eps_sec + eps_init (N-2).
            # ``eps_min``/``eps_max`` above stay the bulk+rebar extremes
            # they have always been: they are a reported diagnostic with
            # downstream consumers, and what had to change is the
            # criterion, not the report.
            if sv._has_tendons:
                et_row = (sv._tendon_section_strain(eps0, chi_x, chi_y)
                          + sv._eps_init_tendon)[None, :]
            else:
                et_row = np.empty((1, 0), dtype=float)

            # Detect first cracking
            if (cracking_chi is None and eps_cr is not None
                    and abs(chi) > 0):
                # ``eps_cr`` is a per-fiber field on a multi-zone
                # section and a scalar on a single-material one; the
                # elementwise comparison covers both, and the two scan
                # methods must not be able to disagree about an event.
                if np.any(eb >= eps_cr):
                    cracking_chi = chi
                    cracking_M = M

            # Detect first yield — single comparison against
            # pre-computed eps_yd_min (no inner loop over rebars).
            if (yield_chi is None
                    and self._eps_yd_min is not None
                    and len(er) > 0
                    and abs(chi) > 0):
                if np.abs(er).max() >= self._eps_yd_min * 0.99:
                    yield_chi = chi
                yield_M = M

            # Detect ultimate.  Every element class against its OWN
            # limits, through the solver's single home (N-2).  The two
            # scan methods must not be able to disagree about an event,
            # so both go through ``_ultimate_by_group``.
            if ultimate_chi is None and abs(chi) > 0:
                if bool(_ultimate_by_group(
                        sv, eb[None, :], er[None, :], et_row)[0]):
                    ultimate_chi = chi
                    ultimate_M = M

        return {
            "chi": chis, "M": Ms,
            "eps_min": eps_mins, "eps_max": eps_maxs,
            "yield_chi": yield_chi, "yield_M": yield_M,
            "ultimate_chi": ultimate_chi, "ultimate_M": ultimate_M,
            "cracking_chi": cracking_chi, "cracking_M": cracking_M,
        }


    # ------------------------------------------------------------------
    # METHOD 1 — _scan_chi_vectorized   (replaces _scan_chi calls)
    # ------------------------------------------------------------------

    def _scan_window(self, N_fixed, chi_end, n_chi, direction, eps_cr,
                     to_ultimate):
        r"""
        Curvature scan from 0 to *chi_end*; with *to_ultimate*, the
        curve is scanned again up to the ultimate state when one is
        found inside the window (Phase 45 G-5).

        The default window of :meth:`generate_moment_curvature` ends at
        the first curvature of :meth:`_reach` with no admissible state,
        up to twice the ultimate one; past the ultimate a law may carry
        no stress and the samples there are not states of the section
        (300x500 RC at N = 0: M = 0 against 197 kNm).  The events are
        those of the first scan, the ultimate located at the limit
        (:meth:`_event_at_limit`); the curve, cracking and yield are
        those of the second, at the full *n_chi* resolution.
        """
        r = self._scan_chi_vectorized(N_fixed, 0, chi_end, n_chi,
                                      direction, eps_cr=eps_cr)
        u = r["ultimate_chi"]
        if not to_ultimate or u is None or abs(u) >= abs(chi_end):
            return r
        f = self._scan_chi_vectorized(N_fixed, 0, u, n_chi, direction,
                                      eps_cr=eps_cr)
        f["ultimate_chi"], f["ultimate_M"] = u, r["ultimate_M"]
        f["ultimate_eps0"] = r["ultimate_eps0"]
        f["diagnostics"]["ultimate_reason"] = None
        # The last sample IS the ultimate state: take the continued one,
        # a cold Newton there may land on the crushed branch.
        e0 = np.array([r["ultimate_eps0"]])
        cc, z = np.array([u]), np.zeros(1)
        eb, er, _et = self._scan_strains(
            e0, *((cc, z) if direction == 'x' else (z, cc)))
        pool = np.concatenate([eb, er], axis=1)
        f["M"][-1] = r["ultimate_M"]
        f["eps_min"][-1], f["eps_max"][-1] = pool.min(), pool.max()
        return f

    def _scan_strains(self, eps0, chi_x, chi_y):
        r"""
        Bulk, rebar and tendon strains of the planes
        ``(eps0, chi_x, chi_y)``, each at the argument its own law
        reads, shaped ``(n, n_k)``.

        Every criterion on them -- cracking, yield, ultimate -- is a
        property of the MATERIAL, so the bulk carries the zone's
        imposed-strain field (``bulk_eps_init`` and the locked-in plane
        of ``bulk_planes``, asked of the solver as
        ``strains_within_limits`` does, F-M3); the steel reads the
        section strain; the tendon carries its own initial strain
        (N-2).
        """
        sv = self.solver
        eb = (eps0[:, None]
              + chi_x[:, None] * sv._ly_bulk[None, :]
              - chi_y[:, None] * sv._lx_bulk[None, :]
              + sv.bulk_strain_offset())
        if len(sv.sec.y_rebars) > 0:
            er = (eps0[:, None]
                  + chi_x[:, None] * sv._ly_rebar[None, :]
                  - chi_y[:, None] * sv._lx_rebar[None, :])
        else:
            er = np.empty((eps0.size, 0), dtype=np.float64)
        if sv._has_tendons:
            et = (eps0[:, None]
                  + chi_x[:, None] * sv._ly_tendon[None, :]
                  - chi_y[:, None] * sv._lx_tendon[None, :]
                  + sv._eps_init_tendon[None, :])
        else:
            et = np.empty((eps0.size, 0), dtype=np.float64)
        return eb, er, et

    def _event_at_limit(self, N_fixed, direction, chis, Ms, eps0, valid,
                        ratio, ratio_of, n_sub=16, n_pass=3):
        r"""
        Curvature and moment at which *ratio* (an element strain over
        its limit) reaches 1, at *N_fixed* (Phase 45 G-6, REVIEW_02
        R-29).

        The bracket is the first valid step with ``ratio >= 1`` and the
        step before it; it is narrowed *n_pass* times by walking *n_sub*
        states up from its lower end, each Newton started from the
        state before it (continuation: past a law's limit
        :math:`N(\varepsilon_0)` has a second, crushed branch, and an
        elastic start lands on it -- measured on the R-29 section,
        133 for 197 kNm), a state that does not converge at *N_fixed*
        counting as past the limit.  The first walk may go past the
        first step at the limit, up to four scan steps: that step was
        solved from an elastic start and may itself sit on the crushed
        branch while the continued state is still below the limit.  The returned state is the last one
        below the limit, within :math:`(1/(n_{sub}+1))^{n_{pass}}` of a
        step of it.  The first step is returned as it stands when the
        step before it is not a valid state below the limit.

        Returns
        -------
        (float, float, float) or (None, None, None)
            Curvature, moment and :math:`\varepsilon_0` of the state.
        """
        hit = valid & (ratio >= 1.0)
        if not np.any(hit):
            return None, None, None
        k = int(np.argmax(hit))
        if k == 0 or not valid[k - 1] or not ratio[k - 1] < 1.0:
            return float(chis[k]), float(Ms[k]), float(eps0[k])
        lo, hi, m_lo = float(chis[k - 1]), float(chis[k]), float(Ms[k - 1])
        e_lo = float(eps0[k - 1])
        ftol = _feas_tol(N_fixed)
        z = np.zeros(1)
        for p in range(n_pass):
            h = (hi - lo) / (n_sub + 1)
            n_walk = 4 * (n_sub + 1) if p == 0 else n_sub
            for c in lo + h * np.arange(1, n_walk + 1):
                cc = np.array([c])
                cx, cy = (cc, z) if direction == 'x' else (z, cc)
                e0, Na, Mx, My = self._vectorized_solve_N(
                    N_fixed, cx, cy, eps0_init=np.array([e_lo]),
                    n_iter=20, tol=10.0, delta=1e-7)
                r = ratio_of(*self._scan_strains(e0, cx, cy))[0]
                if r >= 1.0 or not abs(Na[0] - N_fixed) <= ftol:
                    hi = float(c)
                    break
                lo, e_lo = float(c), float(e0[0])
                m_lo = float((Mx if direction == 'x' else My)[0])
        return lo, m_lo, e_lo

    def _scan_chi_vectorized(self, N_fixed, chi_start, chi_end, n_points,
                            direction, eps_cr=None):
        r"""
        Vectorized curvature scan at fixed axial force.

        Functionally equivalent to :meth:`_scan_chi` but replaces the
        Python loop with a three-phase strategy:

        1.  **Batch Newton** via :meth:`_vectorized_solve_N` — solves
            :math:`\varepsilon_0` for *all* curvature steps in parallel.
        2.  **Scalar fallback** via :meth:`_solve_eps0_for_N` — mops up
            the (typically few) non-converged points that need the
            scan-and-bisect safety net.
        3.  **Batch strain field** — a single ``(n, n_\text{fibers})``
            matrix multiply replaces ``n`` individual
            :meth:`~FiberSolver.strain_field` calls, followed by
            vectorized event detection (cracking, yield, ultimate).

        The warm-start that the sequential scan enjoys is sacrificed in
        favour of eliminating Python-loop overhead.  For the
        :math:`N(\varepsilon_0)` problems encountered in moment-curvature
        analysis, the global elastic estimate used by
        :meth:`_vectorized_solve_N` is sufficient for convergence in
        :math:`\le 15` Newton iterations on the vast majority of
        curvature steps.

        Parameters
        ----------
        N_fixed : float
            Target axial force [N].
        chi_start, chi_end : float
            Curvature range [1/mm].
        n_points : int
            Number of curvature steps.
        direction : ``'x'`` or ``'y'``
            Bending direction.
        eps_cr : float or None
            Cracking strain of concrete (positive, tensile).
            If provided, the first-cracking point is detected.

        Returns
        -------
        dict
            The base keys and semantics of :meth:`_scan_chi`,
            plus a ``diagnostics`` sub-dict not produced by the
            scalar scan:

            ``chi_max_scanned`` : float
                Largest scanned curvature magnitude [1/mm].
            ``n_points`` : int
                Number of curvature steps.
            ``n_converged`` : int
                Steps whose axial-equilibrium solve converged
                (``|N - N_fixed| < fallback_tol``); event detection
                is restricted to these rows.
            ``cracking_reason`` : str or None
                ``None`` when cracking is detected, otherwise why it
                is not: ``'no_cracking_properties'`` (bulk lacks
                ``fctm``/``Ecm``), ``'no_tension_in_range'`` (the
                section stays in compression over the scanned
                range), ``'no_convergence'``, or
                ``'below_threshold'``.
            ``ultimate_reason`` : str or None
                ``None`` when the ultimate is detected, otherwise
                ``'no_convergence'`` or
                ``'limit_not_reached_in_range'``.

        Notes
        -----
        Memory footprint of the batch strain field is
        :math:`n_\text{points} \times n_\text{fibers} \times 8` bytes.
        For typical values (200 × 10 000) this is ≈ 16 MB, well within
        budget.
        """
        sv = self.solver
        exg = self._exg
        emb = self._emb

        chis = np.linspace(chi_start, chi_end, n_points)

        # --- 1. Build curvature arrays for the chosen direction ---
        if direction == 'x':
            chi_x_arr = chis.copy()
            chi_y_arr = np.zeros(n_points, dtype=np.float64)
        else:
            chi_x_arr = np.zeros(n_points, dtype=np.float64)
            chi_y_arr = chis.copy()

        # --- 2. Batch Newton solve for all ε₀ simultaneously ---
        #
        # Use tighter tolerance than the default 1 kN to match the
        # quality of the scalar solver (which converges to 1 N).
        # Points that remain above ``fallback_tol`` get the full
        # scalar treatment.
        eps0_arr, N_arr, Mx_arr, My_arr = self._vectorized_solve_N(
            N_fixed, chi_x_arr, chi_y_arr,
            n_iter=20, tol=10.0, delta=1e-7)

        # --- 3. Scalar fallback for non-converged points ---
        #
        # Typically < 5 % of points — often concentrated near χ ≈ 0
        # where dN/dε₀ is nearly flat (large, stiff cross-section
        # under small curvature).
        fallback_tol = 10.0   # N — same as vectorized tol
        residual = np.abs(N_arr - N_fixed)
        bad_mask = residual >= fallback_tol
        if np.any(bad_mask):
            bad_idx = np.where(bad_mask)[0]
            for j in bad_idx:
                eps0_j = self._solve_eps0_for_N(
                    sv, N_fixed,
                    float(chi_x_arr[j]), float(chi_y_arr[j]),
                    float(eps0_arr[j]), emb)
                eps0_arr[j] = eps0_j
                Nj, Mxj, Myj = sv.integrate(
                    eps0_j, float(chi_x_arr[j]), float(chi_y_arr[j]))
                N_arr[j] = Nj
                Mx_arr[j] = Mxj
                My_arr[j] = Myj

        # --- 3b. Convergence mask after the scalar fallback ---
        #
        # Event detection must only trust curvature steps whose axial
        # equilibrium actually converged.  A non-converged row carries a
        # meaningless strain field that would otherwise trigger or hide
        # a cracking / yield / ultimate event at the wrong curvature.
        converged = np.abs(N_arr - N_fixed) < fallback_tol

        # --- Feasibility mask: drop points failing axial equilibrium ---
        feasible = np.abs(N_arr - N_fixed) <= _feas_tol(N_fixed)
        Mx_arr = np.where(feasible, Mx_arr, np.nan)
        My_arr = np.where(feasible, My_arr, np.nan)

        # --- 4. Extract moments along the requested direction ---
        Ms = Mx_arr if direction == 'x' else My_arr

        # --- 5. Batch strain field for event detection ---
        #
        # Bulk: ε_b[k, i] = ε₀[k] + χ_x[k]·ly[i] − χ_y[k]·lx[i]
        # Shape: (n_points, n_bulk_fibers)
        #
        # Every criterion below — cracking, crushing, ultimate — is a
        # property of the MATERIAL, so it must be asked of the strain
        # the material's own law is evaluated at: the section strain
        # plus the zone's imposed-strain field (``bulk_eps_init`` and
        # the locked-in plane of ``bulk_planes``).  On a staged section
        # the casting datum alone is of the order of ε_cr, so the
        # difference is not rounding (F-M3, ``handoff/14_1`` §5).  The
        # offset is asked of the solver rather than re-derived here:
        # ``strains_within_limits`` already reads it that way, and two
        # definitions of "the strain in this fibre" inside one solver
        # is one home too many.  On a section with no planes the
        # accessor returns the plain scalar and the arithmetic is
        # unchanged.
        eb, er, et = self._scan_strains(eps0_arr, chi_x_arr, chi_y_arr)
        n_rebars = er.shape[1]
        all_eps = np.concatenate([eb, er], axis=1) if n_rebars else eb
        eps_mins = all_eps.min(axis=1)
        eps_maxs = all_eps.max(axis=1)

        # --- 6. Vectorized event detection ---
        #
        # Events are detected as the *first* curvature step (smallest
        # |chi|) where the condition holds, restricted to steps that
        # (a) have nonzero curvature and (b) converged in the
        # equilibrium solve.  ``np.argmax`` on a boolean array returns
        # the index of the first ``True``.
        cracking_chi = cracking_M = None
        yield_chi = yield_M = None
        ultimate_chi = ultimate_M = None

        nonzero = (np.abs(chis) > 0) & feasible
        valid = nonzero & converged

        diagnostics = {
            "chi_max_scanned": (float(np.abs(chis).max())
                                if chis.size else 0.0),
            "n_points": int(n_points),
            "n_converged": int(converged.sum()),
            "cracking_reason": None,
            "cracking_zone": None,
            "ultimate_reason": None,
        }

        eb_max = eb.max(axis=1)

        # 6a. Cracking: first step where **some fiber** reaches the
        #     threshold **of its own zone** (F-M1).  ``eps_cr`` is a
        #     per-fiber field, so the comparison is elementwise and the
        #     margin ``eb - eps_cr`` is what carries the event; a
        #     scalar is still accepted and broadcasts, which keeps the
        #     single-material call sites unchanged.
        if eps_cr is None:
            diagnostics["cracking_reason"] = "no_cracking_properties"
        else:
            eps_cr_arr = np.atleast_1d(np.asarray(eps_cr, dtype=float))
            margin = eb - eps_cr_arr[None, :]
            margin_max = margin.max(axis=1)
            crack_mask = valid & (margin_max >= 0.0)
            if np.any(crack_mask):
                k = int(np.argmax(crack_mask))
                # Phase 45 G-6: at the threshold, like yield and the
                # ultimate (the step no longer depends on the window).
                # eb >= eps_cr  <=>  eb / eps_cr >= 1 (eps_cr > 0; a
                # zone without cracking data is +inf, ratio 0).
                def _crack_ratio(eb_, _er, _et):
                    return (eb_ / eps_cr_arr[None, :]).max(axis=1)

                cracking_chi, cracking_M, _e = self._event_at_limit(
                    N_fixed, direction, chis, Ms, eps0_arr, valid,
                    _crack_ratio(eb, er, et), _crack_ratio)
                # Which zone cracked first is the diagnosis a reader
                # needs on a composite section: the marker alone does
                # not say whose concrete it belongs to.
                if eps_cr_arr.size > 1:
                    diagnostics["cracking_zone"] = int(
                        np.asarray(sv.sec.mat_indices)[
                            int(np.argmax(margin[k]))])
            else:
                # Distinguish a physically uncracked section (bulk never
                # reaches tension within the scanned range, e.g. high
                # compression) from a convergence / window failure.
                reached = margin_max[valid]
                if reached.size == 0:
                    diagnostics["cracking_reason"] = "no_convergence"
                elif reached.max() < 0.0:
                    diagnostics["cracking_reason"] = "no_tension_in_range"
                else:
                    diagnostics["cracking_reason"] = "below_threshold"

        # 6b. Yield: first step where max |eps_rebar| >= eps_yd_min * 0.99.
        #     Phase 45 G-6: both events are the state AT the limit,
        #     located between the last step below it and the first at
        #     or past it (:meth:`_event_at_limit`), not the first step
        #     past it: past the steel's or the concrete's limit a law
        #     may carry no stress, and the moment of that step is not
        #     the section's (REVIEW_02 R-29: 180.9 for 233.1 kNm).
        if self._eps_yd_min is not None and n_rebars > 0:
            eps_yd = self._eps_yd_min

            def _yield_ratio(_eb, er_, _et):
                return np.abs(er_).max(axis=1) / eps_yd

            yield_chi, yield_M, _e = self._event_at_limit(
                N_fixed, direction, chis, Ms, eps0_arr, valid,
                _yield_ratio(eb, er, et), _yield_ratio)

        # 6c. Ultimate: first step where an element reaches its own
        #     limit (:func:`_limit_ratio_by_group`).
        def _ult_ratio(eb_, er_, et_):
            return _limit_ratio_by_group(sv, eb_, er_, et_)

        ult_ratio = _ult_ratio(eb, er, et)
        ultimate_eps0 = None
        if np.any(valid & (ult_ratio >= 1.0)):
            ultimate_chi, ultimate_M, ultimate_eps0 = self._event_at_limit(
                N_fixed, direction, chis, Ms, eps0_arr, valid,
                ult_ratio, _ult_ratio)
        elif not np.any(valid):
            diagnostics["ultimate_reason"] = "no_convergence"
        else:
            diagnostics["ultimate_reason"] = "limit_not_reached_in_range"

        return {
            "chi": chis, "M": Ms,
            "eps_min": eps_mins, "eps_max": eps_maxs,
            "yield_chi": yield_chi, "yield_M": yield_M,
            "ultimate_chi": ultimate_chi, "ultimate_M": ultimate_M,
            "ultimate_eps0": ultimate_eps0,
            "cracking_chi": cracking_chi, "cracking_M": cracking_M,
            "diagnostics": diagnostics,
        }


    # ------------------------------------------------------------------
    # METHOD 2 — generate_polar_curvature   (new public method)
    # ------------------------------------------------------------------

    def generate_polar_curvature(self, N_fixed, n_angles=72, n_chi=100):
        r"""
        Compute the ultimate-curvature polar diagram at fixed axial force.

        For each curvature direction :math:`\theta \in [0, 2\pi)`, finds
        the ultimate curvature magnitude :math:`\chi_u(\theta)` — the
        first :math:`\chi` at which a material strain limit is reached.

        The computation is fully vectorized: all
        :math:`n_\text{angles} \times n_\chi` strain configurations are
        solved in a single pass through :meth:`_vectorized_solve_N`,
        then the strain field is evaluated per-angle to detect the
        first limit crossing.

        Performance model
        -----------------
        The total number of configurations is
        :math:`n_\text{angles} \times n_\chi`.  For the default values
        (72 × 100 = 7 200), the vectorized Newton requires
        :math:`\sim 20 \times 2 = 40` batch calls regardless of the
        configuration count, compared with the
        :math:`72 \times 400 \approx 28\,800` scalar solves of the
        sequential scan.  The strain-field evaluation is computed
        per-angle to keep memory at :math:`n_\chi \times n_\text{fibers}`
        per chunk.

        Parameters
        ----------
        N_fixed : float
            Axial force [N]. Negative = compression.
        n_angles : int, optional
            Angular resolution.  Default 72 (every 5°).
        n_chi : int, optional
            Curvature steps per direction.  Default 100.

        Returns
        -------
        dict
            ``thetas`` — angles [rad], shape ``(n_angles,)``.
            ``chi_u`` — ultimate curvature per angle [1/mm].
            ``chi_u_km`` — same in 1/km.
            ``eps0_u`` — :math:`\varepsilon_0` at ultimate, per angle.
            ``N_fixed_kN`` — axial force in kN (convenience copy).
            ``limit_reached`` — per angle, a limit was reached on a
            state at N.
            ``not_computable``, ``reason`` — only when no curvature
            carries N; every ``chi_u`` is then NaN, as is that of an
            angle none of whose curvatures carries N.

        Raises
        ------
        ValueError
            If ``n_angles < 3`` or ``n_chi < 2``.

        Notes
        -----
        Memory budget: the Newton solve operates on flat arrays of
        length :math:`n_\text{angles} \times n_\chi`, and the strain
        field it materialises is
        :math:`(n_\text{angles} \cdot n_\chi) \times n_\text{fibers}`
        — not :math:`n_\chi \times n_\text{fibers}`, because the scan
        is solved across all angles at once.

        That product is bounded by :func:`max_configs_for`, which
        splits the batch into chunks of at most
        :data:`MAX_BATCH_ELEMENTS` elements each.  The bound holds
        whatever the caller asks for, so the peak is set by the budget
        and not by the input document.

        Before Phase 35 this note claimed the splitting happened
        inside :meth:`integrate_batch`.  It never did: that method
        allocates in one call, and the chunking the note described
        belonged to :meth:`_mega_batch_integrate`, on the
        resistance-surface path.  The consequence was measured rather
        than argued — ``examples/example_prestress.yaml`` and
        ``examples/example_staged_injection.yaml`` asked for about
        6.4 GiB here and were killed by the kernel with ``SIGKILL``.
        """
        if n_angles < 3:
            raise ValueError(
                f"n_angles must be >= 3, got {n_angles}")
        if n_chi < 2:
            raise ValueError(
                f"n_chi must be >= 2, got {n_chi}")

        sec = self.solver.sec
        sv = self.solver
        exg = self._exg
        emb = self._emb

        thetas = np.linspace(0, 2 * np.pi, n_angles, endpoint=False)

        # ----------------------------------------------------------
        # 1. Compute chi_max for each angle from geometry + limits
        # ----------------------------------------------------------
        cos_t = np.cos(thetas)
        sin_t = np.sin(thetas)

        chi_max_arr = np.empty(n_angles, dtype=np.float64)
        for i in range(n_angles):
            chi_max_arr[i], _, _ = self._chi_max_for_direction(
                cos_t[i], sin_t[i], self._all_lx, self._all_ly)
        # Phase 45 G-5: grown to the attained states (:meth:`_reach`).
        chi_max_arr = self._reach(N_fixed, cos_t, sin_t, chi_max_arr)

        # Fallback for degenerate directions
        chi_max_arr[chi_max_arr < 1e-15] = 1e-4

        # ----------------------------------------------------------
        # 2. Build flat (n_total,) arrays of (chi_x, chi_y) configs
        # ----------------------------------------------------------
        #
        # For angle i, chi_mag ranges in
        # linspace(chi_max[i]/n_chi, chi_max[i], n_chi).
        # We skip chi_mag = 0 — it is a trivial configuration where
        # no bending occurs and no strain limit can be crossed.
        n_total = n_angles * n_chi
        flat_chi_x = np.empty(n_total, dtype=np.float64)
        flat_chi_y = np.empty(n_total, dtype=np.float64)
        flat_chi_mag = np.empty(n_total, dtype=np.float64)

        for i in range(n_angles):
            s = i * n_chi
            e = s + n_chi
            mags = np.linspace(
                chi_max_arr[i] / n_chi, chi_max_arr[i], n_chi)
            flat_chi_mag[s:e] = mags
            flat_chi_x[s:e] = mags * cos_t[i]
            flat_chi_y[s:e] = mags * sin_t[i]

        # ----------------------------------------------------------
        # 3. Vectorized Newton solve for all ε₀
        # ----------------------------------------------------------
        #
        # Memory check: n_total × n_fibers floats for the strain
        # matrix inside integrate_batch.  If this exceeds ~400 MB the
        # solver's internal chunking handles it automatically.
        eps0_flat, N_flat, _, _ = self._vectorized_solve_N(
            N_fixed, flat_chi_x, flat_chi_y,
            n_iter=20, tol=100.0, delta=1e-7)

        # Scalar fallback for non-converged points
        residual = np.abs(N_flat - N_fixed)
        bad_mask = residual >= 100.0
        if np.any(bad_mask):
            bad_idx = np.where(bad_mask)[0]
            for j in bad_idx:
                eps0_j = self._solve_eps0_for_N(
                    sv, N_fixed,
                    float(flat_chi_x[j]), float(flat_chi_y[j]),
                    float(eps0_flat[j]), emb)
                eps0_flat[j] = eps0_j

        # Phase 45 G-7 (REVIEW_02 R-52): only the rows that carry N
        # after the fallback are states at N; the limit is looked for
        # on them alone.  A row the fallback left off N (an N no state
        # of that curvature carries) is no state, and reaching a limit
        # there says nothing.
        N_flat, _, _ = _integrate_chunked(
            sv, eps0_flat, flat_chi_x, flat_chi_y)
        conv_flat = np.abs(N_flat - N_fixed) <= _feas_tol(N_fixed)

        # ----------------------------------------------------------
        # 4. Per-angle strain-field scan for ultimate detection
        # ----------------------------------------------------------
        #
        # For each angle, build the (n_chi, n_fibers) strain matrix
        # and find the first chi_mag where a limit is crossed.
        # Processing per-angle keeps peak memory at
        # n_chi × n_fibers × 8 bytes (≈ 0.8 MB for 100 × 1000).
        chi_u = np.zeros(n_angles, dtype=np.float64)
        eps0_u = np.zeros(n_angles, dtype=np.float64)
        limit_reached = np.zeros(n_angles, dtype=bool)

        for i in range(n_angles):
            s = i * n_chi
            e = s + n_chi
            e0 = eps0_flat[s:e]
            cx = flat_chi_x[s:e]
            cy = flat_chi_y[s:e]
            mags = flat_chi_mag[s:e]
            conv_i = conv_flat[s:e]
            if not conv_i.any():
                chi_u[i] = eps0_u[i] = np.nan
                continue

            # Bulk strains: (n_chi, n_bulk), at the argument the bulk
            # law is evaluated at — the ultimate is a material limit
            # (F-M3).
            eb_i = (e0[:, None]
                    + cx[:, None] * sv._ly_bulk[None, :]
                    - cy[:, None] * sv._lx_bulk[None, :]
                    + sv.bulk_strain_offset())

            n_rebars = len(sv.sec.y_rebars)
            if n_rebars > 0:
                er_i = (e0[:, None]
                        + cx[:, None] * sv._ly_rebar[None, :]
                        - cy[:, None] * sv._lx_rebar[None, :])
                all_eps = np.concatenate([eb_i, er_i], axis=1)
            else:
                all_eps = eb_i

            eps_min_i = all_eps.min(axis=1)
            eps_max_i = all_eps.max(axis=1)

            # First index where a strain limit is reached
            ult_mask = (((eps_min_i <= emb * 0.99)
                         | (eps_max_i >= exg * 0.99)) & conv_i)
            if np.any(ult_mask):
                k = int(np.argmax(ult_mask))
                chi_u[i] = mags[k]
                eps0_u[i] = e0[k]
                limit_reached[i] = True
            else:
                # No crossing found — the last (largest) scanned
                # curvature, which is NOT an ultimate curvature: flagged
                # in 'limit_reached' (R-58 #5) and stated by the plot.
                k = int(np.flatnonzero(conv_i)[-1])
                chi_u[i] = mags[k]
                eps0_u[i] = e0[k]

        out = {
            "thetas": thetas,
            "chi_u": chi_u,
            "chi_u_km": chi_u * 1e6,
            "eps0_u": eps0_u,
            "limit_reached": limit_reached,
            "N_fixed_kN": N_fixed / 1e3,
        }
        if not conv_flat.any():
            out["not_computable"] = True
            out["reason"] = (f"no curvature carries N = "
                             f"{N_fixed / 1e3:.1f} kN: no state of the "
                             f"section at this axial force")
        return out

    @staticmethod
    def _solve_eps0_for_N(sv, N_target, chi_x, chi_y, eps0_init, emb):
        r"""
        Solve for eps0 at fixed (chi_x, chi_y) such that N = N_target.

        Two-phase strategy:

        1. **Newton with analytical tangent**:
           :math:`dN/d\varepsilon_0` from the tangent stiffness
           matrix (element ``K[0,0]``), avoiding an extra
           ``integrate()`` call for the finite-difference derivative.
           Step clamped to ±0.001.  Converges in 5–10 iterations
           for well-conditioned problems.

        2. **Scan-and-bisect fallback**:
           if Newton stalls (near-zero Jacobian or non-convergence
           after 25 iterations), a coarse scan over 30 uniformly
           spaced :math:`\varepsilon_0` values in
           :math:`[1.2\,\varepsilon_{cu},\; -1.2\,\varepsilon_{cu}]`
           identifies a sign-change bracket, then bisection refines
           to 1 N tolerance.

        Parameters
        ----------
        sv : FiberSolver
            Fiber solver instance.
        N_target : float
            Target axial force [N].
        chi_x, chi_y : float
            Curvature components [1/mm].
        eps0_init : float
            Initial guess for :math:`\varepsilon_0`.
        emb : float
            Bulk material ultimate strain (negative).

        Returns
        -------
        float
            Converged :math:`\varepsilon_0`.
        """
        eps0 = eps0_init

        # Phase 1: Newton with analytical tangent
        for _ in range(25):
            N, _, _, K = sv.integrate_with_tangent(eps0, chi_x, chi_y)
            r = N - N_target
            if abs(r) < 1.0:  # 1 N tolerance
                return eps0
            dNde = K[0, 0]      # analytical dN/deps0
            if abs(dNde) > 1:
                step = -r / dNde
                step = np.clip(step, -0.001, 0.001)
                eps0 += step
            else:
                # Near-zero Jacobian: skip to scan-and-bisect
                break

        # Phase 2: scan-and-bisect fallback.
        # Coarse scan to find a sign-change bracket.
        a_bound = emb * 1.2
        b_bound = -emb * 1.2
        n_scan = 30
        scan_eps = np.linspace(a_bound, b_bound, n_scan)
        scan_N = np.empty(n_scan)
        for i, e0 in enumerate(scan_eps):
            Ni, _, _ = sv.integrate(e0, chi_x, chi_y)
            scan_N[i] = Ni

        scan_r = scan_N - N_target

        # Find first sign change
        a, b = None, None
        for i in range(n_scan - 1):
            if scan_r[i] * scan_r[i + 1] <= 0:
                a = scan_eps[i]
                b = scan_eps[i + 1]
                break

        if a is None:
            # No bracket found — return the scan point closest
            # to the target.
            idx = np.argmin(np.abs(scan_r))
            return float(scan_eps[idx])

        # Bisection refinement
        Na, _, _ = sv.integrate(a, chi_x, chi_y)
        for _ in range(50):
            mid = (a + b) / 2
            Nm, _, _ = sv.integrate(mid, chi_x, chi_y)
            if abs(Nm - N_target) < 1.0:
                return mid
            if (Nm - N_target) * (Na - N_target) < 0:
                b = mid
            else:
                a = mid
                Na = Nm
        return mid
