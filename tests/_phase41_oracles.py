"""Independent oracles for the Phase 41 coverage tests (M-6, M-7).

Nothing here calls the kernel's admissibility machinery
(``FiberSolver.admissible_batch``, ``_bulk_extreme_points``,
``element_limit_groups``) or the domain generator's plane builders.  The
predicate is re-derived from its definition (decision D0-2): every bulk
zone, at the vertices of its own region of the section, within its law's
limits; every bar and tendon within its law's limits at the strain its
law reads; the code's compression pivot on the section's bulk depth.
Only geometry, materials and the code module are read, so a defect in
the kernel's version of the predicate is not shared by the oracle.
"""
import numpy as np
from scipy.spatial import ConvexHull
from shapely.geometry import Polygon
from shapely.ops import unary_union

from gensec.materials.codes import compression_pivot_of

REL = 1e-9          # the kernel's ADMISSIBILITY_REL, restated


def bulk_regions(sec):
    """``[(material, (x, y) vertices)]`` per bulk region, with the
    precedence of the section's material index: zones in list order,
    the base is what no zone claims."""
    zones = [poly for poly, _m in sec.bulk_materials]
    out = []
    base = (sec.polygon.difference(unary_union(zones)) if zones
            else sec.polygon)
    regions = [(sec.bulk_material, base)]
    for i, (poly, mat) in enumerate(sec.bulk_materials):
        reg = poly.intersection(sec.polygon)
        if i:
            reg = reg.difference(unary_union(zones[:i]))
        regions.append((mat, reg))
    for mat, reg in regions:
        parts = ([reg] if isinstance(reg, Polygon)
                 else [g for g in getattr(reg, "geoms", [])
                       if isinstance(g, Polygon)])
        xy = []
        for g in parts:
            if g.is_empty or g.area < 1e-6:
                continue
            xy.extend(g.exterior.coords)
            for ring in g.interiors:
                xy.extend(ring.coords)
        if xy:
            out.append((mat, np.unique(np.asarray(xy, float), axis=0)))
    return out


def _strain(e0, cx, cy, x, y, x_ref, y_ref):
    return (e0[:, None] + cx[:, None] * (np.asarray(y)[None, :] - y_ref)
            - cy[:, None] * (np.asarray(x)[None, :] - x_ref))


def _below(s, lim):
    return s.min(axis=1) < lim - REL * abs(lim) - 1e-15


def _above(s, lim):
    return s.max(axis=1) > lim + REL * abs(lim) + 1e-15


def admissible(sec, x_ref, y_ref, eps0, chi_x, chi_y):
    """Boolean mask: which planes are admissible states (D0-2)."""
    e0, cx, cy = (np.atleast_1d(np.asarray(a, float))
                  for a in np.broadcast_arrays(eps0, chi_x, chi_y))
    ok = np.ones(e0.shape, bool)
    bulk_s, pivots = [], set()
    for mat, xy in bulk_regions(sec):
        s = _strain(e0, cx, cy, xy[:, 0], xy[:, 1], x_ref, y_ref)
        bulk_s.append(s)
        ok &= ~_below(s, float(mat.eps_min))
        if not mat.cracks_in_tension:
            ok &= ~_above(s, float(mat.eps_max))
        rule, _why = compression_pivot_of(mat)
        if rule is not None:
            pivots.add((float(rule.eps_c), float(rule.eps_cu)))
    if pivots:
        s_all = np.concatenate(bulk_s, axis=1)
        e_c, e_t = s_all.min(axis=1), s_all.max(axis=1)
        for ec, ecu in pivots:
            f = 1.0 - ec / ecu
            ok &= ~((e_c + f * (e_t - e_c)) < ec - REL * abs(ec) - 1e-15)
    elems = [(r.material, x, y, 0.0) for r, x, y in
             zip(sec.rebars, sec.x_rebars, sec.y_rebars)]
    elems += [(t.material, x, y, float(t.eps_pe)) for t, x, y in
              zip(sec.tendons, sec.x_tendons, sec.y_tendons)]
    for mat, x, y, e_init in elems:
        s = _strain(e0, cx, cy, [x], [y], x_ref, y_ref) + e_init
        if getattr(mat, "works_in_compression", True):
            ok &= ~_below(s, float(mat.eps_min))
        ok &= ~_above(s, float(mat.eps_max))
    return ok


def _span(sec, x_ref, y_ref, direction):
    """Lever-arm range of everything in the section along *direction*
    (bulk region vertices and point elements) and the strain envelope of
    its laws, tendons shifted by their prestrain."""
    pts, lo, hi = [], [], []
    for mat, xy in bulk_regions(sec):
        pts.append(xy[:, 1] - y_ref if direction == "x"
                   else -(xy[:, 0] - x_ref))
        lo.append(float(mat.eps_min))
        hi.append(float(mat.eps_max))
    for elems, e_of in ((sec.rebars, lambda e: 0.0),
                        (sec.tendons, lambda e: float(e.eps_pe))):
        for e in elems:
            lo.append(float(e.material.eps_min) - e_of(e))
            hi.append(float(e.material.eps_max) - e_of(e))
    if len(sec.rebars):
        pts.append(sec.y_rebars - y_ref if direction == "x"
                   else -(sec.x_rebars - x_ref))
    if len(sec.tendons):
        pts.append(sec.y_tendons - y_ref if direction == "x"
                   else -(sec.x_tendons - x_ref))
    p = np.concatenate(pts)
    return float(p.min()), float(p.max()), min(lo), max(hi)


def attained_oracle(sec, solver, direction, side, N_levels, n_chi=241,
                    n_e0=400, n_bisect=40):
    """
    The largest ``side * M`` an admissible state attains at each axial
    force of *N_levels* [N], by enumeration (AUD-D-2 oracle).

    For every curvature of a grid (and a refined grid around the best
    row), every crossing of ``N(eps0) = N_q`` along a dense ``eps0``
    grid is located by bisection -- all branches of a non-monotone
    ``N(eps0)``, no Newton, no start -- and kept if the plane is an
    admissible state (:func:`admissible`).  Every value returned is the
    moment of an admissible state at that N, so the oracle is a lower
    bound of the attainable moment and never an overestimate.

    Returns
    -------
    numpy.ndarray
        One value per level [N*mm]; ``nan`` where no crossing is
        admissible.
    """
    x_ref, y_ref = solver.x_ref, solver.y_ref
    p_lo, p_hi, e_lo, e_hi = _span(sec, x_ref, y_ref, direction)
    chi_max = (e_hi - e_lo) / max(p_hi - p_lo, 1e-9)
    Nq = np.asarray(N_levels, float)
    n_tol = 1.0 + 1e-9 * float(np.abs(Nq).max(initial=0.0))

    def planes(chi, e0):
        z = np.zeros_like(chi)
        return (e0, chi, z) if direction == "x" else (e0, z, chi)

    def integrate(chi, e0):
        out_N, out_M = [], []
        step = max(1, 4_000_000 // max(len(solver.sec.A_fibers), 1))
        for a in range(0, chi.size, step):
            e, cx, cy = planes(chi[a:a + step], e0[a:a + step])
            N, Mx, My = solver.integrate_batch(e, cx, cy)
            out_N.append(N)
            out_M.append(Mx if direction == "x" else My)
        return np.concatenate(out_N), np.concatenate(out_M)

    t = np.linspace(0.0, 1.0, n_e0)

    def rows(chis, levels=None):
        """Best admissible side*M per level over the curvature rows."""
        c = np.repeat(chis, n_e0)
        e_min = e_lo - np.maximum(chis * p_lo, chis * p_hi)
        e_max = e_hi - np.minimum(chis * p_lo, chis * p_hi)
        e = (e_min[:, None] + (e_max - e_min)[:, None] * t[None, :])
        N, _M = integrate(c, e.ravel())
        N = N.reshape(chis.size, n_e0)
        best = np.full(Nq.size, -np.inf)
        best_row = np.full(Nq.size, -1)
        for q, nq in enumerate(Nq):
            if levels is not None and q not in levels:
                continue
            s_ = N - nq
            r, k = np.nonzero(s_[:, :-1] * s_[:, 1:] <= 0.0)
            if r.size == 0:
                continue
            cc = chis[r]
            a_, b_ = e[r, k].copy(), e[r, k + 1].copy()
            fa = s_[r, k].copy()
            for _ in range(n_bisect):
                m = 0.5 * (a_ + b_)
                fm = integrate(cc, m)[0] - nq
                left = fa * fm <= 0.0
                b_ = np.where(left, m, b_)
                a_ = np.where(left, a_, m)
                fa = np.where(left, fa, fm)
            m = 0.5 * (a_ + b_)
            # A sign change across a jump of N(eps0) (a brittle law
            # cracking) is not a root: bisection lands on the jump with
            # N != N_q.  Only planes that carry N_q are kept.
            Nm, Mm = integrate(cc, m)
            ok = (np.abs(Nm - nq) <= n_tol) & admissible(
                sec, x_ref, y_ref, *planes(cc, m))
            if not ok.any():
                continue
            Mm = Mm[ok]
            v = side * Mm
            j = int(np.argmax(v))
            best[q], best_row[q] = float(v[j]), int(r[ok][j])
        return best, best_row

    chis = chi_max * np.linspace(0.0, 1.0, n_chi) ** 2
    chis = np.concatenate([-chis[:0:-1], chis])  # both curvature signs
    best, row = rows(chis)
    # Refine between the neighbours of each level's best row.
    for q in range(Nq.size):
        if row[q] < 0:
            continue
        r = int(row[q])
        fine, _ = rows(np.linspace(chis[max(r - 1, 0)],
                                   chis[min(r + 1, chis.size - 1)], 41),
                        levels=(q,))
        best[q] = max(best[q], fine[q])
    return np.where(np.isfinite(best), best, np.nan)


def attained_oracle_both(sec, solver, direction, N_levels, n_chi=241,
                         n_e0=400, n_bisect=25, top_k=16, workers=4, n_ref=41):
    """
    :func:`attained_oracle` for both moment sides at once, faster
    (Phase 41, M-7 battery), same guarantee: every value is the moment
    of an admissible state carrying the level's N (residual-checked),
    so the oracle never overestimates.

    The curvature grid holds both signs, so it is integrated once per
    direction.  Crossings of ``N(eps0) = N_q`` are located on the grid
    (all branches), their moment estimated by linear interpolation, and
    only the ``top_k`` best estimated-admissible ones per side are taken
    to the exact N by bisection.  Refinement: ``n_ref`` curvatures between the
    neighbours of the best row, on a local ``eps0`` window around the
    best crossing.

    Returns
    -------
    dict
        ``{+1: array, -1: array}`` of ``side * M`` per level [N*mm]
        (``nan`` where nothing admissible carries the level).
    """
    from concurrent.futures import ThreadPoolExecutor
    x_ref, y_ref = solver.x_ref, solver.y_ref
    p_lo, p_hi, e_lo, e_hi = _span(sec, x_ref, y_ref, direction)
    chi_max = (e_hi - e_lo) / max(p_hi - p_lo, 1e-9)
    Nq = np.asarray(N_levels, float)
    n_tol = 1.0 + 1e-9 * float(np.abs(Nq).max(initial=0.0))
    step = max(1, 2_000_000 // max(len(solver.sec.A_fibers), 1))

    def planes(chi, e0):
        z = np.zeros_like(chi)
        return (e0, chi, z) if direction == "x" else (e0, z, chi)

    def integrate(chi, e0):
        n = chi.size
        N = np.empty(n)
        M = np.empty(n)

        def one(a):
            b = min(a + step, n)
            e, cx, cy = planes(chi[a:b], e0[a:b])
            Nn, Mx, My = solver.integrate_batch(e, cx, cy)
            N[a:b] = Nn
            M[a:b] = Mx if direction == "x" else My

        starts = range(0, n, step)
        if n > step and workers > 1:
            with ThreadPoolExecutor(workers) as ex:
                list(ex.map(one, starts))
        else:
            for a in starts:
                one(a)
        return N, M

    def e_window(chis):
        lo = e_lo - np.maximum(chis * p_lo, chis * p_hi)
        hi = e_hi - np.minimum(chis * p_lo, chis * p_hi)
        return lo, hi

    def exact(cc, ea, eb, fa, nq):
        """Bisection to N = nq on [ea, eb]; residual + admissibility."""
        for _ in range(n_bisect):
            m = 0.5 * (ea + eb)
            fm = integrate(cc, m)[0] - nq
            left = fa * fm <= 0.0
            eb = np.where(left, m, eb)
            ea = np.where(left, ea, m)
            fa = np.where(left, fa, fm)
        m = 0.5 * (ea + eb)
        Nm, Mm = integrate(cc, m)
        ok = (np.abs(Nm - nq) <= n_tol) & admissible(
            sec, x_ref, y_ref, *planes(cc, m))
        return m, Mm, ok

    def best_on(chis, e, N, M, q, sides):
        """Best exact side*M per side for level q on a (rows, cols)
        grid; returns {side: (value, row, e0)}."""
        nq = Nq[q]
        s_ = N - nq
        r, k = np.nonzero(s_[:, :-1] * s_[:, 1:] <= 0.0)
        out = {}
        if r.size == 0:
            return out
        den = s_[r, k] - s_[r, k + 1]
        t = np.where(den != 0.0, s_[r, k] / np.where(den == 0, 1, den), 0.5)
        e_est = e[r, k] + t * (e[r, k + 1] - e[r, k])
        m_est = M[r, k] + t * (M[r, k + 1] - M[r, k])
        cc = chis[r]
        adm = admissible(sec, x_ref, y_ref, *planes(cc, e_est))
        for side in sides:
            # The best state usually sits ON the admissibility boundary,
            # where the interpolated plane may fall just outside: take
            # the best estimated-admissible crossings AND the best
            # crossings outright; the exact plane is judged after.
            a_ = np.flatnonzero(adm)
            a_ = a_[np.argsort(-(side * m_est[a_]))[:top_k]]
            b_ = np.argsort(-(side * m_est))[:top_k]
            cand = np.unique(np.concatenate([a_, b_]))
            m, Mm, ok = exact(cc[cand], e[r[cand], k[cand]],
                              e[r[cand], k[cand] + 1], s_[r[cand], k[cand]],
                              nq)
            if ok.any():
                v = side * Mm
                v = np.where(ok, v, -np.inf)
                j = int(np.argmax(v))
                out[side] = (float(v[j]), int(r[cand][j]), float(m[j]))
        return out

    chis = chi_max * np.linspace(0.0, 1.0, n_chi) ** 2
    chis = np.concatenate([-chis[:0:-1], chis])
    lo, hi = e_window(chis)
    t = np.linspace(0.0, 1.0, n_e0)
    e = lo[:, None] + (hi - lo)[:, None] * t[None, :]
    N, M = integrate(np.repeat(chis, n_e0), e.ravel())
    N = N.reshape(e.shape)
    M = M.reshape(e.shape)
    res = {1: np.full(Nq.size, np.nan), -1: np.full(Nq.size, np.nan)}
    for q in range(Nq.size):
        found = best_on(chis, e, N, M, q, (1, -1))
        for side, (v, row, e_b) in found.items():
            res[side][q] = v
            # local refinement around the best row and crossing
            c_f = np.linspace(chis[max(row - 1, 0)],
                              chis[min(row + 1, chis.size - 1)], n_ref)
            de = (hi[row] - lo[row]) / (n_e0 - 1)
            # +-8 grid steps at 10x the grid resolution: the best state
            # sits on an admissibility corner, where the grid resolution
            # alone cost 3.5 % near N_min (example_aci318, measured).
            e_f = ((e_b + de * np.linspace(-8, 8, 161))[None, :]
                   + 0.0 * c_f[:, None])
            Nf, Mf = integrate(np.repeat(c_f, e_f.shape[1]), e_f.ravel())
            fine = best_on(c_f, e_f, Nf.reshape(e_f.shape),
                           Mf.reshape(e_f.shape), q, (side,))
            if side in fine:
                res[side][q] = max(res[side][q], fine[side][0])
    return res


def inside(points, p, rel=1e-9):
    """Whether *p* lies in the convex hull of *points* (any dimension)."""
    P = np.asarray(points, float)
    H = ConvexHull(P)
    scale = float(np.abs(P).max())
    return float((H.equations[:, :-1] @ np.asarray(p, float)
                  + H.equations[:, -1]).max()) <= rel * scale
