"""Direct calls of capacity routines no command reaches.
(1) _scan_chi (scalar Newton per curvature) against _scan_chi_vectorized (the one in use): same M(chi) at N = -800 kN.
(2) _build_edge_template_mx_my + _compute_angle_params + _mega_batch_integrate: every returned (N, Mx, My) must equal
    FiberSolver.integrate of the plane the template stands for; the template strains must be realised at the extreme
    fibres along the direction (strain at the lowest projection = e_bot, at the highest = e_top).
(3) _ductility_at_direction, input validators."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
from gensec.solver import FiberSolver, NMDiagram
def T(f, *a, **k):
    try: return f(*a, **k)
    except BaseException as e: return f"{type(e).__name__}: {str(e).splitlines()[0][:110]}"
if __name__ == "__main__":
    sec = gs.load(V.Y)["section"]; sv = FiberSolver(sec); g = NMDiagram(sv)
    a = T(g._scan_chi, -800e3, 0.0, 1.0e-5, 40, 'x'); b = T(g._scan_chi_vectorized, -800e3, 0.0, 1.0e-5, 40, 'x')
    if isinstance(a, str) or isinstance(b, str): print("(1)", a if isinstance(a, str) else "scalar ok", "|", b if isinstance(b, str) else "vectorised ok")
    else:
        print("(1) return types:", type(a).__name__, [type(x).__name__ for x in a][:6] if isinstance(a, tuple) else (list(a)[:8] if isinstance(a, dict) else ""))
        A = a if isinstance(a, dict) else dict(enumerate(a)); Bv = b if isinstance(b, dict) else dict(enumerate(b))
        for k in A:
            try:
                x = np.asarray(A[k], float); y = np.asarray(Bv[k], float)
                if x.shape == y.shape and x.size > 1:
                    ok = np.isfinite(x) & np.isfinite(y); print(f"    field {k}: finite {int(ok.sum())}/{x.size} (scalar finite {int(np.isfinite(x).sum())}, vectorised {int(np.isfinite(y).sum())}); max |difference| = {np.max(np.abs(x[ok] - y[ok])) if ok.any() else float('nan'):.4g}; max |value| = {np.max(np.abs(y[ok])) if ok.any() else float('nan'):.4g}")
            except Exception as ex: print(f"    field {k}: {type(A[k]).__name__} / {type(Bv.get(k)).__name__}")
    eb, et = g._build_edge_template_mx_my(20)
    lx = np.concatenate([sv.x_fibers if hasattr(sv, "x_fibers") else sec.x_fibers - sec.x_centroid, sec.x_rebars - sec.x_centroid]) if False else None
    xs = np.concatenate([np.asarray(sec.x_fibers, float), np.asarray(sec.x_rebars, float)]); ys = np.concatenate([np.asarray(sec.y_fibers, float), np.asarray(sec.y_rebars, float)])
    xr, yr = float(getattr(sv, "x_ref", sec.x_centroid)), float(getattr(sv, "y_ref", sec.y_centroid))
    all_lx, all_ly = xs - xr, ys - yr
    thetas = np.array([0.0, np.pi / 6, np.pi / 2, 2.2])
    params = g._compute_angle_params(thetas, all_lx, all_ly); res = g._mega_batch_integrate(eb, et, params)
    worst = 0.0; worst_strain = 0.0
    for (cos_t, sin_t, p_min, span), (N, Mx, My) in zip(params, res):
        for j in range(0, len(eb), 7):
            chi = (et[j] - eb[j]) / span; e0 = eb[j] - chi * p_min
            r = sv.integrate(e0, chi * cos_t, chi * sin_t)
            worst = max(worst, abs(r[0] - N[j]) / 1e3, abs(r[1] - Mx[j]) / 1e6, abs(r[2] - My[j]) / 1e6)
            eps = e0 + chi * cos_t * all_ly - chi * sin_t * all_lx; proj = all_ly * cos_t - all_lx * sin_t
            worst_strain = max(worst_strain, abs(eps[np.argmin(proj)] - eb[j]), abs(eps[np.argmax(proj)] - et[j]))
    print(f"(2) template {len(eb)} planes x {len(params)} directions: max |batch - integrate| = {worst:.3e} (kN, kNm) | max |extreme-fibre strain - template| = {worst_strain:.3e}")
    for th in (0.0, np.pi / 2, np.pi / 4):
        print(f"(3) _ductility_at_direction(N = -800 kN, theta = {th:.3f}):", T(g._ductility_at_direction, -800e3, th))
    print("    _ductility_at_direction at N = -4000 kN (outside):", T(g._ductility_at_direction, -4000e3, 0.0))
    print("    validators:", T(g._validate_positive_int, 0, "n"), "|", T(g._validate_positive_int, 2.5, "n"), "|", T(g._validate_finite_float, float("nan"), "N"), "|", T(g._validate_positive_int, 5, "n"), "|", T(g.generate, n_points=0), "|", T(g.generate_mx_my, float("inf")))
