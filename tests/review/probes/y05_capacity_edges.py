"""Edge branches of the capacity module never executed before (section of v16; axial reach at zero moment
-3070 .. +546 kN, uniform-strain extremes -3272 / +819.5 kN).
(1) generate_mx_my at an axial force outside the domain: must say so (warning + empty/NaN contour), never a contour.
(2) eta_demand: zero moment demand -> 0 ; N outside the domain -> inf with a warning.
(3) attained_moment at N outside the domain -> None.
(4) measure_concavity('y') runs on the biaxial section (convex RC domain -> ~0).
(5) generate_polar_curvature / moment-curvature at N outside the domain: refusal or NaN, never numbers.
(6) moment-curvature diagnostics when cracking cannot occur (fct = 0 concrete has no cracking strain)."""
import sys, os, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
from gensec.solver import FiberSolver, NMDiagram
def W(f, *a, **k):
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try: r = f(*a, **k)
        except Exception as e: return f"raised {type(e).__name__}: {str(e)[:110]}", []
    return r, [str(x.message)[:110] for x in w]
if __name__ == "__main__":
    warnings.simplefilter("ignore"); sec = gs.load(V.Y)["section"]; nmg = NMDiagram(FiberSolver(sec)); nm3 = nmg.generate_biaxial(n_angles=24, n_points_per_angle=60)
    for N in (-4000e3, 1000e3, -3200e3, 700e3):
        r, w = W(nmg.generate_mx_my, N, n_angles=24)
        d = r if isinstance(r, str) else f"finite points {int(np.isfinite(np.asarray(r['Mx'], float)).sum())}/{len(r['Mx'])}, max |Mx| {np.nanmax(np.abs(np.asarray(r['Mx'], float)))/1e6 if np.isfinite(np.asarray(r['Mx'], float)).any() else float('nan'):.1f} kNm"
        print(f"(1) generate_mx_my N = {N/1e3:.0f} kN: {d} | warnings {w[:1]}")
    for dem in ((-800e3, 0.0, 0.0), (-4000e3, -50e6, 0.0), (1000e3, -50e6, 0.0), (-800e3, -250e6, 0.0)):
        r, w = W(nmg.eta_demand, *dem, n_angles=24, n_points_per_angle=60); print(f"(2) eta_demand {tuple(x/1e3 if i == 0 else x/1e6 for i, x in enumerate(dem))}: {r if isinstance(r, str) else {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}} | warnings {w[:1]}")
    for N in (-4000e3, 1000e3, -800e3):
        r, w = W(nmg.attained_moment, N, 'x', -1); print(f"(3) attained_moment N = {N/1e3:.0f}: {r if (r is None or isinstance(r, str)) else round(r/1e6, 2)}")
    r, w = W(nmg.measure_concavity, 'y'); print("(4) measure_concavity('y'):", r if isinstance(r, str) else (round(r.max_excess_frac, 5), r.flagged))
    for N in (-4000e3, 1000e3):
        r, w = W(nmg.generate_moment_curvature, N); 
        if not isinstance(r, str): M = np.asarray(r["M"], float); r = f"finite M {int(np.isfinite(M).sum())}/{M.size}; ultimate {r.get('ultimate_M_pos'), r.get('ultimate_M_neg')}"
        print(f"(5) moment-curvature N = {N/1e3:.0f}: {r} | warnings {w[:1]}")
        r, w = W(nmg.generate_polar_curvature, N, n_angles=8)
        if not isinstance(r, str): r = {k: np.round(np.asarray(v, float), 3).tolist() for k, v in r.items() if k in ("chi_u_km", "ductility")}
        print(f"    polar N = {N/1e3:.0f}: {r} | warnings {w[:1]}")
    r, w = W(nmg.generate_moment_curvature, -800e3)
    print("(6) cracking keys at N = -800:", {k: r[k] for k in r if "crack" in k.lower() or "diagn" in k.lower()} if not isinstance(r, str) else r)
