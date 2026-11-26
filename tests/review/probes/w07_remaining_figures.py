"""Remaining figures, read back from their artists.
(1) plot_demand_heatmap: bar lengths and colours against the results passed.
(2) plot_3d_surface: every vertex of the drawn surface/rings against the convex hull of the cloud (must lie on or inside
    the hull; reported: max outward excess in units of the local hull radius) and the drawn demand markers.
(3) plot_moment_curvature_bundle / _surface: drawn curves against the arrays.
(4) plot_polar_ductility (+ _refactored): drawn radii against generate_polar_curvature of the same generator."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.spatial import ConvexHull
from gensec.output import plots as P
from gensec.solver import FiberSolver, NMDiagram
def heatmap_cases():
    res = [{"name": "ok", "eta_norm": 0.60, "eta_norm_beta": 0.70, "inside": True},
           {"name": "outside_capped", "eta_norm": 1.0, "eta_norm_beta": 1.0, "inside": False},
           {"name": "unsolved_None", "eta_norm": None, "eta_norm_beta": None, "inside": False},
           {"name": "unsolved_NaN", "eta_norm": float("nan"), "eta_norm_beta": float("nan"), "inside": False},
           {"name": "fail", "eta_norm": 1.0, "eta_norm_beta": 1.30, "inside": False}]
    fig = P.plot_demand_heatmap(res); ax = fig.axes[0]
    names = [t.get_text() for t in ax.get_yticklabels()]
    out = {}
    for cont in ax.containers:
        for nm, bar in zip(names, cont):
            out.setdefault(nm, []).append((round(float(bar.get_width()), 4) if np.isfinite(bar.get_width()) else float("nan"), matplotlib.colors.to_hex(bar.get_facecolor())))
    plt.close(fig); return names, out
if __name__ == "__main__":
    names, out = heatmap_cases()
    print("(1) order drawn (top of the ranking first):", names)
    for k, v in out.items(): print(f"    {k:15s} bars (width, colour): {v}   [red = #f44336]")
    sec = gs.load(V.Y)["section"]; sv = FiberSolver(sec); nmg = NMDiagram(sv)
    nm3 = nmg.generate_biaxial(n_angles=36, n_points_per_angle=60)
    pts = np.column_stack([np.asarray(nm3["Mx"], float) / 1e6, np.asarray(nm3["My"], float) / 1e6, np.asarray(nm3["N"], float) / 1e3]); pts = pts[np.all(np.isfinite(pts), axis=1)]
    h = ConvexHull(pts); A = h.equations[:, :3]; b = h.equations[:, 3]
    scale = np.array([np.ptp(pts[:, 0]), np.ptp(pts[:, 1]), np.ptp(pts[:, 2])])
    fig = P.plot_3d_surface(nm3, demands=[{"name": "D1", "N": -800e3, "Mx": -150e6, "My": 40e6}])
    fig = fig if hasattr(fig, "axes") else plt.gcf()
    for k, ax in enumerate(fig.axes[:2]):
        vs = []
        for c in ax.collections:
            if hasattr(c, "_vec"):                       # Poly3DCollection
                v = np.asarray(c._vec[:3]).T; vs.append(v)
            elif hasattr(c, "_offsets3d"):
                o = np.column_stack([np.asarray(a, float) for a in c._offsets3d]); print(f"(2) view {k}: marker(s) at (x, y, z) = {np.round(o, 2).tolist()}   axis labels: {ax.get_xlabel()} / {ax.get_ylabel()} / {ax.get_zlabel()}")
        for l in ax.lines:
            try: vs.append(np.column_stack(l.get_data_3d()))
            except Exception: pass
        if not vs: print(f"(2) view {k}: no 3-D vertices found"); continue
        v = np.vstack(vs); v = v[np.all(np.isfinite(v), axis=1)]
        d = (v @ A.T + b)                                 # > 0 : outside the hull (distance in mixed units)
        # express the worst excess as a fraction of the distance of that vertex from the hull centre along its ray
        c0 = pts.mean(0); worst = 0.0
        for i in np.argsort(d.max(1))[-200:]:
            r = v[i] - c0; den = A @ r; num = -(A @ c0 + b); t = np.min(np.where(den > 1e-12, num / den, np.inf)); worst = max(worst, 1.0 / t - 1.0)
        print(f"(2) view {k}: {len(v)} drawn vertices | z range [{v[:,2].min():.1f}, {v[:,2].max():.1f}] (cloud N [{pts[:,2].min():.1f}, {pts[:,2].max():.1f}] kN) | worst outward excess beyond the hull: {worst*100:.2f} % of the radius")
    plt.close("all")
    mcs = [nmg.generate_moment_curvature(N) for N in (-1600e3, -800e3, 0.0)]
    for fn in (P.plot_moment_curvature_bundle, P.plot_moment_curvature_surface):
        fig = fn(mcs, direction="x"); fig = fig if hasattr(fig, "axes") else plt.gcf(); got = []
        for ax in fig.axes:
            for l in ax.lines:
                try: d3 = l.get_data_3d(); got.append((len(d3[0]), float(np.nanmin(d3[-1])), float(np.nanmax(d3[-1]))))
                except Exception:
                    y = np.asarray(l.get_ydata(), float)
                    if y.size > 5: got.append((y.size, float(np.nanmin(y)), float(np.nanmax(y))))
            for c in ax.collections:
                if hasattr(c, "_vec"):
                    z = np.asarray(c._vec[2]); got.append(("surface", float(np.nanmin(z)), float(np.nanmax(z))))
        print(f"(3) {fn.__name__}: drawn (n, min, max): {[(g[0], round(g[1], 2), round(g[2], 2)) for g in got[:6]]}")
        plt.close("all")
    print("    arrays: M range per N [kNm]:", [(round(float(np.nanmin(np.asarray(m['M'], float)))/1e6, 2), round(float(np.nanmax(np.asarray(m['M'], float)))/1e6, 2)) for m in mcs], "| keys", [k for k in mcs[0]][:12])
    pc = nmg.generate_polar_curvature(-800e3, n_angles=12)
    print("(4) polar data keys:", {k: (np.round(np.asarray(v, float), 3).tolist()[:12] if hasattr(v, "__len__") and not isinstance(v, str) else v) for k, v in pc.items() if k in ("theta", "theta_deg", "mu", "ductility", "chi_y", "chi_u", "N_fixed")})
    for fn in (P.plot_polar_ductility, P.plot_polar_ductility_refactored):
        try:
            fig = fn(nmg, -800e3, n_angles=12); fig = fig if hasattr(fig, "axes") else plt.gcf()
            for ax in fig.axes:
                for l in ax.lines:
                    r = np.asarray(l.get_ydata(), float)
                    if r.size >= 12: print(f"    {fn.__name__}: line '{l.get_label()[:24]}' n={r.size} values {np.round(r[:13], 3).tolist()}")
        except Exception as e: print(f"    {fn.__name__}: {type(e).__name__}: {str(e)[:200]}")
        plt.close("all")
