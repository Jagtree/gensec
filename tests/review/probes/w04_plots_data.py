"""What the figures draw, read back from the matplotlib artists and compared with numbers.
Section 300x500, 6 bars (v16).  Demand D1 = (-800 kN, -150 kNm, +40 kNm).
(1) plot_nm_diagram: plotted cloud/hull = domain arrays in kN, kNm; the demand marker at (Mx, N) = (-150, -800).
(2) plot_mx_my_diagram: plotted contour = contour arrays in kNm.
(3) plot_moment_curvature: plotted curve = (chi*1e6 [1/km], M/1e6 [kNm]).
(4) plot_3d_surface: its own slices of the hull (_hull_slice_at_N) against the reviewer's biaxial reference contour.
(5) plot_section_state: fibre colours = strain/stress of the solved state; neutral axis: the drawn line must satisfy
    eps0 + chi_x*(y - y_ref) - chi_y*(x - x_ref) = 0 at its end points (sign convention of the package)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gensec.output import plots as P
from gensec.solver import FiberSolver, NMDiagram
def artists(fig):
    out = []
    for ax in fig.axes:
        for l in ax.lines:
            x = np.asarray(l.get_xdata(), float); y = np.asarray(l.get_ydata(), float)
            if len(x): out.append(("line", ax.get_xlabel(), ax.get_ylabel(), x, y))
        for c in ax.collections:
            try: o = np.asarray(c.get_offsets(), float)
            except Exception: continue
            if o.size: out.append(("scatter", ax.get_xlabel(), ax.get_ylabel(), o[:, 0], o[:, 1]))
    return out
def rng(a): return f"[{np.nanmin(a):.2f}, {np.nanmax(a):.2f}]"
if __name__ == "__main__":
    data = gs.load(V.Y); sec = data["section"]; sv = FiberSolver(sec); nmg = NMDiagram(sv)
    dem = [{"name": "D1", "N": -800e3, "Mx": -150e6, "My": 40e6}]
    nm = nmg.generate(n_points=60)
    Nk = np.asarray(nm["N"], float) / 1e3; Mk = np.asarray(nm.get("M", nm.get("Mx")), float) / 1e6
    print(f"(1) domain arrays: N {rng(Nk)} kN, M {rng(Mk)} kNm")
    fig = P.plot_nm_diagram(nm, demands=[(-800.0, -150.0, "D1")]); fig = fig if hasattr(fig, "axes") else plt.gcf()
    for k, xl, yl, x, y in artists(fig): print(f"    {k:7s} x='{xl}' {rng(x)} | y='{yl}' {rng(y)} | n={len(x)}")
    plt.close("all")
    mm = nmg.generate_mx_my(-800e3, n_angles=36)
    print(f"(2) contour arrays: Mx {rng(np.asarray(mm['Mx'])/1e6)} My {rng(np.asarray(mm['My'])/1e6)} kNm")
    fig = P.plot_mx_my_diagram(mm, demands=[(-150.0, 40.0, "D1")]); fig = fig if hasattr(fig, "axes") else plt.gcf()
    for k, xl, yl, x, y in artists(fig): print(f"    {k:7s} x='{xl}' {rng(x)} | y='{yl}' {rng(y)} | n={len(x)}")
    plt.close("all")
    mc = nmg.generate_moment_curvature(-800e3)
    ck = [k for k in mc if "chi" in k.lower() and hasattr(mc[k], "__len__")]; mk = [k for k in mc if k.lower().startswith("m") and hasattr(mc[k], "__len__")]
    print(f"(3) M-chi arrays: {ck[0]} {rng(np.asarray(mc[ck[0]], float)*1e6)} 1/km ; {mk[0]} {rng(np.asarray(mc[mk[0]], float)/1e6)} kNm")
    fig = P.plot_moment_curvature(mc); fig = fig if hasattr(fig, "axes") else plt.gcf()
    for k, xl, yl, x, y in artists(fig)[:4]: print(f"    {k:7s} x='{xl}' {rng(x)} | y='{yl}' {rng(y)} | n={len(x)}")
    plt.close("all")
    # (4) hull slice used by the 3-D figure
    from scipy.spatial import ConvexHull
    from ref_rc import RectRCBiax, Conc, Steel
    nm3 = nmg.generate_biaxial(n_angles=36, n_points_per_angle=80)
    pts = np.column_stack([np.asarray(nm3["Mx"], float), np.asarray(nm3["My"], float), np.asarray(nm3["N"], float)]); pts = pts[np.all(np.isfinite(pts), axis=1)]
    h = ConvexHull(pts)
    bars = [(50, 50), (117, 50), (183, 50), (250, 50), (50, 450), (250, 450)]
    ref = RectRCBiax(300, 500, Conc(17.0), [(x, y, 314.159, Steel(500 / 1.15, eps_ud=0.01)) for x, y in bars], nx=60, ny=100)
    from s12_mxmy_contour import radius
    for N in (-800e3, -2400e3):
        sl = P._hull_slice_at_N(pts, h.simplices, N)
        sl = np.asarray(sl, float) if sl is not None else None
        if sl is None or len(sl) < 3: print(f"(4) N = {N/1e3:.0f}: no slice"); continue
        c = sl[:, :2]
        rp = ref.contour(N, n_theta=24, n_k=100)
        q = [radius(c, t) / radius(rp, t) for t in np.linspace(0, 2*np.pi, 12, endpoint=False)]
        print(f"(4) hull slice of the 3-D figure at N = {N/1e3:.0f} kN: {len(c)} pts, radius / reference: min {min(q):.3f} max {max(q):.3f}")
    # (5) section state
    eng_sol = sv.solve_equilibrium(-800e3, -150e6, 40e6)
    fr = sv.get_fiber_results(eng_sol["eps0"], eng_sol["chi_x"], eng_sol["chi_y"]) if hasattr(sv, "get_fiber_results") else None
    print("(5) plane:", {k: float(eng_sol[k]) for k in ("eps0", "chi_x", "chi_y")}, "| fiber result keys:", list(fr.keys())[:12] if isinstance(fr, dict) else type(fr))
    if fr is not None:
        fig, ax = plt.subplots()
        try:
            P._draw_neutral_axis(ax, sec, fr)
            for l in ax.lines:
                x = np.asarray(l.get_xdata(), float); y = np.asarray(l.get_ydata(), float)
                xr = getattr(sec, "x_ref", getattr(sec, "x_centroid", 150.0)); yr = getattr(sec, "y_ref", getattr(sec, "y_centroid", 250.0))
                e = eng_sol["eps0"] + eng_sol["chi_x"] * (y - yr) - eng_sol["chi_y"] * (x - xr)
                print(f"    neutral-axis line ends x {np.round(x, 2)} y {np.round(y, 2)} -> strain of the solved plane there: {np.array2string(e, precision=3)}")
        except Exception as ex: print("    neutral axis:", type(ex).__name__, str(ex)[:200])
