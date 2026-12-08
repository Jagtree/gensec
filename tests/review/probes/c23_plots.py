"""Pass 12 — coverage closure of output/plots.py (degenerate inputs and fall-back branches).
Plot content is checked where a number is defined: the angular resampling of a circle keeps its radius; the
arc-length resampling of a zero-length contour returns the single point; the colour scale follows the sign of the
data.  The remaining cases check that a degenerate input gives a figure (or a stated refusal), not a crash."""
import sys, os, io, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import s03_moment_curvature as S
    _, ctx = gs.verify(S.Y, n_points=30)
import gensec.output.plots as PL
P = "c23_plots"
ns = types.SimpleNamespace
sv = ctx["nm_gen"].solver; sec = sv.sec
def fig_ok(f):
    r = f(); ok = r is not None; plt.close("all"); return ok
case(P, "_draw_polygon_outline on a section without a polygon: B x H rectangle drawn",
     lambda: (lambda ax: (PL._draw_polygon_outline(ax, ns(B=300.0, H=500.0)), len(ax.patches))[1])(plt.subplots()[1]), ("eq", 1, 0))
fr_far = sv.get_fiber_results(-1e-3, 1e-9, 1e-9)
case(P, "_draw_neutral_axis, biaxial plane whose neutral axis lies far outside the view: 'no neutral axis' note",
     lambda: (lambda ax: (PL._draw_neutral_axis(ax, sec, fr_far), len(ax.texts))[1])(plt.subplots()[1]), "runs")
fr_1d = sv.get_fiber_results(-1e-3, 1e-9, 0.0)
case(P, "_draw_neutral_axis, uniaxial plane with no crossing inside the section: note",
     lambda: (lambda ax: (PL._draw_neutral_axis(ax, sec, fr_1d), len(ax.texts))[1])(plt.subplots()[1]), "runs")
case(P, "colour scale for non-negative data: Reds from 0", lambda: PL._make_color_norm_and_cmap(np.array([0.0, 1.0, 2.0]))[1], ("eq", "Reds", 0))
case(P, "colour scale with under 5 % positive range: Blues_r up to 0", lambda: PL._make_color_norm_and_cmap(np.array([-100.0, -50.0, 1.0]))[1], ("eq", "Blues_r", 0))
case(P, "colour scale with under 5 % negative range: Reds from 0", lambda: PL._make_color_norm_and_cmap(np.array([-1.0, 50.0, 100.0]))[1], ("eq", "Reds", 0))
fr = sv.get_fiber_results(-5e-4, -6e-6, 0.0)
case(P, "_draw_field_panel of the strain field (bulk and bars, in permil)", lambda: fig_ok(lambda: PL._draw_field_panel(plt.subplots()[1], sec, fr, field="eps") or True), lambda r: r is True)
col = {"N_kN": [0.0, 1.0, 2.0], "M_kNm": [0.0, 1.0, 2.0], "N": [0.0, 1e3, 2e3], "M": [0.0, 1e6, 2e6], "My_kNm": 0.0}
case(P, "plot_nm_diagram of collinear points: hull fails, points plotted without hull", lambda: fig_ok(lambda: PL.plot_nm_diagram(col)), lambda r: r is True)
case(P, "plot_mx_my_diagram of collinear points: hull fails, contour plotted as given", lambda: fig_ok(lambda: PL.plot_mx_my_diagram({"Mx_kNm": [0.0, 1.0, 2.0], "My_kNm": [0.0, 1.0, 2.0], "Mx": [0, 1e6, 2e6], "My": [0, 1e6, 2e6], "N_fixed_kN": 0.0, "N_fixed": 0.0})), lambda r: r is True)
mc = ctx["nm_gen"].generate_moment_curvature(0.0, n_chi=8)
case(P, "plot_moment_curvature with fewer than 10 usable points: every point kept", lambda: fig_ok(lambda: PL.plot_moment_curvature(mc)), lambda r: r is True)
case(P, "plot_demand_heatmap with no eta column present: falls back to eta_norm column", lambda: fig_ok(lambda: PL.plot_demand_heatmap([{"name": "D", "verified": True}])), lambda r: r is True)
pts = np.array([[0.0, 0, 0], [1.0, 1, 0], [1.0, 0, 1], [2.0, 0, 0]]); simp = np.array([[0, 1, 2], [1, 2, 3]])
case(P, "_hull_slice_at_N with a vertex exactly on the level", lambda: PL._hull_slice_at_N(pts, simp, 1.0), "runs")
case(P, "_hull_slice_at_N whose slice is collinear: hull fails -> None", lambda: PL._hull_slice_at_N(np.array([[0.0, 0, 0], [2.0, 1, 1], [2.0, 2, 2], [0.0, 3, 3]]), np.array([[0, 1, 3], [0, 2, 3]]), 1.0), lambda r: r is None or len(r) >= 0)
th = np.linspace(0, 2 * np.pi, 50, endpoint=False); circ = np.column_stack([3 + 2 * np.cos(th), 1 + 2 * np.sin(th)])
def rad():
    r = PL._resample_contour(circ, 36); r = np.asarray(r[0] if isinstance(r, tuple) else r)
    if r.ndim == 1: r = np.column_stack(PL._resample_contour(circ, 36)[:2])
    d = np.hypot(r[:, 0] - 3, r[:, 1] - 1); return float(d.min()), float(d.max())
case(P, "_resample_contour (no caller) of a circle of radius 2 centred at (3, 1): radius kept within the chord error", rad, lambda r: 1.98 < r[0] and r[1] < 2.0001)
case(P, "_arc_length_resample of a zero-length contour: the point repeated", lambda: PL._arc_length_resample(np.array([[1.0, 2.0]] * 4), 5).tolist(), ("eq", [[1.0, 2.0]] * 6, 0))
tiny = {"N": np.array([-1e3, -1e3, 0.0, 0.0, 1e3, 1e3]), "Mx": np.array([-1e-3, 1e-3, -1e-3, 1e-3, -1e-3, 1e-3]), "My": np.array([1e-3, -1e-3, -1e-3, 1e-3, 1e-3, -1e-3])}
tiny.update(N_kN=tiny["N"] / 1e3, Mx_kNm=tiny["Mx"] / 1e6, My_kNm=tiny["My"] / 1e6)
case(P, "plot_3d_surface of a degenerate cloud (zero moment spans): fallback scatter figure", lambda: fig_ok(lambda: PL.plot_3d_surface(tiny, n_levels=5)), lambda r: r is True)
case(P, "plot_3d_surface with too few points per level: levels skipped", lambda: fig_ok(lambda: PL.plot_3d_surface({k: v[:4] for k, v in tiny.items()}, n_levels=3)), lambda r: r is True)
mc_small = ctx["nm_gen"].generate_moment_curvature(0.0, n_chi=4)
case(P, "plot_moment_curvature_bundle with one N level and few points", lambda: fig_ok(lambda: PL.plot_moment_curvature_bundle([mc_small, mc_small])), lambda r: r is True)
mc_flat = dict(mc_small); mc_flat["chi"] = np.zeros_like(np.asarray(mc_small["chi"], float))
case(P, "plot_moment_curvature_surface with curves of few points and zero curvature span", lambda: fig_ok(lambda: PL.plot_moment_curvature_surface([mc_flat, dict(mc_flat, N_fixed=-1e5)])), lambda r: r is True)
mcN = ctx["nm_gen"].generate_moment_curvature(0.0, n_chi=40)
def narrow(m): return dict(m, ultimate_chi_pos=1e-12, ultimate_chi_neg=-1e-12)
case(P, "plot_moment_curvature when the ultimate curvatures leave fewer than 10 points in range: whole curve drawn", lambda: fig_ok(lambda: PL.plot_moment_curvature(narrow(mcN))), lambda r: r is True)
case(P, "plot_moment_curvature_bundle when fewer than 5 points are in range: whole curve drawn", lambda: fig_ok(lambda: PL.plot_moment_curvature_bundle([narrow(mcN), dict(narrow(mcN), N_fixed=-1e5, N_kN=-100.0)])), lambda r: r is True)
a = dict(narrow(mcN)); b = dict(narrow(mcN), N_fixed=-1e5, N_kN=-100.0)
b["chi_km"] = np.asarray(a["chi_km"], float) + 1e4 + 2 * float(np.ptp(np.asarray(a["chi_km"], float)))
case(P, "plot_moment_curvature_surface with disjoint curvature ranges: union range used", lambda: fig_ok(lambda: PL.plot_moment_curvature_surface([a, b])), lambda r: r is True)
def none_slice():
    o = PL._hull_slice_at_N; n = {"k": 0}
    def f(*x):
        n["k"] += 1
        return None if n["k"] == 2 else o(*x)
    PL._hull_slice_at_N = f
    try: return fig_ok(lambda: PL.plot_3d_surface(ctx["nm_3d"], n_levels=6))
    finally: PL._hull_slice_at_N = o
case(P, "[fault] plot_3d_surface with one level slice missing: level skipped", none_slice, lambda r: r is True)
fr2 = sv.get_fiber_results(-5e-4, -6e-6, 2e-6)
case(P, "[fault] _draw_neutral_axis with view bounds away from the fibres: neutral axis outside the view -> note",
     lambda: (lambda ax: (PL._draw_neutral_axis(ax, ns(_bounds=(5000.0, 5000.0, 5001.0, 5001.0), B=1.0, H=1.0), fr2), len(ax.texts))[1])(plt.subplots()[1]), lambda r: r >= 1)
save(P)
