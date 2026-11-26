"""Output branches never executed before, read back from the artists or the printed text.
(1) Section-property report with plastic moduli computed (the API path): shape factors Z/W.
    Rectangle 300x500: Z/W = 1.5 about both axes (bh^2/4 over bh^2/6).  Section with bars (v19 two-bar case): reported.
(2) Neutral axis of a one-column section (uniaxial branch of the drawing): the drawn y must be the zero-strain level
    y = y_ref - eps0/chi_x of the solved plane; a fully compressed state must draw no line.
(3) plot_section with casting steps (zones coloured by step) on the composite section: legend entries.
(4) Degenerate inputs: empty Mx-My contour, no demands in the utilisation chart, a 3-D cloud that is not a volume.
(5) Section-property figure with bars drawn and numbered; kern of a section with bars."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
with contextlib.redirect_stdout(io.StringIO()):
    import v16_exports as V, v19_ideal_props_external as V19, y07_true_uniaxial as Y7, v13_activate_bulk as V13, w06_section_report_polydraw as W6
from gensec.output import plots as P, geometry_plot as G
from gensec.geometry.properties import compute_section_properties
def T(f, *a, **k):
    try: return f(*a, **k)
    except BaseException as e: return f"{type(e).__name__}: {' '.join(str(e).split())[:150]}"
def printed(sec, props):
    b = io.StringIO()
    with contextlib.redirect_stdout(b): G.print_section_properties(sec, props)
    return b.getvalue()
if __name__ == "__main__":
    y = W6.Y.replace("shape: custom", "shape: rect").replace("params: {exterior: [[0, 0], [300, 0], [300, 200], [100, 200], [100, 500], [0, 500]]}", "params: {B: 300, H: 500}")
    sec = gs.load(y)["section"]; props = compute_section_properties(sec.polygon, (), compute_plastic=True)
    t = printed(sec, props); print("(1) rectangle:", [l.strip() for l in t.splitlines() if "Z/W" in l or "Z_x" in l or "Z_y" in l or "I_t" in l][:8])
    sec1, sv1, eng1, mr = Y7.case_rc()
    for lab, dem in (("bending", (-800e3, -0.8 * mr, 0.0)), ("full compression", (-2500e3, 0.0, 0.0))):
        s = sv1.solve_equilibrium(*dem); fr = sv1.get_fiber_results(s["eps0"], s["chi_x"], s["chi_y"])
        fig, ax = plt.subplots(); r = T(P._draw_neutral_axis, ax, sec1, fr)
        ys = [np.asarray(l.get_ydata(), float).tolist() for l in ax.lines]
        yref = float(getattr(sv1, "y_ref", sec1.y_centroid)); hand = yref - s["eps0"] / s["chi_x"] if abs(s["chi_x"]) > 1e-15 else None
        print(f"(2) {lab}: drawn {r}; line y = {ys}; hand zero-strain level y = {None if hand is None else round(hand, 3)} (section 0..500); texts {[tx.get_text()[:50] for tx in ax.texts]}"); plt.close(fig)
    secc = gs.load(V13.Y(5.858e-4, -100.0, 0.0))["section"]
    fig = T(P.plot_section, secc, None, "t", {0: 0, 1: 3}); 
    if isinstance(fig, str): print("(3)", fig)
    else:
        ax = fig.axes[0]; h, l = ax.get_legend_handles_labels(); print("(3) legend:", l, "| patches:", len(ax.patches)); plt.close("all")
    fig = T(P.plot_section, secc, None, "t", {0: 0}); 
    if not isinstance(fig, str): h, l = fig.axes[0].get_legend_handles_labels(); print("    zone never cast:", l); plt.close("all")
    e = {"N_fixed_kN": -800.0, "Mx_kNm": np.array([]), "My_kNm": np.array([])}
    fig = T(P.plot_mx_my_diagram, e); print("(4) empty contour:", fig if isinstance(fig, str) else [tx.get_text()[:60] for tx in fig.axes[0].texts]); plt.close("all")
    e2 = {"N_fixed_kN": -800.0, "Mx_kNm": np.array([np.nan, np.nan, np.nan]), "My_kNm": np.array([np.nan, np.nan, np.nan])}
    fig = T(P.plot_mx_my_diagram, e2); print("    all-NaN contour:", fig if isinstance(fig, str) else [tx.get_text()[:60] for tx in fig.axes[0].texts]); plt.close("all")
    fig = T(P.plot_demand_heatmap, []); print("    no demands:", fig if isinstance(fig, str) else [tx.get_text() for tx in fig.axes[0].texts]); plt.close("all")
    flat = {"N_kN": np.linspace(-1e3, 0, 30), "Mx_kNm": np.linspace(0, 100, 30), "My_kNm": np.zeros(30)}
    fig = T(P.plot_3d_surface, flat); print("    degenerate 3-D cloud:", fig if isinstance(fig, str) else [ax.get_title() for ax in fig.axes]); plt.close("all")
    two = V19.Y("true").replace("    - {name: A1, x: 150, y: 50, As: 2000.0, material: steel, embedded: true}", "    - {name: A1, x: 150, y: 50, As: 1000.0, material: steel, embedded: true}\n    - {name: A2, x: 150, y: 450, diameter: 20, material: steel, embedded: false}")
    sb = gs.load(two)["section"]; fig = T(G.plot_section_properties, sb)
    if isinstance(fig, str): print("(5)", fig)
    else:
        ax = fig.axes[0]; from matplotlib.patches import Circle
        circ = [(round(p.center[0], 1), round(p.center[1], 1), round(p.radius, 2)) for p in ax.patches if isinstance(p, Circle)]
        print("(5) bars drawn (x, y, radius):", circ, "| hand radii: sqrt(1000/pi) = 17.84, 10.0 | annotations:", [tx.get_text() for tx in ax.texts if len(tx.get_text()) <= 3][:6]); plt.close("all")
