"""Section-state figures: colour values read back from the artists against the solved state.
State of D1 = (-800 kN, -150 kNm, +40 kNm) on the section of v16; plane from solve_equilibrium (checked in earlier passes:
integrates to the demand).  Hand values from the plane: extreme concrete strains at the four corners,
bar strains eps0 + chi_x*(y - 250) - chi_y*(x - 150)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from gensec.output import plots as P
from gensec.solver import FiberSolver
sec = gs.load(V.Y)["section"]; sv = FiberSolver(sec)
s = sv.solve_equilibrium(-800e3, -150e6, 40e6); e0, cx, cy = float(s["eps0"]), float(s["chi_x"]), float(s["chi_y"])
fr = sv.get_fiber_results(e0, cx, cy)
eps = lambda x, y: e0 + cx * (y - 250.0) - cy * (x - 150.0)
corners = [eps(x, y) for x in (0, 300) for y in (0, 500)]
print(f"plane: corner strains min {min(corners)*1e3:.4f} max {max(corners)*1e3:.4f} permil | fibre-centre range (2.5 mm inside): "
      f"{min(eps(x, y) for x in (2.5, 297.5) for y in (2.5, 497.5))*1e3:.4f} .. {max(eps(x, y) for x in (2.5, 297.5) for y in (2.5, 497.5))*1e3:.4f}")
bars = [(50, 50), (117, 50), (183, 50), (250, 50), (50, 450), (250, 450)]
es = np.array([eps(x, y) for x, y in bars]); sg = np.clip(es * 200000.0, -434.783, 434.783)
print("bars by hand: strain permil", np.round(es * 1e3, 4), "| stress MPa", np.round(sg, 2))
for field in ("eps", "sigma"):
    fig = P.plot_section_state(sec, fr, field=field); fig = fig if hasattr(fig, "axes") else plt.gcf()
    for ax in fig.axes:
        for c in ax.collections:
            a = c.get_array()
            if a is not None and np.size(a) > 1:
                a = np.asarray(a, float); print(f"  field {field}: artist {type(c).__name__} n={a.size} values [{np.nanmin(a):.5g}, {np.nanmax(a):.5g}]  (axis '{ax.get_title()[:40]}')")
        for t in ax.texts[:8]:
            pass
    plt.close("all")
fig = P.plot_stress_profile(fr, sec); fig = fig if hasattr(fig, "axes") else plt.gcf()
for ax in fig.axes:
    for l in ax.lines:
        x = np.asarray(l.get_xdata(), float); y = np.asarray(l.get_ydata(), float)
        if x.size > 2: print(f"  stress profile '{ax.get_xlabel()[:20]}' vs '{ax.get_ylabel()[:20]}': x [{np.nanmin(x):.4g}, {np.nanmax(x):.4g}] y [{np.nanmin(y):.4g}, {np.nanmax(y):.4g}] n={x.size}")
    for c in ax.collections:
        o = np.asarray(c.get_offsets(), float)
        if o.size: print(f"  stress profile markers: x [{o[:,0].min():.4g}, {o[:,0].max():.4g}] y [{o[:,1].min():.4g}, {o[:,1].max():.4g}] n={len(o)}")
b = fr["bulk"]; r = fr["rebars"]
print("fibre results: bulk keys", list(b.keys()) if isinstance(b, dict) else type(b), "| rebar keys", list(r.keys()) if isinstance(r, dict) else type(r))
if isinstance(r, dict):
    print("  rebar eps permil:", np.round(np.asarray(r["eps"], float) * 1e3, 4), "| sigma:", np.round(np.asarray(r.get("sigma_net", r.get("sigma")), float), 2), "| sigma keys:", [k for k in r if "sig" in k])
if isinstance(b, dict):
    be = np.asarray(b["eps"], float); bs = np.asarray(b["sigma"], float)
    print(f"  bulk eps permil [{be.min()*1e3:.4f}, {be.max()*1e3:.4f}] | sigma [{bs.min():.3f}, {bs.max():.3f}] MPa (hand: sigma_min = -17*(1-(1-|eps|/2e-3)^2) at the most compressed fibre = {-17*(1-(1-min(1, abs(be.min())/2e-3))**2):.3f})")
