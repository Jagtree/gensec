"""NMDiagram.slice_mx_my_at_N (slice of the 3-D cloud) and NMDiagram.eta_demand, against the biaxial reference
of s12 (300x500, 8 bars, eps_ud = 10 permil), N = -600 kN."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s12_mxmy_contour as C
from ref_rc import RectRCBiax, Conc, Steel
from gensec.solver import FiberSolver, NMDiagram
ref = RectRCBiax(C.B, C.H, Conc(0.85 * 25 / 1.5), [(x, y, C.As, Steel(450 / 1.15, eps_ud=0.01)) for x, y in C.bars_xy], nx=150, ny=250)
Nq = -600e3; rp = ref.contour(Nq, n_theta=72, n_k=200)
nmg = NMDiagram(FiberSolver(gs.load(C.yaml_(None))["section"]))
nm3 = nmg.generate_biaxial(n_angles=72, n_points_per_angle=100)
sl = NMDiagram.slice_mx_my_at_N(nm3, Nq / 1e3, n_angles=72)
print("slice keys:", list(sl.keys()))
mx = np.asarray(sl.get("Mx", sl.get("Mx_kNm")), float); my = np.asarray(sl.get("My", sl.get("My_kNm")), float)
sc = 1e6 if np.nanmax(np.abs(mx)) < 1e4 else 1.0
g = np.column_stack([mx * sc, my * sc]); g = g[~np.isnan(g).any(axis=1)]
ths = np.linspace(0, 2 * np.pi, 24, endpoint=False)
ratio = np.array([C.radius(g, t) / C.radius(rp, t) for t in ths])
print(f"slice of the 3-D cloud at N = -600 kN: radius gensec/reference min {ratio.min():.4f} max {ratio.max():.4f} mean {ratio.mean():.4f} ({len(g)} points)")
for t in (0.3, 1.2, 2.5):
    R = C.radius(rp, t)
    out = []
    for f in (0.5, 0.95, 1.05, 2.0):
        r = nmg.eta_demand(Nq, f * R * np.cos(t), f * R * np.sin(t))
        out.append(f"{f:.2f} -> {r if not isinstance(r, dict) else {k: (round(float(v), 4) if isinstance(v, (int, float, np.floating)) else v) for k, v in r.items() if k in ('eta', 'inside', 'eta_2D')}}")
    print(f"eta_demand on the ray at {t} rad: " + " ; ".join(out))
print("--- banded slice against the reference at other axial forces (band = 5 % of the N range of the cloud)")
Nc = np.asarray(nm3["N_kN"], float); print(f"N range of the cloud [{Nc.min():.0f}, {Nc.max():.0f}] kN -> band +/- {max(10.0, (Nc.max()-Nc.min())*0.05):.0f} kN")
for Nq2 in (-1500e3, -2400e3, -2700e3, 600e3):
    rp2 = ref.contour(Nq2, n_theta=72, n_k=200)
    sl2 = NMDiagram.slice_mx_my_at_N(nm3, Nq2 / 1e3, n_angles=72)
    g2 = np.column_stack([np.asarray(sl2["Mx"], float), np.asarray(sl2["My"], float)])
    rr = np.array([C.radius(g2, t) / C.radius(rp2, t) for t in ths])
    print(f"N = {Nq2/1e3:6.0f} kN: slice radius / reference: min {rr.min():.3f} max {rr.max():.3f} mean {rr.mean():.3f}")
