"""Mx-My contour at fixed N and eta_2D against the independent biaxial reference (oracles/ref_rc.RectRCBiax).

Section 300 x 500, fck 25 (fcd = 14.17), 8 bars of 314.16 mm2 (corners and mid-sides, cover 40), fyd = 391.3,
eps_ud = 10 permil, no hardening (with 67.5 permil the contour is empty: R-6).  N = -600 kN and N = +200 kN.
Reference: hull of all admissible planes at N (72 directions x 400 curvatures).  Compared as the radius of
the contour along 24 rays in the (Mx, My) plane; then eta_2D of demands placed at 0.5, 0.95, 1.05 of the
reference radius on three rays must come out 0.5, 0.95, 1.05."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.spatial import ConvexHull
from ref_rc import RectRCBiax, Conc, Steel
B, H, As = 300.0, 500.0, 314.16
bars_xy = [(40, 40), (150, 40), (260, 40), (40, 250), (260, 250), (40, 460), (150, 460), (260, 460)]
def radius(pts, th):
    h = ConvexHull(pts); v = pts[h.vertices]; d = np.array([np.cos(th), np.sin(th)]); best = None
    for i in range(len(v)):
        a, b = v[i], v[(i + 1) % len(v)]
        A = np.array([[d[0], a[0] - b[0]], [d[1], a[1] - b[1]]])
        if abs(np.linalg.det(A)) < 1e-9: continue
        t, s = np.linalg.solve(A, a)
        if t > 0 and -1e-9 <= s <= 1 + 1e-9: best = t if best is None else max(best, t)
    return best
def yaml_(demands):
    layers = [(40, 3 * As, [40, 150, 260]), (250, 2 * As, [40, 260]), (460, 3 * As, [40, 150, 260])]
    return gs.rect_yaml(B, H, layers, nfy=50, nfx=30, esu=0.01, demands=demands)
if __name__ == "__main__":
    ref = RectRCBiax(B, H, Conc(0.85 * 25 / 1.5), [(x, y, As, Steel(450 / 1.15, eps_ud=0.01)) for x, y in bars_xy], nx=150, ny=250)
    from gensec.solver import FiberSolver, NMDiagram
    for Nq in (-600e3, 200e3):
        rp = ref.contour(Nq, n_theta=72, n_k=200)
        d = gs.load(yaml_(None)); nmg = NMDiagram(FiberSolver(d["section"]))
        c = nmg.generate_mx_my(Nq, n_angles=72)
        if Nq == -600e3: print("contour keys:", list(c.keys()))
        g = np.column_stack([np.asarray(c["Mx"], float), np.asarray(c["My"], float)])
        nan = int(np.isnan(g).any(axis=1).sum()); g = g[~np.isnan(g).any(axis=1)]
        print(f"   gensec contour rows with NaN: {nan} of {nan + len(g)}")
        ths = np.linspace(0, 2 * np.pi, 24, endpoint=False)
        ratio = np.array([radius(g, t) / radius(rp, t) for t in ths])
        print(f"N = {Nq/1e3:.0f} kN: contour radius gensec/reference over 24 rays: min {ratio.min():.4f}, max {ratio.max():.4f}, mean {ratio.mean():.4f} ({len(g)} gensec points, {len(rp)} reference points)")
        dem = []
        for j, t in enumerate((0.3, 1.2, 2.5)):
            R = radius(rp, t)
            for f in (0.5, 0.95, 1.05):
                dem.append((f"t{j}_f{int(f*100)}", Nq / 1e3, f * R * np.cos(t) / 1e6, f * R * np.sin(t) / 1e6))
        res, ctx = gs.verify(yaml_(dem), n_points=100, flags={"eta_2D": True})
        for nm, *_ in dem:
            r = res[nm]
            print(f"   {nm}: target {int(nm.split('_f')[1])/100:.2f} | " + ", ".join(f"{k} = {r[k]:.4f}" if isinstance(r.get(k), (int, float)) else f"{k} = {r.get(k)}" for k in ("eta_2D", "eta_3D")) + f" | verified {r.get('verified')}")
