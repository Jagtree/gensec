"""Staged composite section (v13) with the engine's sign: declared 'datum' = MINUS the substrate plane (+5.858e-4).
Reference: reviewer's own strip integration (1 mm strips) of the two zones, topping strain = plane + 5.858e-4,
parabola-rectangle fcd = 17 MPa, strain limits -3.5e-3 at any fibre and -2e-3 at the pivot of each zone taken on its
own mechanical strain; scan of admissible planes -> convex hull -> largest |N| at Mx = +51 kNm (about y = 250)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, v13_activate_bulk as V
from scipy.spatial import ConvexHull
E0 = 2e-3 * (1 - np.sqrt(0.5))
y = np.arange(0.5, 500, 1.0); top = y > 400
def sig(e):
    e = np.asarray(e, float); s = np.where(e >= 0, 0.0, np.where(e >= -2e-3, -17.0 * (1 - (1 - e / -2e-3) ** 2), -17.0))
    return s
def ref_cloud():
    pts = []
    for eb in np.linspace(-3.5e-3, 3e-3, 261):          # strain at y = 0
        for et in np.linspace(-3.5e-3, 3e-3, 261):      # strain at y = 500 (section plane)
            e = eb + (et - eb) * y / 500.0
            em = e + np.where(top, E0, 0.0)
            if em.min() < -3.5e-3 - 1e-12: continue
            s = sig(em); F = s * 300.0
            pts.append((F.sum(), (F * (y - 250.0)).sum()))
    return np.array(pts)
if __name__ == "__main__":
    P = ref_cloud(); lo, hi = gs.hull_m_at_n(P[:, 0], P[:, 1], -1020e3)
    print(f"reference hull: N_min = {P[:,0].min()/1e3:.1f} kN ; at N = -1020: Mx in [{lo/1e6:.1f}, {hi/1e6:.1f}] kNm")
    # largest |N| at Mx = +51 kNm on the hull
    h = ConvexHull(P); v = P[h.vertices]; Ns = []
    for i in range(len(v)):
        a, b = v[i], v[(i + 1) % len(v)]
        if (a[1] - 51e6) * (b[1] - 51e6) <= 0 and a[1] != b[1]:
            t = (51e6 - a[1]) / (b[1] - a[1]); Ns.append(a[0] + t * (b[0] - a[0]))
    Nlim = min(Ns); print(f"reference: largest compression at Mx = +51 kNm: {Nlim/1e3:.1f} kN (no pivot-C rule applied: upper bound)")
    V.EXTRA = ("--n-points", "120")
    for Nf in (Nlim / 1e3 * 0.90, Nlim / 1e3 * 0.97, Nlim / 1e3 * 1.03):
        V.show(f"datum +{E0:.4e}, final N = {Nf:.0f} kN", V.Y(E0, Nf + 1020.0, 0.0))
