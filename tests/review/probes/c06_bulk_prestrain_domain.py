"""Resistance domain of the 300x500 section of v16 (fcd = 17 MPa, no tension; 4 phi 20 at y = 50, 2 phi 20 at y = 450, fyd 434.78, eps_ud 0.01) with a bulk pre-strain
b = -5e-4 (section: {prestrain: -0.0005}): the law is evaluated at mechanical strain = section strain + b.
Reference: the reviewer's strip integration over strain planes whose MECHANICAL strains satisfy the declared limits
(eps_cu2 = -3.5e-3 at any fibre; pivot: eps_c2 = -2e-3 at the point (1 - eps_c2/eps_cu2) h from the compressed face,
EN 1992-1-1 6.1(5)), 1 mm strips; convex hull of the admissible states.  Without pre-strain the same reference reproduces
GenSec's domain (control).  Compared: N range, and M at N = -500, -1500, -2000 kN."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V16
from scipy.spatial import ConvexHull
from gensec.solver import FiberSolver, NMDiagram
y = np.arange(0.5, 500, 1.0)
def sig(e):
    return np.where(e >= 0, 0.0, np.where(e >= -2e-3, -17.0 * (1 - (1 - e / -2e-3) ** 2), -17.0))
def reference(b):
    pts = []
    for e_top in np.linspace(-3.5e-3, 0.0125, 401):
        for e_bot in np.linspace(-3.5e-3, 0.0125, 401):
            em = (e_bot + (e_top - e_bot) * y / 500.0) + b
            if em.min() < -3.5e-3 - 1e-12: continue
            # pivot rule on mechanical strains when the whole section is compressed
            if em.max() <= 0.0:
                lo, hi = (em[0], em[-1]) if em[0] < em[-1] else (em[-1], em[0])
                ec = lo + (hi - lo) * (1 - 2.0 / 3.5) if False else None
                yy = 500.0 * (2.0 / 3.5) if em[-1] < em[0] else 500.0 * (1 - 2.0 / 3.5)
                e_piv = np.interp(500.0 - yy if em[-1] < em[0] else yy, y, em) if False else np.interp(500.0 * (1 - 2.0 / 3.5) if em[-1] < em[0] else 500.0 * (2.0 / 3.5), y, em)
                if e_piv < -2e-3 - 1e-12: continue
            es = np.array([e_bot + (e_top - e_bot) * 50 / 500.0, e_bot + (e_top - e_bot) * 450 / 500.0])
            if np.abs(es).max() > 0.01 + 1e-12: continue
            fs = np.clip(200000.0 * es, -434.783, 434.783) * np.array([1256.64, 628.32])
            fc = sig(em) * 300.0
            # displaced concrete at the bars
            fdisp = -np.interp([50.0, 450.0], y, sig(em)) * np.array([1256.64, 628.32])
            F = fc.sum() + fs.sum() + fdisp.sum(); Mm = (fc * (y - 250.0)).sum() + ((fs + fdisp) * (np.array([50.0, 450.0]) - 250.0)).sum()
            pts.append((F, Mm))
    return np.array(pts)
def m_at(P, Nq):
    lo, hi = gs.hull_m_at_n(P[:, 0], P[:, 1], Nq); return hi
if __name__ == "__main__":
    for b, extra in ((0.0, ""), (-5e-4, "  prestrain: -0.0005\n")):
        R = reference(b); g = NMDiagram(FiberSolver(gs.load(V16.Y.replace("  bulk_material: conc\n", "  bulk_material: conc\n" + extra) if extra else V16.Y)["section"])).generate(n_points=200)
        N = np.asarray(g["N"], float); M = np.asarray(g.get("M", g.get("Mx")), float); ok = np.isfinite(N) & np.isfinite(M)
        G = np.column_stack([N[ok], M[ok]])
        print(f"b = {b}: N range reference [{R[:,0].min()/1e3:.1f}, {R[:,0].max()/1e3:.1f}] kN | GenSec [{G[:,0].min()/1e3:.1f}, {G[:,0].max()/1e3:.1f}] kN")
        for Nq in (-200e3, -500e3, -1000e3, -1500e3, -2000e3, -2800e3):
            try: mr = m_at(R, Nq) / 1e6
            except Exception: mr = float("nan")
            try: mg = m_at(G, Nq) / 1e6
            except Exception: mg = float("nan")
            print(f"     N = {Nq/1e3:.0f} kN: M_Rd reference {mr:.2f} kNm | GenSec {mg:.2f} kNm")
