"""`gensec analyze` (AnalysisEngine): strain plane and force decomposition for an assigned demand,
against the reviewer's integration (section and laws of s03).  N = -200 kN, Mx = -150 kNm (sagging)."""
import sys, os, warnings, pprint
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
from scipy.optimize import fsolve
from gensec.solver import FiberSolver
from gensec.solver.analysis import AnalysisEngine
N, M = -200e3, -150e6
e0, chi = fsolve(lambda p: [(S.NM(p[0], p[1])[0] - N) / 1e3, (S.NM(p[0], p[1])[1] - M) / 1e6], [1e-3, -5e-6], xtol=1e-14)
r = S.NM(e0, chi)
x = (0 - (e0 + chi * 250)) / (-chi)          # depth of the neutral axis from the top fibre
print(f"reference: eps0 = {e0:.6e}, chi_x = {chi:.6e}, neutral axis depth from top = {x:.2f} mm, eps_s = {r[2]*1e3:.4f} permil, sigma_s = {min(S.Es*r[2], S.fyd):.2f} MPa, eps_c,top = {r[3]*1e3:.4f} permil")
d = gs.load(S.Y); eng = AnalysisEngine(FiberSolver(d["section"]))
a = eng.analyze(N, M, 0.0)
keys = list(a.keys()); print("keys:", keys)
flat = {k: v for k, v in a.items() if not isinstance(v, (dict, list, np.ndarray))}
pprint.pprint(flat, width=160)
for k, v in a.items():
    if isinstance(v, dict): print(k, "->", {kk: (round(vv, 3) if isinstance(vv, float) else (vv if not isinstance(vv, (dict, list, np.ndarray)) else type(vv).__name__)) for kk, vv in v.items()})
    if isinstance(v, list) and v and isinstance(v[0], dict): print(k, "->", [{kk: (round(vv, 3) if isinstance(vv, float) else vv) for kk, vv in it.items() if not isinstance(vv, (dict, list, np.ndarray))} for it in v][:6])
print("raw strain_state:", {k: float(v) for k, v in a["strain_state"].items()})
print("strains_ok:", a["strains_ok"])
for (n_, m_) in ((-200e3, -150e6), (0.0, -100e6), (-200e3, -10e6), (-1000e3, 0.0)):
    b_ = eng.analyze(n_, m_, 0.0)
    print(f"   N = {n_/1e3:.0f}, Mx = {m_/1e6:.0f}: converged {b_['converged']}, strains_ok {b_['strains_ok']}, eps0 {float(b_['strain_state']['eps0']):.4e}, chi_x {float(b_['strain_state']['chi_x']):.4e}")
