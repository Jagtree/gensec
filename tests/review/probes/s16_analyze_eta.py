"""`gensec analyze --eta` (AnalysisEngine.compute_eta): on-demand utilisation without a domain.
Section of s03.  Reference resistance at N = -200 kN (sagging): maximum of the reviewer's M(chi) curve
over admissible planes.  Demands at 0.5, 0.9, 1.1 of it, plus a radial demand (N and M scaled together)."""
import sys, os, warnings, inspect
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, s03_moment_curvature as S
from scipy.optimize import brentq
from gensec.solver import FiberSolver
from gensec.solver.analysis import AnalysisEngine
N = -200e3
f = lambda c: min(S.ref_M(c, N)[3] + 0.0035, 0.01 - S.ref_M(c, N)[2])
cu = brentq(f, -6e-5, -1e-6); Mu = max(abs(S.ref_M(c, N)[1]) for c in np.linspace(cu, cu * 0.3, 200))
print(f"reference M_Rd(N = -200 kN) = {Mu/1e6:.2f} kNm")
eng = AnalysisEngine(FiberSolver(gs.load(S.Y)["section"]))
print(inspect.signature(eng.compute_eta))
for fct in (0.5, 0.9, 1.1):
    r = eng.compute_eta(N, -fct * Mu, 0.0)
    print(f"demand at {fct:.2f} M_Rd, N fixed: compute_eta ->", {k: (round(float(v), 4) if isinstance(v, (int, float, np.floating)) else v) for k, v in (r.items() if isinstance(r, dict) else {"eta": r}.items())})
