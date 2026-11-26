"""History b of q24 (stress P1, grout P1, interval 60 d, stress P2, grout P2):
read-back of both tendons in a linear view of the final bonded state, under the true
external demand G1.  Invariant: P2, jacked last, reads its jacking stress 1300 MPa.
P1: 1300 - (interval loss reported by GenSec) - Ep * d_eps(y=150) of the P2 jack.
Run with PYTHONPATH=src and with PYTHONPATH=/tmp/fix/src (author's R-15 fix)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, q24_interval_between_jacks as Q
import gensec.solver.posttension as pt
from gensec.solver.integrator import FiberSolver
from gensec.solver.section_state import materialize_view
from gensec.solver.sls import sls_view
calls = []
o = pt.grout_selfconsistent
def w(section, result, indices, **kw):
    out = o(section, result, indices, **kw); calls.append((list(indices), kw, out[1])); return out
pt.grout_selfconsistent = w
d, tl, res, ddb = Q.resolve(Q.H["b: interval between grout P1 and stress P2"]); sec = d["section"]
idx, kw, eps = calls[-1]
st = pt._bonded_state(sec, kw["base_state"], idx, [eps[j] for j in idx])
view = materialize_view(sec, st)
solver = FiberSolver(sls_view(view, kw["modmap"]))
s = solver.solve_equilibrium(-420e3, -640e6, 0.0)
tr = res.losses_trace[3][0]
e1 = [v for k, v in res.losses_ops[3]["eps_override"].items()][0]
for name, y, e_init in (("P1", 150.0, e1), ("P2", 200.0, res.grout_eps_init["P2"])):
    print(f"{name}: prestrain {e_init*1e3:.4f} permil, plane strain {(s['eps0'] + s['chi_x']*(y - solver.y_ref))*1e3:+.4f} permil -> sigma = {195000*(e_init + s['eps0'] + s['chi_x']*(y - solver.y_ref)):.2f} MPa")
print(f"GenSec loss trace: P1 after the interval {tr.sigma_p['P1']:.2f} MPa; tendons listed in the interval: {sorted(tr.sigma_p0)} with sigma_p0 {dict((k, round(v, 2)) for k, v in tr.sigma_p0.items())}")
print("demand_after used at the P2 grout [kN, kNm]:", round(kw["demand_after"][0] / 1e3, 1), round(kw["demand_after"][1] / 1e6, 1), " (true external: -420, -640)")
