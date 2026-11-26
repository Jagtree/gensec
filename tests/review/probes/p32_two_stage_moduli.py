"""Two-stage composite (probe p30) with three declared substrate moduli.
Hand values scale exactly: stage-1 stresses do not depend on E1; stage-2
uses n = E2/E1.  Equilibrium of the reported field is checked by summation."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, p30_two_stage_composite as P
from gensec.solver.timeline_run import run_sls
def hand(E1, E2):
    n = E2 / E1; A1, A2 = 180000.0, 60000.0 * n
    yb = (A1 * 300 + A2 * 700) / (A1 + A2)
    I = 5.4e9 + A1 * (yb - 300) ** 2 + n * 300 * 200 ** 3 / 12 + A2 * (700 - yb) ** 2
    return lambda y: (-5.0 * (y - 300) / 300 - 120e6 * (y - yb) / I) if y < 600 else -n * 120e6 * (y - yb) / I
Ecm45 = 22000 * 5.3 ** 0.3
for E1 in (30000.0, Ecm45, 45000.0):
    E2 = E1 * 2 / 3
    y_ = P.Y.replace("base: 30000.0, topping: 20000.0", f"base: {E1!r}, topping: {E2!r}")
    r = run_sls(gs.load(y_), n_points=30, biaxial=False)["combinations"][0]["points"]["service"]
    b = r["stages"][-1]["fiber_field"]["bulk"]; y = np.asarray(b["y"]); s = np.asarray(b["sigma"]); dA = np.asarray(b["dA"])
    h = hand(E1, E2); g = lambda yy: float(s[np.isclose(y, yy)].mean())
    print(f"E1={E1:9.1f}: topping top (y=795) gensec {g(795.0):+.4f} hand {h(795.0):+.4f} ratio {g(795.0)/h(795.0):.4f} | precast bottom (y=5) gensec {g(5.0):+.4f} hand {h(5.0):+.4f}"
          f" | resultant of reported field N={np.sum(s*dA)/1e3:+8.3f} kN (ext 0) Mx={np.sum(s*dA*(y-400))/1e6:+9.3f} kNm (ext -210)")
