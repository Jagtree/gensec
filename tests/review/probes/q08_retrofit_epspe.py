"""Retrofit case q06 with the pre-existing tendon's prestrain ALSO declared on the
section entry (eps_pe = sigma_pe/Ep - eps0 = 5.4472e-3): does the SLS walk then see it?"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs, q06_retrofit as Q
from gensec.solver.timeline_run import run_sls
Ec = 22000 * 4.8 ** 0.3; e0 = -1000e3 / (Ec * 89000.0)
Y = Q.Y.replace("{name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0,", "{name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0054472,")
try:
    pts = run_sls(gs.load(Y % {"eps0": repr(e0)}), n_points=30, biaxial=False)["combinations"][0]["points"]
    for name, r in pts.items():
        st = r["stages"][-1]; c = st["concrete"]
        print(f"point {name:9s} concrete [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa | tendons {[round(e['sigma_MPa'], 2) for e in st['elements']]}")
except Exception as e:
    print("refused:", type(e).__name__, str(e)[:500])
print("hand: existing: concrete -11.236, P1 1000 | jacked: concrete -21.82, P1 941.43")
