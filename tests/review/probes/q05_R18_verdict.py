"""R-18 on the stage engine: staged-injection section, history
load G1, stress P1, stress P2, stress P3, point 'jacked' (no grout).
Linear hand values on the tendon-free transformed section (Ecm 35220, bars 628 mm2 at y=1140):
tendon stresses after the three jacks 1191.95 / 1251.33 / 1300.00 MPa (GenSec's own driver
returns the same) -> prestress 5615 kN.  With sigma_p0 on all three: 5850 kN."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
Ec = 22000.0 * 4.8 ** 0.3; Es = 200000.0
B, H, yr = 400.0, 1200.0, 600.0
yt = np.array([150.0, 200.0, 250.0]); Ap = 1500.0
def hand(sig):
    EA = Ec * B * H + (Es - Ec) * 628.0; ES = (Es - Ec) * 628.0 * (1140 - yr); EI = Ec * B * H ** 3 / 12 + (Es - Ec) * 628.0 * (1140 - yr) ** 2
    N = -420e3 - np.sum(sig) * Ap; M = -640e6 - np.sum(sig * Ap * (yt - yr))
    a, b = np.linalg.solve([[EA, ES], [ES, EI]], [N, M])
    return Ec * (a + b * (0 - yr)), Ec * (a + b * (H - yr)), N
src = open("examples/example_staged_injection.yaml").read()
a = src.index("construction_history:")
y = src[:a] + """construction_history:
  - load:   {demand: G1}
  - stress: {tendons: [P1], sigma_p0: 1300.0}
  - stress: {tendons: [P2], sigma_p0: 1300.0}
  - stress: {tendons: [P3], sigma_p0: 1300.0}
  - point:  jacked
combinations:
  - name: S
    at: jacked
    history_factors: {G1: 1.0}
    gamma_P: 1.0
    components: []
    sls:
      moduli: {base: 35220.46228893441}
      limits: {kind: characteristic, fyk: 450.0, decompression: false}
"""
r = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]["points"]["jacked"]
st = r["stages"][-1]; c = st["concrete"]
print(f"GenSec at 'jacked': external N = {st['cumulative']['N_kN']:.1f} kN, concrete bottom {c['sigma_min_MPa']:.3f} MPa, top {c['sigma_max_MPa']:.3f} MPa")
for lab, sig in (("hand, actual stresses 1191.95/1251.33/1300", np.array([1191.95, 1251.33, 1300.0])), ("hand, sigma_p0 on all three            ", np.array([1300.0] * 3))):
    b_, t_, N = hand(sig)
    print(f"{lab}: N = {N/1e3:.1f} kN, concrete bottom {b_:.3f} MPa, top {t_:.3f} MPa")
