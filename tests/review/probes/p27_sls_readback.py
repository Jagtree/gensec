"""GenSec's own SLS engine at 'transfer' of the staged-injection example:
tendon stresses it reports, vs the linear staged hand values
(P1 1197.5, P2 1254.5, P3 1300.0 MPa; P3 is jacked last and must read its
jacking stress)."""
import sys, os, warnings, pprint, re
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs
from gensec.solver.timeline_run import run_sls
src = open("examples/example_staged_injection.yaml").read()
head = src[:src.index("combinations:")]
y = head + """combinations:
  - name: SLS_transfer
    at: transfer
    history_factors: {G1: 1.0}
    gamma_P: 1.0
    components: []
    sls:
      moduli: {base: 35220.46228893441}
      limits: {kind: characteristic, fyk: 450.0, decompression: false}
"""
d = gs.load(y)
out = run_sls(d, n_points=30, biaxial=False)
rec = out["combinations"][0]
r = rec["points"]["transfer"]
print("keys:", list(r.keys()))
pprint.pprint(r, width=170, depth=4, compact=True)
print("\n================ per stage: concrete extreme stresses and element stresses")
import numpy as np
for st in r["stages"]:
    c = st["concrete"]
    print(f"{st['name']:22s} ext(N,Mx)=({st['cumulative']['N_kN']:.1f},{st['cumulative']['Mx_kNm']:.1f})  plane eps0={st['plane']['eps0']:+.5e} chi_x={st['plane']['chi_x']:+.5e}  conc sig_min={c['sigma_min_MPa']:.3f} at {c['at_min']}  sig_max={c['sigma_max_MPa']:.3f} at {c['at_max']}")
    for e in st["elements"]:
        print("      ", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in e.items() if not isinstance(v, (dict, list))})
last = r["stages"][-1]
print("checks:"); pprint.pprint(last["checks"], width=170)
ff = last["fiber_field"]["bulk"]
print({k: (np.asarray(v).shape, float(np.min(v)), float(np.max(v))) for k, v in ff.items() if hasattr(v, "__len__") and not isinstance(v, str)})
print("\n================ equilibrium of the state the SLS engine reports (reviewer's own summation)")
for st in r["stages"]:
    b = st["fiber_field"]["bulk"]
    y = np.asarray(b["y"]); s = np.asarray(b["sigma"]); dA = np.asarray(b["dA"])
    N = float(np.sum(s * dA)); M = float(np.sum(s * dA * (y - 600.0)))
    As = {0: 314.0, 1: 314.0, 2: 1500.0, 3: 1500.0, 4: 1500.0}
    Nc, Mc = N, M
    for e in st["elements"]:
        F = e["sigma_MPa"] * As[e["union_index"]]
        N += F; M += F * (e["y"] - 600.0)
    print(f"{st['name']:22s} internal N={N/1e3:9.1f} kN Mx={M/1e6:9.1f} kNm (concrete alone {Nc/1e3:8.1f}, {Mc/1e6:8.1f}) | external N={st['cumulative']['N_kN']:8.1f} Mx={st['cumulative']['Mx_kNm']:8.1f}"
          f" | E*plane at y=0: {35220.46*(st['plane']['eps0']-600*st['plane']['chi_x']):7.2f} MPa, reported bulk sigma at bottom row: {float(s[np.argmin(y)]):6.2f}")
