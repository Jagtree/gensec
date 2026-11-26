"""Simplest post-tensioned case with a closed form.
Square 300x300, one tendon Ap=1000 mm2 at the centroid, jacked to 1000 MPa
(P = 1000 kN), then grouted.  External load: a negligible axial demand
(N = -1 kN) so that a history exists.  Linear concrete E = 30000 MPa.
Closed form at any time after jacking, before and after grouting:
    tendon stress   = 1000 MPa (nothing acts after the jack)
    concrete stress = -(P + 1 kN)/A_c = -1001e3/(90000-1000) = -11.25 MPa
                      (-11.12 MPa if the duct is not deducted)
Grouting changes no stress."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
Y = """
code: ec2
materials:
  conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 40, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
  strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 60
  tendons:
    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true}
demands:
  - {name: G, N_kN: -1.0, Mx_kNm: 0.0}
construction_history:
  - load:   {demand: G}
  - stress: {tendons: [P1], sigma_p0: 1000.0}
  - point:  jacked
  - grout:  {tendons: [P1]}
  - point:  grouted
combinations:
  - name: S
    at: [jacked, grouted]
    history_factors: {G: 1.0}
    gamma_P: 1.0
    components: []
    sls:
      moduli: {base: 30000.0}
      limits: {kind: characteristic, fyk: 450.0, decompression: false}
"""
def run(y):
    d = gs.load(y)
    out = run_sls(d, n_points=30, biaxial=False)
    return out["combinations"][0]
try:
    rec = run(Y)
except Exception as e:
    print("two anchors refused:", str(e)[:300]); rec = None
if rec is None:
    for pt in ("jacked", "grouted"):
        rec = run(Y.replace("at: [jacked, grouted]", f"at: {pt}"))
        for pname, r in rec["points"].items():
            if "stages" not in r:   # Phase 42 S-9 adaptation: not computable
                print(f"point {pname:8s}: {r['not_computable'][:60]}"); continue
            st = r["stages"][-1]; c = st["concrete"]
            el = [(e["kind"], round(e["sigma_MPa"], 3)) for e in st["elements"]]
            print(f"point {pname:8s}: last stage {st['name']:14s} concrete sigma in [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa  elements {el}  verified={r['verified']}")
else:
    for pname, r in rec["points"].items():
        if "stages" not in r:       # Phase 42 S-9 adaptation: not computable
            print(f"point {pname:8s}: {r['not_computable'][:60]}"); continue
        st = r["stages"][-1]; c = st["concrete"]
        el = [(e["kind"], round(e["sigma_MPa"], 3)) for e in st["elements"]]
        print(f"point {pname:8s}: last stage {st['name']:14s} concrete sigma in [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa  elements {el}  verified={r['verified']}")
print("closed form: concrete -11.25 MPa (duct deducted) / -11.12 MPa (gross); tendon 1000 MPa; at both points")
