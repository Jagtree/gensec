"""Declared pre-existing state (retrofit), by hand.

Square 300x300, Ec = Ecm(C40) = 35220.46 MPa (declared SLS modulus = code modulus,
to stay clear of R-16).  Existing bonded tendon P1 (1000 mm2, centred) at
sigma_pe = 1000 MPa; existing concrete strain consistent with it by statics:
    eps0 = -1000e3 / (Ec * (90000 - 1000)) = -3.1902e-4   (sigma_c = -11.236 MPa)
New tendon P2 (1000 mm2, same position) jacked to 1000 MPa against the section
with P1 bonded:  EA = Ec*89000 + Ep*1000 = 3.3296e9 N
    d_eps = -1000e3/EA = -3.0034e-4
    P1  : 1000 - Ep*3.0034e-4 = 941.43 MPa
    concrete : -11.236 - Ec*3.0034e-4 = -21.814 MPa   (+ -0.01 MPa from N = -1 kN)
"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
Y = """
code: ec2
schema_version: 1
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 40, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
  strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 60
  tendons:
    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}
    - {name: P2, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}
demands:
  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}
construction_history:
  - retrofit:
      concrete: {eps0: %(eps0)s, chi_x: 0.0, chi_y: 0.0, x_ref: 150.0, y_ref: 150.0, age_days: 10000}
      tendons:
        P1: {sigma_pe: 1000.0, age_days: 9970}
  - point:  existing
  - load:   {demand: G}
  - stress: {tendons: [P2], sigma_p0: 1000.0}
  - point:  jacked
combinations:
  - name: S
    at: [existing, jacked]
    history_factors: {G: 1.0}
    gamma_P: 1.0
    components: []
    sls:
      moduli: {base: 35220.46228893441}
      limits: {kind: characteristic, fyk: 450.0, decompression: false}
"""
def run(eps0):
    out = run_sls(gs.load(Y % {"eps0": repr(eps0)}), n_points=30, biaxial=False)
    return out["combinations"][0]["points"]
if __name__ == "__main__":
    Ec = 22000 * 4.8 ** 0.3
    for lab, e0 in (("consistent declared plane", -1000e3 / (Ec * 89000.0)), ("declared plane = 0 (not in equilibrium with a 1000 kN tendon)", 0.0)):
        print("---", lab, f"eps0 = {e0:.4e}")
        try:
            pts = run(e0)
        except Exception as e:
            print("   refused:", type(e).__name__, str(e)[:300]); continue
        for name, r in pts.items():
            for st in r["stages"][-1:]:
                c = st["concrete"]
                el = [(e["kind"], e.get("name", e.get("union_index")), round(e["sigma_MPa"], 2)) for e in st["elements"]]
                print(f"   point {name:9s} last stage {st['name']:12s} ext N {st['cumulative']['N_kN']:8.1f} kN | concrete [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa | {el}")
    print("hand: existing: concrete -11.236, P1 1000 | jacked: concrete -21.82, P1 941.43")
