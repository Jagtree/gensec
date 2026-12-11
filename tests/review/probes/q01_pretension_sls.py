"""Bonded tendon declared with eps_pe (pre-tensioning), no construction history.
Square 300x300, E_c = 30000 (declared SLS modulus), centred strand Ap = 1000 mm2,
Ep = 195000, eps_pe = 0.005, external N = -1 kN.
Statics + compatibility (eps_pe = strain difference tendon/concrete):
    eps = -(Ep*Ap*eps_pe + 1e3) / (Ec*(A - Ap) + Ep*Ap) = -3.407e-4
    concrete = Ec*eps = -10.22 MPa ; tendon = Ep*(eps_pe + eps) = 908.6 MPa
If eps_pe were instead the tendon strain in the final state: tendon 975 MPa, concrete -10.97 MPa.
Either way the reported field must balance: N_c + N_p = -1 kN."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
Y = """
code: ec2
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
    - {name: S1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.005, bonded: true, embedded: true}
demands:
  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}
combinations:
  - name: S
    components: [{ref: G, factor: 1.0}]
    sls:
      moduli: {base: 30000.0}
      limits: {kind: characteristic, fyk: 450.0, decompression: false}
"""
if __name__ == "__main__":
    out = run_sls(gs.load(Y), n_points=30, biaxial=False)
    rec = out["combinations"][0]
    print("record keys:", list(rec.keys()))
    r = rec.get("result", rec)
    import pprint
    stages = r["stages"] if "stages" in r else next(iter(r["points"].values()))["stages"]
    for st in stages:
        c = st["concrete"]; b = st["fiber_field"]["bulk"]
        s = np.asarray(b["sigma"]); dA = np.asarray(b["dA"])
        el = [(e["kind"], round(e["sigma_MPa"], 2)) for e in st["elements"]]
        Np = sum(e["sigma_MPa"] * 1000.0 for e in st["elements"])
        print(f"{st['name']}: concrete [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa, elements {el}, sum dA {dA.sum():.0f}, N_c {np.sum(s*dA)/1e3:.1f} kN, N_p {Np/1e3:.1f} kN, external {st['cumulative']['N_kN']}")
    print("hand: concrete -10.22 MPa, tendon 908.6 MPa (eps_pe as strain difference)")
