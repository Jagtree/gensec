"""Staged SLS operations never executed before, by linear statics.
Square 300x300, E_c = 30000 (declared in the sls block), one centred bonded tendon Ap = 1000 mm2, Ep = 195000,
eps_pe = 5.0e-3 (embedded: concrete area net of the tendon = 89000 mm2).
Linear equilibrium of the bonded section under external N:  Ec*89000*e + Ep*1000*(eps_pe + e) = N
  stage 1 (N = -500 kN, eps_pe = 5e-3):  e = (-500e3 - 195000*1000*5e-3)/(30000*89000 + 195e6) = -1475e3/2.865e9 = -5.1483e-4
        concrete -15.445 MPa ; tendon 195000*(5e-3 - 5.1483e-4) = 874.61 MPa
  stage 2 (eps_override P1 -> 4.0e-3, no new load):  e = (-500e3 - 780e3)/2.865e9 = -4.4677e-4
        concrete -13.403 MPa ; tendon 195000*(4e-3 - 4.4677e-4) = 692.88 MPa
  stage 3 (bulk_eps = -2.0e-4 on the concrete: an imposed shortening, e.g. shrinkage):
        Ec*89000*(e - (-2e-4))... sign convention of the package: law evaluated at eps_section + bulk_eps_init ->
        Ec*89000*(e + b) + Ep*1000*(4e-3 + e) = -500e3 with b = -2e-4:  e = (-1280e3 + 30000*89000*2e-4)/2.865e9 = -2.6038e-4
        concrete 30000*(-2.6038e-4 - 2e-4) = -13.811 MPa ; tendon 195000*(4e-3 - 2.6038e-4) = 729.23 MPa
  (a concrete that wants to shorten and is restrained by the tendon should go towards TENSION, and the tendon should LOSE
   stress: with b = -2e-4 the package's convention gives the opposite; b = +2e-4 gives concrete -12.995, tendon 656.5.)"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
def Y(ops2, ops3, bonded="true"):
    return f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 40.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
  strand: {{type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 60
  tendons:
    - {{name: P1, x: 150, y: 150, Ap: 1000, material: strand, eps_pe: 0.005, bonded: {bonded}, embedded: true}}
demands:
  - {{name: G, N_kN: -500.0, Mx_kNm: 0.0, My_kNm: 0.0}}
combinations:
  - name: S
    stages:
      - name: s1
        components: [{{ref: G, factor: 1.0}}]
      - name: s2
        components: []
        section_ops: {ops2}
      - name: s3
        components: []
        section_ops: {ops3}
    sls:
      moduli: {{base: 30000.0}}
      limits: {{kind: characteristic, fpk: 1860.0, decompression: false}}
"""
def run(ops2, ops3, bonded="true"):
    rec = run_sls(gs.load(Y(ops2, ops3, bonded)), n_points=30, biaxial=False)["combinations"][0]
    r = rec.get("result", rec); r = r if "stages" in r else next(iter(r["points"].values()))
    out = []
    for st in r["stages"]:
        c = st["concrete"]; el = [round(e["sigma_MPa"], 2) for e in st["elements"]]
        out.append((st["name"], round(c["sigma_min_MPa"], 3), el, [(k["name"], round(k.get("value_MPa", float("nan")), 2) if "value_MPa" in k else None, k.get("skipped"), (k.get("reason") or "")[:60]) for k in st["checks"] if "tendon" in k["name"]]))
    return out, r
if __name__ == "__main__":
    for lab, o2, o3 in (("eps_override then bulk_eps -2e-4", "{eps_override: {P1: 0.004}}", "{bulk_eps: -0.0002}"), ("eps_override then bulk_eps +2e-4", "{eps_override: {P1: 0.004}}", "{bulk_eps: 0.0002}")):
        try:
            out, r = run(o2, o3)
            for row in out: print(f"{lab}: {row[0]} concrete {row[1]} MPa | tendon {row[2]} | checks {row[3]}")
        except Exception as ex: print(f"{lab}: {type(ex).__name__}: {str(ex)[:300]}")
    print("hand: s1 -15.445 / 874.61 ; s2 -13.403 / 692.88 ; s3 (b = -2e-4) -13.811 / 729.23 ; (b = +2e-4) -12.995 / 656.53")
    try:
        out, r = run("{eps_override: {P1: 0.004}}", "{}", bonded="false")
        for row in out: print(f"unbonded tendon: {row[0]} concrete {row[1]} MPa | tendon {row[2]} | checks {row[3]}")
        print("hand, unbonded (tendon force = Ep*Ap*eps_pe acting on the net concrete with the load): s1 (-500e3 - 975e3)/89000 = -16.573 MPa, tendon 975.0 ; s2 (-500e3 - 780e3)/89000 = -14.382, tendon 780.0")
    except Exception as ex: print(f"unbonded: {type(ex).__name__}: {str(ex)[:400]}")
