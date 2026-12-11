"""Demand-side prestress action (no construction history), by statics.

(a) Square 300x300, E = 30000: stage 1 G (N = -1 kN), stage 2 action P = 1000 kN at y = 50
    (100 mm below the centroid):  sigma = -(1001e3)/90000 -/+ 1000e3*100*150/6.75e8
    -> bottom -33.34 MPa, top +11.10 MPa.
(b) T section (web 200x400, flange 600x100 on top), A = 140000 mm2,
    centroid y = (80000*200 + 60000*450)/140000 = 307.143 mm.
    Action P = 1400 kN applied AT the centroid -> uniform stress -1400e3/140000 = -10.00 MPa,
    zero curvature.  Same force as an ordinary demand N = -1400 kN, Mx = 0 must give the same."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
CONC = "conc: {type: concrete, fck: 40.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}"
SQ = """  shape: rect
  params: {B: 300, H: 300}
  bulk_material: conc
  mesh_size: 10
  mesh_method: grid
"""
TEE = """  shape: custom
  params:
    exterior: [[200, 0], [400, 0], [400, 400], [600, 400], [600, 500], [0, 500], [0, 400], [200, 400]]
  bulk_material: conc
  mesh_size: 10
  mesh_method: grid
"""
def yaml_(section, stage2, G="{name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}"):
    return f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  {CONC}
section:
{section}demands:
  - {G}
  - {{name: PN, N_kN: -1400.0, Mx_kNm: 0.0, My_kNm: 0.0}}
combinations:
  - name: S
    stages:
      - name: g
        components: [{{ref: G, factor: 1.0}}]
      - name: prestress
{stage2}
    sls:
      moduli: {{base: 30000.0}}
      limits: {{kind: characteristic, fyk: 450.0, decompression: false}}
"""
def run(y):
    rec = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]
    r = rec.get("result", rec); r = r if "stages" in r else next(iter(r["points"].values()))
    st = r["stages"][-1]; b = st["fiber_field"]["bulk"]
    return st, np.asarray(b["y"]), np.asarray(b["sigma"])
if __name__ == "__main__":
    st, y, s = run(yaml_(SQ, "        components: []\n        prestress_actions:\n          - {P_kN: 1000, x: 150, y: 50}"))
    print(f"(a) square: sigma(y=5) = {s[np.isclose(y, 5)].mean():+.3f} (hand -33.34 + 0.74 = -32.60 at the fibre row), sigma(y=295) = {s[np.isclose(y, 295)].mean():+.3f} (hand +10.36) ; ext {st['cumulative']}")
    for lab, st2 in (("action at the centroid", "        components: []\n        prestress_actions:\n          - {P_kN: 1400, x: 300, y: 307.142857}"), ("demand N = -1400 kN", "        components: [{ref: PN, factor: 1.0}]")):
        st, y, s = run(yaml_(TEE, st2))
        print(f"(b) tee, {lab:24s}: sigma min {s.min():+.4f} max {s.max():+.4f} MPa (hand -10.007 uniform) ; plane {st['plane']} ; ext {st['cumulative']}")
