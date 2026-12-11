"""Two-stage composite section, linear materials, by hand.

Precast  300 x 600 (y 0..600),  E1 = 30000 MPa.
Topping  300 x 200 (y 600..800), E2 = 20000 MPa, cast on the loaded precast.
Sign convention of GenSec: Mx = sum F (y - y_ref); sagging (bottom tension) is negative.

Stage 1  Mx = -90 kNm on the precast alone:  W = 300*600^2/6 = 18e6 mm3
         sigma(y) = -5.0 MPa * (y-300)/300      -> +5.000 at y=0, -5.000 at y=600
Stage 2  topping cast stress-free, then Mx = -120 kNm on the composite section.
         n = E2/E1 = 2/3; A1 = 180000 at 300, A2,eq = 40000 at 700
         ybar = 372.727 mm; I = 5.4e9 + 180000*72.727^2 + 200*200^3/12 + 40000*327.273^2 = 1.076974e10 mm4
         d_sigma(precast) = -120e6*(y-ybar)/I ; d_sigma(topping) = (2/3) * same
Totals   precast: y=0 -> +9.153 ; y=600 -> -7.532 MPa
         topping: y=600 -> -1.688 ; y=800 -> -3.174 MPa   (zero before stage 2)
"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
CONC = "{type: concrete, fck: %s, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}"
Y = f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c1: {CONC % 45.0}
  c2: {CONC % 30.0}
section:
  shape: rect
  params: {{B: 300, H: 800}}
  bulk_material: c1
  mesh_size: 10
  material_zones:
    - shape: custom
      name: topping
      material: c2
      params:
        exterior: [[0, 600], [300, 600], [300, 800], [0, 800]]
  mesh_method: grid
demands:
  - {{name: G1, N_kN: 0.0, Mx_kNm: -90.0, My_kNm: 0.0}}
  - {{name: Q,  N_kN: 0.0, Mx_kNm: -120.0, My_kNm: 0.0}}
construction_history:
  - load:  {{demand: G1}}
  - cast:  {{zone: topping, datum: auto}}
  - load:  {{demand: Q}}
  - point: service
combinations:
  - name: S
    at: service
    history_factors: {{G1: 1.0, Q: 1.0}}
    components: []
    sls:
      moduli: {{base: 30000.0, topping: 20000.0}}
      limits: {{kind: characteristic, fyk: 450.0, decompression: false}}
"""
I = 5.4e9 + 180000 * 72.727272727 ** 2 + 200 * 200 ** 3 / 12 + 40000 * 327.272727273 ** 2
yb = 372.727272727
def hand(y):
    if y < 600:
        return -5.0 * (y - 300) / 300 - 120e6 * (y - yb) / I
    return -(2 / 3) * 120e6 * (y - yb) / I
if __name__ == "__main__":
    d = gs.load(Y)
    rec = run_sls(d, n_points=30, biaxial=False)["combinations"][0]
    r = rec["points"]["service"]
    for st in r["stages"]:
        b = st["fiber_field"]["bulk"]; y = np.asarray(b["y"]); s = np.asarray(b["sigma"])
        print(st["name"], "zones", st["active_zones"], "plane", {k: f"{v:+.5e}" for k, v in st["plane"].items()})
    b = r["stages"][-1]["fiber_field"]["bulk"]; y = np.asarray(b["y"]); s = np.asarray(b["sigma"])
    print("  y[mm]   gensec[MPa]   hand[MPa]")
    for yy in (5.0, 295.0, 595.0, 605.0, 795.0):
        m = np.isclose(y, yy)
        print(f"  {yy:6.1f}  {float(s[m].mean()):+10.4f}  {hand(yy):+10.4f}   (n={m.sum()}, spread {float(np.ptp(s[m])):.1e})")
