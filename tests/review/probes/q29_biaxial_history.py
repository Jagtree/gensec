"""Biaxial construction history, by statics, plus a rotation invariant.

Rectangle B = 300, H = 600, C40 (Ecm = 35220.46 MPa, also declared as SLS modulus).
One tendon Ap = 1000 mm2 at (x, y) = (75, 150): e_x = -75, e_y = -150 from the centroid.
History: load G (N = -1 kN), stress 1000 MPa (P = 1000 kN), point 'jacked', grout, point 'grouted'.
    A = 180000, Ix = 300*600^3/12 = 5.4e9, Iy = 600*300^3/12 = 1.35e9
    sigma(x, y) = -P/A - P*e_y*(y-300)/Ix - P*e_x*(x-150)/Iy          (P as compression)
    corner (0, 0):     -5.556 - 8.333 - 8.333 = -22.22 MPa ; corner (300, 600): +11.11 MPa
    at the tendon:     -5.556 - 4.167 - 4.167 = -13.89 MPa -> eps_c = -3.9435e-4
    eps_init = 1000/195000 + 3.9435e-4 = 5.5226e-3      (+ 1 kN axial: +1.6e-7)
Rotation by 90 degrees (B = 600, H = 300, tendon at (450, 75)): same eps_init, same stresses."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
from gensec.solver.timeline import ConstructionTimeline
def Y(B, H, xt, yt):
    return f"""
code: ec2
schema_version: 1
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete_ec2_gen1, enable_tension: false, fck: 40, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}}
  strand: {{type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}}
section:
  shape: rect
  params: {{B: {B}, H: {H}}}
  bulk_material: conc
  mesh_size: 10
  mesh_method: grid
  tendons:
    - {{name: P1, y: {yt}, x: {xt}, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}}
demands:
  - {{name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}}
construction_history:
  - load:   {{demand: G}}
  - stress: {{tendons: [P1], sigma_p0: 1000.0}}
  - point:  jacked
  - grout:  {{tendons: [P1]}}
  - point:  grouted
combinations:
  - name: S
    at: jacked
    history_factors: {{G: 1.0}}
    gamma_P: 1.0
    components: []
    sls:
      moduli: {{base: 35220.46228893441}}
      limits: {{kind: characteristic, fyk: 450.0, decompression: false}}
"""
def run(B, H, xt, yt):
    d = gs.load(Y(B, H, xt, yt)); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    res = ConstructionTimeline.from_block(d['construction_history']).resolve(sec, ddb)
    r = run_sls(d, n_points=24, biaxial=True)["combinations"][0]["points"]["jacked"]
    st = r["stages"][-1]; b = st["fiber_field"]["bulk"]
    return res.grout_eps_init["P1"], st, np.asarray(b["x"]), np.asarray(b["y"]), np.asarray(b["sigma"])
if __name__ == "__main__":
    P = 1000e3
    hand = lambda x, y: -(P + 1e3) / 180000 - P * (-150) * (y - 300) / 5.4e9 - P * (-75) * (x - 150) / 1.35e9
    e, st, x, y, s = run(300, 600, 75, 150)
    print(f"upright: eps_init = {e*1e3:.5f} permil (hand 5.52276) ; external {st['cumulative']}")
    for (xx, yy) in ((5.0, 5.0), (295.0, 595.0), (295.0, 5.0), (5.0, 595.0)):
        i = np.argmin((x - xx) ** 2 + (y - yy) ** 2)
        print(f"   fibre ({x[i]:.1f}, {y[i]:.1f}): gensec {s[i]:+.3f} MPa, hand {hand(x[i], y[i]):+.3f}")
    e2, st2, x2, y2, s2 = run(600, 300, 450, 75)
    print(f"rotated 90 deg: eps_init = {e2*1e3:.5f} permil ; external {st2['cumulative']} ; sigma range [{s2.min():.3f}, {s2.max():.3f}] vs upright [{s.min():.3f}, {s.max():.3f}]")
