"""Bulk prestrain (uniform initial strain of the concrete), restrained by reinforcement: closed form.
rect 300x500, E_c = 30000 (declared SLS modulus); 8 phi 20 (As = 2513.3 mm2, symmetric, embedded), Es = 200000.
Concrete own strain = plane + eps_init.  eps_init = +3e-4 represents a free shrinkage of -3e-4.
No external load:  Ec*Ac*(eps + 3e-4) + Es*As*eps = 0,  Ac = 150000 - 2513.3
    eps = -3e-4 * 4.4246e9 / (4.4246e9 + 5.0265e8) = -2.6940e-4
    sigma_s = Es*eps = -53.88 MPa ; sigma_c = Ec*(eps + 3e-4) = +0.918 MPa
With the opposite sign convention the results change sign."""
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
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
section:
  B: 300
  H: 500
  bulk_material: conc
  n_fibers_y: 100
  prestrain: %s
  rebars:
    - {name: A1, x: 50,  y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: B1, x: 50,  y: 450, diameter: 20, material: steel, embedded: true}
    - {name: B2, x: 117, y: 450, diameter: 20, material: steel, embedded: true}
    - {name: B3, x: 183, y: 450, diameter: 20, material: steel, embedded: true}
    - {name: B4, x: 250, y: 450, diameter: 20, material: steel, embedded: true}
demands:
  - {name: G, N_kN: 0.0, Mx_kNm: 0.0, My_kNm: 0.0}
combinations:
  - name: S
    components: [{ref: G, factor: 1.0}]
    sls:
      moduli: {base: 30000.0}
      limits: {kind: characteristic, fyk: 500.0, decompression: false}
"""
def run(eps):
    rec = run_sls(gs.load(Y % repr(eps)), n_points=30, biaxial=False)["combinations"][0]
    r = rec.get("result", rec); r = r if "stages" in r else next(iter(r["points"].values()))
    st = r["stages"][-1]
    return st["plane"]["eps0"], st["concrete"]["sigma_max_MPa"], st["concrete"]["sigma_min_MPa"], st["elements"][0]["sigma_MPa"]
if __name__ == "__main__":
    for eps in (0.0003, -0.0003):
        e0, cmax, cmin, ss = run(eps)
        print(f"prestrain {eps:+.1e}: plane eps0 = {e0:+.5e}, concrete [{cmin:+.3f}, {cmax:+.3f}] MPa, rebar {ss:+.2f} MPa")
    print("hand for +3e-4: plane -2.6940e-4, concrete +0.918 MPa, rebar -53.88 MPa")
