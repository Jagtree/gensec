"""Casting of a bulk zone in a staged ULS combination (`section_ops: activate_bulk`), by statics.
Base 300x400 (y 0..400) + topping 300x100 (y 400..500), both fcd = 0.85*30/1.5 = 17 MPa, no tension, no reinforcement.
Stage 1 (topping not cast): N = -1020 kN centred on the base (Mx about the envelope centroid y = 250:
        the base centroid is y = 200, so Mx = N*(200-250) = +51 kNm in the GenSec convention Mx = sum F (y - y_ref)).
        Uniform base stress = -1020e3/120000 = -8.5 MPa = fcd/2 -> eps = -2e-3*(1 - sqrt(0.5)) = -5.858e-4.
Stage 2: topping cast with datum = the base plane (eps0 = -5.858e-4, chi = 0): topping stress-free, nothing else changes.
Stage 3: more centred load on the composite section.  Capacity check of the END state, pure compression about the
        plastic centroid: the base may reach -2e-3 (pivot C), the topping then sits at -2e-3 + 5.858e-4 = -1.414e-3
        -> sigma_top = 17*(1 - (1 - 0.7071)^2) = 15.54 MPa.
        N_max (uniform plane) = 17*120000 + 15.54*30000 = 2040 + 466.3 = 2506.3 kN  (vs 2550 kN if cast together)
Alternative declaration: datum zero (eps0 = 0): the topping is strained with the base from the origin -> it carries
        -8.5 MPa at its casting with no load applied to it: the stage-2 state then cannot balance the stage-1 demand."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
def Y(eps0, N3, M3):
    return f"""
code: ec2
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
  ctop: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
section:
  shape: rect
  params: {{B: 300, H: 500}}
  bulk_material: conc
  mesh_size: 10
  mesh_method: grid
  material_zones:
    - shape: custom
      params: {{exterior: [[0, 400], [300, 400], [300, 500], [0, 500]]}}
      material: ctop
      name: topping
demands:
  - {{name: G1, N_kN: -1020.0, Mx_kNm: 51.0, My_kNm: 0.0}}
  - {{name: Q, N_kN: {N3}, Mx_kNm: {M3}, My_kNm: 0.0}}
combinations:
  - name: S
    stages:
      - name: base_alone
        components: [{{ref: G1, factor: 1.0}}]
      - name: cast
        components: []
        section_ops: {{activate_bulk: {{topping: {{eps0: {eps0}, chi_x: 0.0, chi_y: 0.0}}}}}}
      - name: loaded
        components: [{{ref: Q, factor: 1.0}}]
output: {{domain_resolution: {{n_points: 50, n_angles: 36, n_angles_mx_my: 144}}, generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}}
"""
def show(lab, y):
    out, js, names, d = gs.run_cli(y, extra=EXTRA)
    c = js.get("combination_summary.json")
    if not isinstance(c, dict):
        print(f"{lab}: no combination summary. tail: {out[-400:]}"); return
    r = c["combinations"][0]
    print(f"{lab}: {({k: v for k, v in r.items() if k not in ('stages', 'resultant', 'name', 'type')})}")
    for st in r["stages"]:
        print("     ", st["name"], "cum N", st["cumulative"]["N_kN"], "| " + " ".join(f"{k}={st[k]}" for k in st if k not in ("name", "increment", "cumulative", "base", "domain_hash")))
EXTRA = ()
if __name__ == "__main__":
    e = -2e-3 * (1 - np.sqrt(0.5))
    for N3 in (-1300.0, -1480.0, -1530.0):
        show(f"datum = base plane, final N = {-1020 + N3:.0f} kN", Y(e, N3, 0.0))
    show("datum zero, +10 kN", Y(0.0, -10.0, 0.0))
    print("hand: N_max of the staged section ~ 2506 kN (uniform plane); 2550 kN if cast together")
