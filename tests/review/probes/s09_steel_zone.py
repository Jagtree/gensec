"""Mixed section: a structural-steel plate as a material zone of a concrete block, by hand.
Concrete 300 x 220 (fcd = 17 MPa, parabola-rectangle, no tension); steel plate 150 x 10 at the bottom
(y 0..10, centred), fy = 355 MPa (gamma = 1.0), Es = 210000, eps_su = 5 %.
N = 0, sagging: T = 355*1500 = 532.5 kN; x = T/(0.8095*17*300) = 129.0 mm (< 220);
plate strain = 3.5*(215-129)/129 = 2.33 permil > 355/210000 = 1.69 permil -> yields
M_Rd = 532.5e3 * (215 - 0.416*129.0) = 85.9 kNm."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  plate: {type: steel, fyk: 355.0, gamma_s: 1.0, Es: 210000.0, k_hardening: 1.0, eps_su: 0.05, eps_uk: 0.05, works_in_compression: true}
section:
  shape: rect
  params: {B: 300, H: 220}
  bulk_material: conc
  mesh_size: 2.5
  material_zones:
    - shape: custom
      name: plate
      material: plate
      params:
        exterior: [[75, 0], [225, 0], [225, 10], [75, 10]]
  mesh_method: grid
demands:
  - {name: D, N_kN: 0.0, Mx_kNm: -80.0, My_kNm: 0.0}
"""
if __name__ == "__main__":
    try:
        res, ctx = gs.verify(Y, n_points=200)
        nmg = ctx["nm_gen"]
        a = [nmg.attained_moment(0.0, direction='x', side=s) for s in (-1, 1)]
        a = [x[0] if isinstance(x, (tuple, list)) else x for x in a]
        print(f"attained moment at N = 0: {a[0]/1e6:.2f} / {a[1]/1e6:.2f} kNm | hand 85.9 kNm (sagging)")
        N = np.asarray(ctx["nm"]["N"]); M = np.asarray(ctx["nm"]["M"])
        print(f"domain: N range [{N.min()/1e3:.1f}, {N.max()/1e3:.1f}] kN | hand: tension +532.5 kN, compression -(17*(66000-1500) + 355*1500) = {-(17*64500+532500)/1e3:.1f} kN")
        print("demand D (N=0, M=-80):", {k: v for k, v in res["D"].items() if k in ("verified", "eta_3D", "eta_2D", "eta")})
    except Exception as e:
        print("error:", type(e).__name__, str(e)[:500])
