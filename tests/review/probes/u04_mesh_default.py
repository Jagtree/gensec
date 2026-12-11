"""Generic-shape section declared without `mesh_size` / `mesh_method`: accepted or refused?
Effect of the mesh size on the result: M_Rd(N = -500 kN) of the plain tee (bf 600, hf 100, bw 200, hw 400)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
def y(extra):
    return f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
  steel: {{type: steel, fyk: 450.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}}
section:
  shape: tee
  params: {{bf: 600, hf: 100, bw: 200, hw: 400}}
  bulk_material: conc
  mesh_method: grid
{extra}  rebars:
    - {{name: A1, x: 250, y: 50, diameter: 25, material: steel, embedded: true}}
    - {{name: A2, x: 350, y: 50, diameter: 25, material: steel, embedded: true}}
demands:
  - {{name: D, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}}
"""
for lab, extra in (("no mesh keys", ""), ("mesh_size: 10", "  mesh_size: 10\n"), ("mesh_size: 50", "  mesh_size: 50\n"), ("mesh_size: 100", "  mesh_size: 100\n")):
    try:
        res, ctx = gs.verify(y(extra), n_points=100)
        sec = ctx["data"]["section"]
        a = ctx["nm_gen"].attained_moment(0.0, direction='x', side=-1); a = a[0] if isinstance(a, (tuple, list)) else a
        print(f"{lab:16s}: accepted, {len(np.asarray(sec.A_fibers))} fibres, attained sagging moment at N = 0: {abs(a)/1e6:.2f} kNm")
    except Exception as e:
        print(f"{lab:16s}: refused: {str(e)[:150]}")
print("hand: T = 981.7*391.3 = 384.2 kN, x = 384.2e3/(0.8095*17*600) = 46.5 mm (in the flange), M = 384.2e3*(450 - 0.416*46.5) = 165.4 kNm")
