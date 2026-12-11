"""Compression pivot declared under `code: custom`, by statics.
300x500, fcd = 17 MPa (eps_c2 = -2, eps_cu2 = -3.5 permil), 8 phi 20 symmetric (As = 2513.3 mm2), fyd = 500/1.15 = 434.8, Es = 200000.
Pure compression (the largest |N| of the domain):
  with the pivot (EN 1992-1-1 Fig. 6.1, point C): uniform strain limited to -2 permil -> steel at 400 MPa
        N = 17*(150000 - 2513.3) + 400*2513.3 = 3512.6 kN
  without a pivot: uniform -3.5 permil admissible -> steel at 434.8 MPa
        N = 17*(150000 - 2513.3) + 434.8*2513.3 = 3600.0 kN
  under `code: ec2` the pivot is the code's: 3512.6 kN."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
def Y(code, pivot):
    return f"""
code: {code}
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0{pivot}}}
  steel: {{type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}}
section:
  B: 300
  H: 500
  bulk_material: conc
  n_fibers_y: 100
  rebars:
    - {{name: A1, x: 50,  y: 50, diameter: 20, material: steel, embedded: true}}
    - {{name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}}
    - {{name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}}
    - {{name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}}
    - {{name: B1, x: 50,  y: 450, diameter: 20, material: steel, embedded: true}}
    - {{name: B2, x: 117, y: 450, diameter: 20, material: steel, embedded: true}}
    - {{name: B3, x: 183, y: 450, diameter: 20, material: steel, embedded: true}}
    - {{name: B4, x: 250, y: 450, diameter: 20, material: steel, embedded: true}}
demands:
  - {{name: D, N_kN: -100.0, Mx_kNm: 0.0, My_kNm: 0.0}}
"""
for lab, code, pv in (("ec2", "ec2", ""), ("custom, no pivot key", "custom", ""), ("custom, pivot none", "custom", ", compression_pivot: none"),
                      ("custom, pivot {eps_c: -0.002, eps_cu: -0.0035}", "custom", ", compression_pivot: {eps_c: -0.002, eps_cu: -0.0035}"),
                      ("ec2 + pivot key", "ec2", ", compression_pivot: none")):
    try:
        res, ctx = gs.verify(Y(code, pv), n_points=200)
        N = np.asarray(ctx["nm"]["N"], float)
        print(f"{lab:48s}: N_min = {N.min()/1e3:9.1f} kN")
    except Exception as e:
        print(f"{lab:48s}: refused: {str(e)[:150]}")
print("hand: with pivot 3512.6 kN ; without 3600.0 kN")
