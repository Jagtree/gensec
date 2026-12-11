"""Fibre mesh of every primitive: sum of fibre areas and first/second moments against the polygon
(closed forms verified in s01), for both meshing methods."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.geometry.properties import compute_section_properties
SH = {"circle": "{D: 400, segments_per_quadrant: 16}", "annulus": "{D_ext: 400, D_int: 300, segments_per_quadrant: 16}", "tee": "{bf: 600, hf: 100, bw: 200, hw: 400}",
      "inv_tee": "{bf: 600, hf: 100, bw: 200, hw: 400}", "h": "{bf: 400, hf_top: 60, hf_bot: 80, bw: 100, hw: 360}", "box": "{B: 400, H: 600, tw: 50, tf_top: 80}",
      "single_tee": "{b_top: 1200, h_top: 80, bw: 200, hw: 420}", "double_tee": "{b_top: 2400, h_top: 60, bw: 150, hw: 440, stem_spacing: 1200}"}
for shape, params in SH.items():
    for method in ("grid", "triangle"):
        y = f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
section:
  shape: {shape}
  params: {params}
  bulk_material: conc
  mesh_size: 10
  mesh_method: {method}
demands:
  - {{name: D, N_kN: -10.0, Mx_kNm: 0.0, My_kNm: 0.0}}
"""
        try:
            sec = gs.load(y)["section"]
            p = compute_section_properties(sec.polygon)
            x = np.asarray(sec.x_fibers, float); yy = np.asarray(sec.y_fibers, float); dA = np.asarray(sec.A_fibers, float)
            A = dA.sum(); xg = (dA * x).sum() / A; yg = (dA * yy).sum() / A
            Ix = (dA * (yy - yg) ** 2).sum(); Iy = (dA * (x - xg) ** 2).sum()
            print(f"{shape:11s} {method:8s} n={len(dA):5d} A ratio {A/p.area:.6f}  dxg {xg-p.xg:+.3f} dyg {yg-p.yg:+.3f} mm  Ix ratio {Ix/p.Ix:.5f}  Iy ratio {Iy/p.Iy:.5f}  min dA {dA.min():.2f}")
        except Exception as e:
            print(f"{shape:11s} {method:8s} error: {type(e).__name__}: {str(e)[:160]}")
