"""`mesh_method: triangle`: the section reports n_fibers_x = -1, and the run decides 'biaxial' by n_fibers_x > 1.
Section 300x500 as a custom polygon, 6 bars of v16; demands:
   D_x  = (-800 kN, Mx = -250 kNm, My = 0)      inside  (M_Rd,x = 314 kNm)
   D_y  = (-800 kN, Mx = 0, My = +250 kNm)      OUTSIDE (the reviewer's contour gives M_Rd,y ~ 150 kNm at this N)
   D_xy = (-800 kN, Mx = -250, My = +100 kNm)   OUTSIDE (reviewer's contour)
The same input with mesh_method: grid is the control."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V, y01_all_metrics as Y1
def Y(method):
    y = V.Y.replace("  B: 300\n  H: 500\n", "  shape: custom\n  params: {exterior: [[0, 0], [300, 0], [300, 500], [0, 500]]}\n  mesh_size: 10\n  mesh_method: %s\n" % method)
    y = y.replace("  n_fibers_y: 100\n  n_fibers_x: 60\n", "")
    y = y.replace("  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}\n  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}",
                  "  - {name: D_x, N_kN: -800.0, Mx_kNm: -250.0, My_kNm: 0.0}\n  - {name: D_y, N_kN: -800.0, Mx_kNm: 0.0, My_kNm: 250.0}\n  - {name: D_xy, N_kN: -800.0, Mx_kNm: -250.0, My_kNm: 100.0}")
    return y.replace("generate_mx_my: true", "generate_mx_my: false").replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
def run(method):
    out, js, names, d = gs.run_cli(Y(method), extra=("--n-points", "60"))
    ds = js.get("demand_summary.json"); L = ds if isinstance(ds, list) else (ds or {}).get("demands", [])
    return L, out, names
if __name__ == "__main__":
    for nm, p in (("D_x", (-250, 0)), ("D_y", (0, 250)), ("D_xy", (-250, 100))): print(f"reference 2-D ray ratio {nm}: {Y1.ref_2d(-800, (0, 0), p):.3f}")
    for method in ("grid", "triangle"):
        L, out, names = run(method)
        print(f"mesh_method {method}: 3-D surface generated: {'3D resistance surface' in out}; N-My file: {'n_my_domain.csv' in names}" + ("" if L else " | " + out[-400:]))
        for r in L: print("    ", r["name"], {k: r[k] for k in r if k in ("inside", "verified", "eta_norm", "eta_norm_beta")})
