"""Per-demand state export (`state_plots.export_demand_state_plots`) for demands inside, just outside and far outside.
Section of v16; at N = -800 kN, My = 0 the ultimate moment is -314.0 kNm (contour, checked in pass 2 against the reviewer's
integration).  D_in = -250, D_out = -330 (5 % beyond), D_far = -600 kNm.
For each: which files are written, under which heading, and the largest strains of the written state against the
declared limits (eps_cu2 = -3.5 permil, eps_su = +10 permil)."""
import sys, os, warnings, csv
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
y = V.Y.replace("  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}\n  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}",
                "  - {name: D_in, N_kN: -800.0, Mx_kNm: -250.0, My_kNm: 0.0}\n  - {name: D_out, N_kN: -800.0, Mx_kNm: -330.0, My_kNm: 0.0}\n  - {name: D_far, N_kN: -800.0, Mx_kNm: -600.0, My_kNm: 0.0}")
y = y.replace("generate_mx_my: true", "generate_mx_my: false").replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
def run():
    return gs.run_cli(y, extra=("--n-points", "60"))
def strains(path):
    L = open(path).read().splitlines(); i = L.index("# REBAR LAYERS")
    b = np.array([[float(v) for v in l.split(",")] for l in L[2:i] if l.strip()]); r = np.array([[float(v) for v in l.split(",")] for l in L[i + 2:] if l.strip()])
    return b[:, 2].min(), r[:, 3].max(), (b[:, 3] * b[:, 4]).sum() / 1e3 + r[:, 7].sum()
if __name__ == "__main__":
    out, js, names, d = run()
    for l in out.splitlines():
        if any(k in l for k in ("NO STATE", "no equilibrium", "HULL BOUNDARY", "State exports", "boundary", "D_in", "D_out", "D_far")) and "Exported" not in l: print("  stdout:", l.strip()[:230])
    for nm in ("D_in", "D_out", "D_far"):
        fs = [n for n in names if nm in n]; print(nm, "files:", fs)
        for f in fs:
            if f.endswith(".csv"):
                emin, esmax, N = strains(os.path.join(d, "out", f)); print(f"    {f}: min concrete strain {emin*1e3:.3f} permil, max bar strain {esmax*1e3:.3f} permil, sum of forces {N:.2f} kN")
    for r in js["demand_summary.json"] if isinstance(js["demand_summary.json"], list) else js["demand_summary.json"].get("demands", []):
        print("  summary:", {k: r[k] for k in r if k in ("name", "eta_norm", "eta_norm_beta", "eta_norm_ray", "inside", "verified")})
