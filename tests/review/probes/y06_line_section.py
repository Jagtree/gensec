"""Section with a single column of fibres (10 x 500 mm strip, mesh 10 mm, bars on the axis x = 5): the run is uniaxial
(2-D domain) and the solver takes its one-dimensional path.
Reference (reviewer's strip integration RectRC, fcd = 17, 2 bars of 100 mm2 at y = 50 and y = 450, fyd = 434.78, eps_ud = 10 permil):
   M_Rd at N = -40 kN.  Demands:  A = (-40 kN, -0.80*M_Rd, My = 0) inside ; B = (-40 kN, -1.05*M_Rd, 0) outside ;
   C = (-40 kN, -0.50*M_Rd, My = +5 kNm): the strip has no resistance about y worth 5 kNm (b = 10 mm: at most
   ~ 17*500*10*2.5 mm = 0.2 kNm) -> outside.
Also: the state of demand A must integrate to the demand (1-D solver)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver
def Y(dem):
    y = V.Y.replace("  B: 300\n  H: 500\n", "  B: 10\n  H: 500\n").replace("  n_fibers_y: 100\n  n_fibers_x: 60\n", "  n_fibers_y: 100\n")
    a = y.index("  rebars:"); b = y.index("demands:")
    y = y[:a] + "  rebars:\n    - {name: A1, x: 5, y: 50, As: 100.0, material: steel, embedded: true}\n    - {name: B1, x: 5, y: 450, As: 100.0, material: steel, embedded: true}\n" + y[b:]
    a = y.index("demands:"); b = y.index("output:")
    y = y[:a] + "demands:\n" + "".join(f"  - {{name: {n}, N_kN: {N}, Mx_kNm: {mx}, My_kNm: {my}}}\n" for n, N, mx, my in dem) + y[b:]
    return y.replace("generate_mx_my: true", "generate_mx_my: false").replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
def reference():
    st = Steel(500 / 1.15, eps_ud=0.01)
    ref = RectRC(10.0, 500.0, Conc(17.0), [(50.0, 100.0, st, 0.0), (450.0, 100.0, st, 0.0)])
    return max(ref.m_rd(-40e3, n_scan=n)[0] for n in (2500, 8000)) / 1e6
def run(mr):
    dem = [("A", -40.0, round(-0.80 * mr, 4), 0.0), ("B", -40.0, round(-1.05 * mr, 4), 0.0), ("C", -40.0, round(-0.50 * mr, 4), 5.0)]
    out, js, names, d = gs.run_cli(Y(dem), extra=("--n-points", "120"))
    ds = js.get("demand_summary.json"); L = ds if isinstance(ds, list) else (ds or {}).get("demands", [])
    return L, out, names, dem
if __name__ == "__main__":
    mr = reference(); print(f"reference M_Rd (N = -40 kN) = {mr:.3f} kNm")
    L, out, names, dem = run(mr)
    print("3-D surface generated:", "3D resistance surface" in out, "| files:", [n for n in names if n.endswith(".csv")][:8])
    if not L: print(out[-600:])
    for r in L: print("   ", r["name"], {k: r[k] for k in r if k in ("N_kN", "Mx_kNm", "My_kNm", "inside", "verified", "eta_norm", "eta_norm_beta", "convexity_verdict")})
    sv = FiberSolver(gs.load(Y(dem))["section"]); s = sv.solve_equilibrium(-40e3, -0.8 * mr * 1e6, 0.0); r = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])
    print(f"1-D solver: uniaxial flag {sv._is_uniaxial() if callable(getattr(sv, '_is_uniaxial', None)) else getattr(sv, '_is_uniaxial', None)} | converged {s['converged']} | integrates to N {r[0]/1e3:.4f} kN, Mx {r[1]/1e6:.4f} kNm (demand -40, {-0.8*mr:.4f})")
    for dm in ((-40e3, -0.5 * mr * 1e6, 5e6), (-2000e3, 0.0, 0.0)):
        s = sv.solve_equilibrium(*dm); print(f"   solve {tuple(round(x/1e6, 3) for x in dm)} (MN, MNm): converged {s['converged']} reason {s.get('reason')} | {str(s.get('refusal'))[:140]}")
