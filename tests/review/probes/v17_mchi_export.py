"""Exported moment-curvature curves (mx_chi_N*.csv of v16) — shape check.
Physics: at fixed N the M-chi curve is odd-like: M has the sign of chi up to the peak; |M| at the last admissible
curvature equals the ultimate moment at that N (Mx-My contour at My = 0: N = 0: -222.5/+..., N = +200: -184.1, N = -800: -314.0)."""
import sys, os, warnings, csv
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
out, js, names, d = gs.run_cli(V.Y, extra=("--n-points", "60"))
for fn in ("mx_chi_N0.json", "mx_chi_N200.json", "mx_chi_Nm800.json", "my_chi_Nm800.json"):
    j = js[fn]; print(fn, "keys:", [k for k in j.keys()])
    chi = np.array(j["chi_km"], float); M = np.array([np.nan if v is None else v for v in j["M_kNm"]], float)
    idx = [0, 1, 2, 10, 40, 80, 95, 98, 99, 100, 103, 120, 160, 190, 196, 197, 198]
    print("   " + " ".join(f"({chi[i]:.2f},{M[i]:.1f})" for i in idx if i < len(chi)))
    print(f"   M range [{np.nanmin(M):.2f}, {np.nanmax(M):.2f}] | NaN count {np.isnan(M).sum()} | other keys:", {k: v for k, v in j.items() if not isinstance(v, list)})
