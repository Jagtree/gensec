"""Many demands (the truncated summaries, top-k fibre details, ranked heat map) — section of v16.
300 demands at N = -800 kN, My = 0, Mx = -f*314 kNm with f spread over 0.10 .. 0.95, plus three failing ones
(f = 1.05, 1.20, 1.50) placed in the middle of the list.  Hand: exactly 3 fail.
Checks: every demand is in demand_summary.json/csv; statistics n_total / n_fail = 303 / 3; the printed table shows the
failing ones first and says how many of the remaining fail; the governing eta is that of f = 1.50."""
import sys, os, warnings, csv
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
def Y(extra_out=""):
    fs = list(np.round(np.linspace(0.10, 0.95, 300), 4)); fs[150:150] = [1.05, 1.20, 1.50]
    dem = "".join(f"  - {{name: D{k:03d}, N_kN: -800.0, Mx_kNm: {-f * 314.0:.3f}, My_kNm: 0.0}}\n" for k, f in enumerate(fs))
    y = V.Y; a = y.index("demands:"); b = y.index("output:")
    y = y[:a] + "demands:\n" + dem + "output:\n  domain_resolution: {n_points: 50, n_angles: 36, n_angles_mx_my: 144}\n  generate_mx_my: false\n  generate_3d_surface: false\n  generate_moment_curvature: false\n" + extra_out
    return y, fs
def run(extra_out=""):
    y, fs = Y(extra_out); out, js, names, d = gs.run_cli(y, extra=("--n-points", "60"))
    return out, js, names, d, fs
if __name__ == "__main__":
    out, js, names, d, fs = run()
    ds = js["demand_summary.json"]; L = ds if isinstance(ds, list) else ds.get("demands", [])
    st = js["verification_statistics.json"]
    fails = [r["name"] for r in L if not r["verified"]]
    print(f"rows in demand_summary.json: {len(L)} (declared {len(fs)}) | not verified: {fails} | statistics: {({k: st[k] for k in st if k in ('n_demands', 'n_total', 'n_fail', 'n_pass', 'n_failed', 'n_verified', 'all_verified', 'eta_max', 'governing')})}")
    with open(os.path.join(d, "out", "demand_summary.csv")) as f: rows = list(csv.reader(f))
    print(f"rows in demand_summary.csv: {len(rows) - 1}")
    tab = [l for l in out.splitlines() if l.strip().startswith("D") and ("FAIL" in l or "OK" in l or "ok" in l.lower())][:6]
    print("first printed rows:", [l.strip()[:70] for l in tab[:4]])
    print("truncation line:", [l.strip() for l in out.splitlines() if "more" in l and "..." in l][:2])
    print("fibre files:", sorted(n for n in names if n.startswith("fibers_"))[:12], "| state figures:", len([n for n in names if n.startswith('state_')]))
    print("statistics keys:", list(st.keys()))
