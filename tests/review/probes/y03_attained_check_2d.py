"""The attained-moment check on a 2-D domain (n_fibers_x: 1), strand-only slab.
Reviewer's largest sagging moment at N = +763.8 kN: 99.765 kNm (RectRC, n_scan 2500 and 12000 agree).
Demands at 97.3, 98.1, 99.4 kNm are attainable (states exist); 100.3 kNm is not."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, yaml
from ref_rc import Conc, Steel, RectRC
SRC = "examples/example_strand_only_slab.yaml"
def run(Ms, N=763.8, nx=1, n_points="200"):
    d = yaml.safe_load(open(SRC)); d["demands"] = [{"name": f"T{k}", "N_kN": N, "Mx_kNm": -float(m), "My_kNm": 0.0} for k, m in enumerate(Ms)]
    for k in ("combinations", "envelopes", "construction_history"): d.pop(k, None)
    d["section"]["n_fibers_x"] = nx
    d.setdefault("output", {}).update({"generate_mx_my": False, "generate_3d_surface": False, "generate_moment_curvature": False})
    out, js, names, dd = gs.run_cli(yaml.safe_dump(d), extra=("--n-points", n_points))
    ds = js.get("demand_summary.json"); L = ds if isinstance(ds, list) else (ds or {}).get("demands", [])
    return L, out
def reference(N=763.8e3):
    tend = Steel(1600 / 1.15, Es=195000.0, eps_ud=0.9 * 0.035, k=1860 / 1600, eps_uk=0.035, compression=False)
    ref = RectRC(1200.0, 200.0, Conc(30.0), [(40.0, 700.0, tend, 0.006)])
    return max(ref.m_rd(N, n_scan=n)[0] for n in (2500, 12000)) / 1e6
if __name__ == "__main__":
    mr = reference(); print(f"reference M_Rd at N = +763.8 kN: {mr:.3f} kNm")
    for npts in ("200", "60"):
        L, out = run((97.3, 98.1, 99.4, 100.3), n_points=npts)
        print(f"n_points {npts}: 3-D surface generated: {'3D resistance surface' in out}")
        for r in L: print(f"   M = {-r['Mx_kNm']:.1f} kNm ({-r['Mx_kNm']/mr:.3f} of M_Rd):", {k: (r[k] if k != 'convexity_verdict' else r[k][:150]) for k in r if k in ("inside", "verified", "eta_norm_beta", "convexity_verdict")})
