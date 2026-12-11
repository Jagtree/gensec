"""Every utilisation metric switched on (eta_norm_ray, eta_2D, eta_path_norm_ray, eta_path_norm_beta, eta_path_2D)
for demands, plain and staged combinations and envelopes, against the reviewer's biaxial integration.
Section of v16.  Reference: RectRCBiax contour at N (hull of the reviewer's cloud).  For a base point b inside and a
target p, t* = exit fraction of the ray b -> p on the contour; the exact utilisation of the increment is 1/t*.
With b = origin of the (Mx, My) plane this is the 2-D ray ratio; a ray is a line in any affinely scaled space, so every
'ray' metric (2-D, normalised, path) must return 1/t* when the axial force does not change along the ray.
  D_a  = (-800, -250,   0)               S1 = (-800, -100, 0) then (0, -150,   0)
  D_b  = (-800, -150, +40)               S2 = (-800, -100, 0) then (0,  -50, +60)
  S3 = (-800, -100, 0) then (-400, -100, 0): the axial force changes -> 3-D exit by bisection on reference contours at N(t)."""
import sys, os, warnings, json
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
from scipy.spatial import ConvexHull
from ref_rc import RectRCBiax, Conc, Steel
BARS = [(50, 50), (117, 50), (183, 50), (250, 50), (50, 450), (250, 450)]
REF = RectRCBiax(300, 500, Conc(17.0), [(x, y, 314.159, Steel(500 / 1.15, eps_ud=0.01)) for x, y in BARS], nx=60, ny=100)
_cache = {}
def hull_at(N):
    k = round(N, 1)
    if k not in _cache:
        c = np.asarray(REF.contour(N, n_theta=48, n_k=120), float); c = c[np.all(np.isfinite(c), axis=1)]; h = ConvexHull(c); _cache[k] = h.equations
    return _cache[k]
def exit_t(eq, b, p):
    d = np.asarray(p, float) - np.asarray(b, float); A = eq[:, :2]; c = eq[:, 2]
    den = A @ d; num = -(A @ np.asarray(b, float) + c)
    return float(np.min(np.where(den > 1e-12, num / den, np.inf)))
def ref_2d(N, b, p): return 1.0 / exit_t(hull_at(N * 1e3), np.array(b) * 1e6, np.array(p) * 1e6)
def ref_3d(b, p):
    b = np.array(b, float); p = np.array(p, float)
    def inside(t):
        q = b + t * (p - b); eq = hull_at(q[0] * 1e3); return np.all(eq[:, :2] @ (q[1:] * 1e6) + eq[:, 2] <= 0)
    lo, hi = 0.0, 4.0
    for _ in range(18):
        mid = 0.5 * (lo + hi); lo, hi = (mid, hi) if inside(mid) else (lo, mid)
    return 1.0 / (0.5 * (lo + hi))
Y = V.Y.replace("  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}\n  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}",
  "  - {name: D_a, N_kN: -800.0, Mx_kNm: -250.0, My_kNm: 0.0}\n  - {name: D_b, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}\n  - {name: G, N_kN: -800.0, Mx_kNm: -100.0, My_kNm: 0.0}\n"
  "  - {name: E1, N_kN: 0.0, Mx_kNm: -150.0, My_kNm: 0.0}\n  - {name: E2, N_kN: 0.0, Mx_kNm: -50.0, My_kNm: 60.0}\n  - {name: E3, N_kN: -400.0, Mx_kNm: -100.0, My_kNm: 0.0}")
Y = Y[:Y.index("output:")] + """combinations:
  - name: S1
    stages:
      - {name: g, components: [{ref: G, factor: 1.0}]}
      - {name: e, components: [{ref: E1, factor: 1.0}]}
  - name: S2
    stages:
      - {name: g, components: [{ref: G, factor: 1.0}]}
      - {name: e, components: [{ref: E2, factor: 1.0}]}
  - name: S3
    stages:
      - {name: g, components: [{ref: G, factor: 1.0}]}
      - {name: e, components: [{ref: E3, factor: 1.0}]}
  - name: C1
    components: [{ref: G, factor: 1.0}, {ref: E2, factor: 1.0}]
envelopes:
  - name: EV
    members:
      - {ref: D_a}
      - {ref: S2}
      - {N_kN: -800, Mx_kNm: -150, My_kNm: 40}
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
  generate_mx_my: false
  generate_3d_surface: false
  generate_moment_curvature: false
  eta_norm_ray: true
  eta_2D: true
  eta_path_norm_ray: true
  eta_path_norm_beta: true
  eta_path_2D: true
"""
def run(extra=("--n-points", "80")):
    return gs.run_cli(Y, extra=extra)
if __name__ == "__main__":
    out, js, names, d = run()
    if "Done." not in out: print(out[-1500:])
    ds = js["demand_summary.json"]; L = ds if isinstance(ds, list) else ds.get("demands", [])
    R = {"D_a": ref_2d(-800, (0, 0), (-250, 0)), "D_b": ref_2d(-800, (0, 0), (-150, 40))}
    for r in L:
        if r["name"] in R: print(f"demand {r['name']}: reference 2-D ray {R[r['name']]:.4f} | GenSec", {k: r[k] for k in r if k.startswith("eta") or k in ("inside", "verified")})
    refs = {"S1": ref_2d(-800, (-100, 0), (-250, 0)), "S2": ref_2d(-800, (-100, 0), (-150, 60)), "S3": ref_3d((-800, -100, 0), (-1200, -200, 0))}
    refs2 = {"S1": ref_2d(-800, (0, 0), (-250, 0)), "S2": ref_2d(-800, (0, 0), (-150, 60)), "S3": ref_2d(-1200, (0, 0), (-200, 0)), "C1": ref_2d(-800, (0, 0), (-150, 60))}
    for c in js["combination_summary.json"]["combinations"]:
        print(f"combination {c['name']}: reference path ratio {refs.get(c['name'], float('nan')):.4f}, 2-D ray of the end point {refs2[c['name']]:.4f} | GenSec", {k: c[k] for k in c if k.startswith("eta") or k in ("inside", "verified")})
        for s in c.get("stages", []): print("      stage", s["name"], {k: s[k] for k in s if k.startswith("eta") or k in ("warning",)})
    e = js.get("envelope_summary.json"); 
    for x in (e.get("envelopes", e) if isinstance(e, dict) else e or []):
        print("envelope", {k: x[k] for k in x if k != "members"}); 
        for m in x["members"]: print("      member", {k: m[k] for k in m if k.startswith("eta") or k in ("name", "N_kN", "Mx_kNm", "My_kNm")})
