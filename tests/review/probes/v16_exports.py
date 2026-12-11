"""Every numeric file `gensec run` writes, checked against the reviewer's own arithmetic.
Section 300x500, fcd = 17 MPa, 4 phi 20 bottom (y = 50) + 2 phi 20 top (y = 450), fyd = 434.78, k = 1, eps_su = 0.01.
(1) fibers_<demand>.csv : NOTE the file has two blocks (bulk, then bars); this probe sums the bulk block only — see w05.
    sum(sigma*A) over concrete + bars must equal the demand N, sum(sigma*A*(y - 250)) the demand Mx,
    sum(sigma*A*(x - 150)) (sign per the sign convention) the demand My.
(2) n_mx_domain.csv / .json : same points; units (kN, kNm); N extremes = statics:
       N_min = -(17*(150000 - 1884.96) + 434.78*1884.96) = -3337.6 kN ; N_max = 434.78*1884.96 = +819.5 kN
(3) mx_my / moment_curvature / 3d surface files: units and consistency with the domain files.
(4) demand_summary.csv vs .json vs verification_summary.json: same numbers."""
import sys, os, warnings, csv, json
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
Y = """
code: ec2
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
section:
  B: 300
  H: 500
  bulk_material: conc
  n_fibers_y: 100
  n_fibers_x: 60
  rebars:
    - {name: A1, x: 50,  y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: B1, x: 50,  y: 450, diameter: 20, material: steel, embedded: true}
    - {name: B2, x: 250, y: 450, diameter: 20, material: steel, embedded: true}
demands:
  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}
  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
  generate_mx_my: true
  generate_3d_surface: true
  generate_moment_curvature: true
"""
def rows(p):
    with open(p) as f:
        r = list(csv.reader(f))
    return r
if __name__ == "__main__":
    out, js, names, d = gs.run_cli(Y, extra=("--n-points", "60"))
    od = os.path.join(d, "out"); print("files:", [n for n in names if not n.endswith(".png")])
    if "Done." not in out: print(out[-1500:])
    for dem, (N, Mx, My) in {"D1": (-800.0, -150.0, 40.0), "D2": (200.0, -60.0, 0.0)}.items():
        p = os.path.join(od, f"fibers_{dem}.csv")
        if not os.path.exists(p): print(dem, "no fibers csv"); continue
        r = rows(p); hdr = next(x for x in r if any("sigma" in c.lower() for c in x)); i0 = r.index(hdr)
        print(f"{dem}: header {hdr}")
        col = {c.strip(): k for k, c in enumerate(hdr)}
        data = [x for x in r[i0 + 1:] if len(x) == len(hdr)]
        def colf(key):
            k = next(v for c, v in col.items() if key(c.lower()))
            return np.array([float(x[k]) if x[k] not in ("", "nan") else np.nan for x in data])
        x = colf(lambda c: c.startswith("x")); y = colf(lambda c: c.startswith("y")); A = colf(lambda c: c.startswith("da") or "area" in c); s = colf(lambda c: "sigma" in c)
        F = s * A
        print(f"   rows {len(data)} | sum A = {A.sum():.1f} mm2 (concrete 150000 + bars 1884.96 = 151884.96; net of holes 150000) | sum F = {F.sum()/1e3:.2f} kN (demand {N}) | "
              f"sum F(y-250) = {(F*(y-250)).sum()/1e6:.2f} kNm (demand {Mx}) | sum F(x-150) = {(F*(x-150)).sum()/1e6:.2f} kNm (demand My {My})")
    for fn in ("n_mx_domain.csv", "n_my_domain.csv"):
        r = rows(os.path.join(od, fn)); print(fn, "header:", r[0], "| rows", len(r) - 1)
        a = np.array([[float(v) for v in x] for x in r[1:] if len(x) == len(r[0])])
        print("   col min:", np.round(a.min(0), 2), "max:", np.round(a.max(0), 2), "| statics N in [-3337.6, +819.5] kN")
    j = js["n_mx_domain.json"]; print("n_mx_domain.json keys:", list(j.keys()) if isinstance(j, dict) else type(j))
    for fn in names:
        if fn.endswith(".csv") and fn not in ("n_mx_domain.csv", "n_my_domain.csv") and not fn.startswith("fibers_"):
            r = rows(os.path.join(od, fn)); print(fn, "| header:", r[0][:14], "| rows", len(r) - 1); print("     first:", r[1][:14]);
    for fn in names:
        if fn.endswith(".json") and not fn.startswith("n_mx"):
            v = js[fn]; s = json.dumps(v); print(fn, "|", s[:420])
