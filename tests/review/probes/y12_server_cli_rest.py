"""Server end points and CLI branches never executed before.
(1) HTTP (FastAPI TestClient): /api/inspect on the L-section (A = 90000, Z_x = 9.75e6 by hand), /api/plot/{kind},
    status codes for a malformed document (expected 400, not 500), /api/contour and /api/verify-point errors.
(2) CLI: n_levels_mode explicit / auto (which axial forces the Mx-My contours are produced at), `gensec <file.yaml>`
    without the sub-command, `gensec plot` on a missing file, `gensec analyze --eta` (eta of a demand at 0.796 of M_Rd).
(3) api.analyze on a staged combination with section operations (casting case of v13): same verdict and resultant as the CLI."""
import sys, os, warnings, subprocess, tempfile, json
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V, w06_section_report_polydraw as W6, v13_activate_bulk as V13
from gensec import api
ENV = dict(os.environ, PYTHONPATH=os.path.abspath("src"), MPLBACKEND="Agg")
SMALL = V.Y.replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
def http():
    from fastapi.testclient import TestClient
    from gensec.server import create_app
    c = TestClient(create_app()); out = []
    r = c.post("/api/inspect", json={"yaml_text": W6.Y}); p = r.json().get("properties") or {}
    out.append(("inspect L-section", r.status_code, {k: p.get(k) for k in ("area", "Z_x", "Z_y")}))
    r = c.post("/api/inspect", json={"yaml_text": "section: [not, a, mapping"}); out.append(("inspect malformed YAML", r.status_code, str(r.json())[:110]))
    r = c.post("/api/inspect", json={"yaml_text": W6.Y.replace("bulk_material: conc", "bulk_material: nope")}); out.append(("inspect unknown material", r.status_code, str(r.json())[:110]))
    r = c.post("/api/analyze", json={"yaml_text": W6.Y.replace("bulk_material: conc", "bulk_material: nope")}); out.append(("analyze unknown material", r.status_code, str(r.json())[:110]))
    for kind, opt in (("section", {}), ("nm", {}), ("mxmy", {"N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}), ("mchi", {"N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}), ("polar", {"N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}), ("surface", {}), ("bogus", {})):
        r = c.post(f"/api/plot/{kind}", json={"yaml_text": SMALL, "options": opt}); out.append((f"plot {kind}", r.status_code, (r.json().get("mime") if r.status_code == 200 else str(r.json())[:110])))
    r = c.post("/api/contour", json={"yaml_text": SMALL, "N_kN": -9000.0, "Mx_kNm": 0.0, "My_kNm": 0.0}); out.append(("contour at N outside the domain", r.status_code, str(r.json())[:140]))
    r = c.post("/api/verify-point", json={"yaml_text": SMALL, "N_kN": -800.0, "Mx_kNm": float("nan"), "My_kNm": 0.0}) if False else c.post("/api/verify-point", content=json.dumps({"yaml_text": SMALL, "N_kN": -800.0, "Mx_kNm": 1e400, "My_kNm": 0.0}).replace("Infinity", "1e400"), headers={"content-type": "application/json"})
    out.append(("verify-point Mx = 1e400", r.status_code, str(r.json())[:140]))
    r = c.post("/api/contour", json={"yaml_text": SMALL, "N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}); j = r.json(); out.append(("contour at -800", r.status_code, {k: (len(v) if isinstance(v, list) else v) for k, v in j.items()} if r.status_code == 200 else str(j)[:100]))
    r = c.post("/api/plot/surface", json={"yaml_text": SMALL}); out.append(("plot surface after a contour call", r.status_code, r.json().get("mime") if r.status_code == 200 else str(r.json())[:110]))
    return out
def cli(args, cwd):
    p = subprocess.run([sys.executable, "-m", "gensec", *args], cwd=cwd, env=ENV, capture_output=True, text=True)
    return p.returncode, p.stdout + p.stderr
if __name__ == "__main__":
    for row in http(): print("(1)", row)
    d = tempfile.mkdtemp(prefix="gscli_")
    for lab, extra in (("explicit [-1500, -300]", "  n_levels_mode: explicit\n  n_levels_values: [-1500.0, -300.0]\n"), ("auto, 3 values", "  n_levels_mode: auto\n  n_levels_count: 3\n"), ("default (demands)", "")):
        y = SMALL.replace("output:\n", "output:\n" + extra); p = os.path.join(d, "in.yaml"); open(p, "w").write(y); od = os.path.join(d, "o_" + lab[:4])
        rc, o = cli(["run", p, "--output-dir", od, "--n-points", "30"], d)
        print(f"(2) n_levels {lab}: rc {rc}; contour files {sorted(f for f in os.listdir(od) if f.startswith('mx_my') and f.endswith('.csv'))} | domain N range line: {[l.strip() for l in o.splitlines() if l.strip().startswith('N:')][:1]}")
    rc, o = cli([p, "--output-dir", os.path.join(d, "short"), "--n-points", "30"], d); print(f"(2) `gensec file.yaml` (no sub-command): rc {rc}; Done: {'Done.' in o}")
    rc, o = cli(["plot", os.path.join(d, "missing.json")], d); print(f"(2) plot missing file: rc {rc}; {o.strip().splitlines()[-1][:100]}")
    y = SMALL.replace("  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}", "  - {name: D1, N_kN: -800.0, Mx_kNm: -250.0, My_kNm: 0.0}"); open(p, "w").write(y)
    rc, o = cli(["analyze", p, "--eta", "--output-dir", os.path.join(d, "an")], d)
    print("(2) analyze --eta:", [l.strip()[:110] for l in o.splitlines() if "η" in l or "eta" in l.lower()][:5], "| hand for D1: 250/314.0 = 0.796")
    e = 2e-3 * (1 - np.sqrt(0.5)); y3 = V13.Y(e, -1300.0, 0.0)
    a = api.analyze(yaml_text=y3); rows = [r.model_dump() for r in a.verification]
    print("(3) api rows:", [{k: v for k, v in r.items() if v is not None} for r in rows if r.get("kind") != "demand"])
    out, js, names, dd = gs.run_cli(y3, extra=("--n-points", "60")); c = js["combination_summary.json"]["combinations"][0]
    print("    CLI:", {k: c[k] for k in ("name", "verified", "eta_governing", "resultant")})
