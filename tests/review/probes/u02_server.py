"""HTTP server (FastAPI app behind `gensec-gui`): parity with the API, error handling, edge inputs."""
import sys, os, warnings, json, math
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, u01_api_parity as U
from fastapi.testclient import TestClient
from gensec.server import create_app
app = create_app(); c = TestClient(app, raise_server_exceptions=False)
print("routes:", sorted({r.path for r in app.routes}))
r = c.get("/api/health"); print("health:", r.status_code, r.text[:200])
paths = {r.path for r in app.routes}
P = lambda name: next(p for p in paths if name in p)
r = c.post(P("analyze"), json={"yaml_text": U.y}); j = r.json()
print("analyze:", r.status_code, [(v["name"], v["status"]) for v in j.get("verification", [])])
for lab, body in (("empty text", {"yaml_text": ""}), ("not yaml", {"yaml_text": "::: {"}), ("yaml list", {"yaml_text": "- a\n- b\n"}), ("missing field", {}),
                  ("unknown shape", {"yaml_text": U.y.replace("B: 300.0", "B: -300.0")})):
    r = c.post(P("analyze"), json=body); print(f"analyze [{lab}]: HTTP {r.status_code} {r.text[:160]!r}")
vp = P("verify")
for lab, body in (("inside", dict(N_kN=-500, Mx_kNm=80, My_kNm=10)), ("squash x3", dict(N_kN=-8500, Mx_kNm=0, My_kNm=0)), ("NaN moment", dict(N_kN=-500, Mx_kNm="NaN", My_kNm=0)),
                  ("inf", dict(N_kN="Infinity", Mx_kNm=0, My_kNm=0)), ("1e300", dict(N_kN=-500, Mx_kNm=1e300, My_kNm=0))):
    r = c.post(vp, content=json.dumps(dict(yaml_text=U.y, **body)), headers={"content-type": "application/json"})
    print(f"verify_point [{lab}]: HTTP {r.status_code} {r.text[:200]!r}")
cp = P("contour")
for N in (-500, -8500, 5000):
    r = c.post(cp, json={"yaml_text": U.y, "N_kN": N, "n_angles": 72, "Mx_kNm": 0.0, "My_kNm": 0.0}); j = r.json() if r.status_code == 200 else {}
    mx = j.get("Mx_kNm") or j.get("mx_kNm") or []
    print(f"contour N = {N}: HTTP {r.status_code}, keys {list(j.keys())[:8]}, n points {len(mx)}, " + (f"max |Mx| {max(abs(v) for v in mx if v is not None):.1f} kNm" if mx and any(v is not None for v in mx) else r.text[:160]))
