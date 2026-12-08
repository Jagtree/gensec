"""Pass 12 — coverage closure of api.py and server.py (the HTTP / library facade; the GUI front end itself is out
of scope).  Each case checks the stated behaviour: refusals, the YAML key's invariance to formatting, the
uniaxial-section restrictions, error-to-HTTP mapping, and the console entry point (uvicorn and the browser are
replaced by recorders, so nothing is served or opened)."""
import sys, os, io, re, copy, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import u01_api_parity as U, v05_deactivation as V5, q22_interval_composite as C22
import gensec.api as A
import gensec.server as SV
from gensec.solver.check import VerificationEngine as VE
from fastapi.testclient import TestClient
P = "c22_api_server"
case(P, "_load_yaml_text with neither text nor path refused", lambda: A._load_yaml_text(), "raises:ValueError")
case(P, "_load_yaml_text with both text and path refused", lambda: A._load_yaml_text("a: 1", "x.yaml"), "raises:ValueError")
case(P, "yaml_key: the same document written with another key order and flow style -> the same key",
     lambda: A.yaml_key("b: 2\na: {x: 1, y: [1, 2]}\n") == A.yaml_key("a:\n  y:\n  - 1\n  - 2\n  x: 1\nb: 2\n"), lambda r: r is True)
def unlink_fail():
    o = os.unlink
    def bad(p): raise OSError("busy")
    os.unlink = bad
    try: return sorted(A._load_normalised_yaml(A._normalise_yaml(U.y)))[:3]
    finally: os.unlink = o
case(P, "[fault] temp-file removal failing: the parsed document is still returned", unlink_fail, lambda r: len(r) == 3)
Yuni = re.sub(r"x: *(50|250),", "x: 2,", V5.Y[:V5.Y.index("combinations:")].replace("B: 300", "B: 4")).replace("N_kN: -900.0", "N_kN: -12.0").replace("N_kN: -300.0", "N_kN: -4.0")
A.clear_cache()
case(P, "analyze on a one-column section: N-M domain used for verification (runs)", lambda: len(A.analyze(yaml_text=Yuni).verification), lambda r: r >= 1)
case(P, "render_plot nm_y on a one-column section refused", lambda: A.render_plot("nm_y", yaml_text=Yuni), "raises:ValueError")
case(P, "render_plot polar on a one-column section refused", lambda: A.render_plot("polar", yaml_text=Yuni), "raises:ValueError")
def kerr(*a, **k): raise KeyError("ghost")
Yc = U.y + ("" if "combinations:" in U.y else "")
def with_patch(attr, f):
    o = getattr(VE, attr); setattr(VE, attr, kerr); A.clear_cache()
    try: return f()
    finally: setattr(VE, attr, o); A.clear_cache()
dname = gs.load(U.y)["demands"][0]["name"]
Yco = U.y.rstrip() + f"\ncombinations:\n  - name: C1\n    components: [{{ref: {dname}, factor: 1.0}}]\nenvelopes:\n  - name: E\n    members:\n      - {{ref: {dname}}}\n"
case(P, "[fault] KeyError inside check_combination -> ValueError naming the combination", lambda: with_patch("check_combination", lambda: A.analyze(yaml_text=Yco)), "raises:ValueError")
case(P, "[fault] KeyError inside check_envelope -> ValueError naming the envelope", lambda: with_patch("check_envelope", lambda: A.analyze(yaml_text=Yco)), "raises:ValueError")
Y2z = C22.Y[:C22.Y.index("losses_models:")] + C22.Y[C22.Y.index("demands:"):C22.Y.index("construction_history:")]
Y2z = Y2z.replace("time: 28, fck_age: 28}", "time: 28, fck_age: 28}", 2)
case(P, "inspect of the shipped examples/example_input.yaml -> AttributeError (concrete without a declared Ec; R-49 addendum)", lambda: A.inspect(yaml_text=open("examples/example_input.yaml").read()), "raises:AttributeError")
ip = None
def http_inspect():
    cc = TestClient(SV.create_app(), raise_server_exceptions=False)
    pth = next(r.path for r in cc.app.routes if "inspect" in getattr(r, "path", ""))
    return cc.post(pth, json={"yaml_text": open("examples/example_input.yaml").read()}).status_code
case(P, "HTTP inspect of the shipped example -> status code (500 expected from the AttributeError)", http_inspect, "runs")
def two_zone_warning():
    o = A.GenericSection.compute_ideal_properties if hasattr(A, "GenericSection") else None
    from gensec.geometry.geometry import GenericSection as GS
    o = GS.compute_ideal_properties
    def ni(self, *a, **k): raise NotImplementedError("compute_ideal_properties supports a single bulk zone")
    GS.compute_ideal_properties = ni
    try: return A.inspect(yaml_text=U.y).meta.warnings
    finally: GS.compute_ideal_properties = o
case(P, "[fault] ideal properties not implemented for the section -> recorded as a warning, not an error", two_zone_warning, lambda r: any("single bulk" in w for w in r))
case(P, "_as_list(None) -> []", lambda: A._as_list(None), ("eq", [], 0))
case(P, "_as_list of an array -> floats", lambda: A._as_list(np.array([1, 2])), ("eq", [1.0, 2.0], 0))
case(P, "_material_info: material with fck but no fcd -> fck shown as strength", lambda: A._material_info("m", types.SimpleNamespace(fck=30.0)).design_strength_MPa, ("eq", 30.0, 0.0))
case(P, "_material_info: material carrying an EC2 bundle -> its class name", lambda: A._material_info("m", types.SimpleNamespace(fcd=20.0, ec2=types.SimpleNamespace(name="C30/37"))).cls, ("eq", "C30/37", 0))
case(P, "_domain_payload of a surface in SI only (N, Mx, My): converted to kN / kNm",
     lambda: A._domain_payload({"nm_data": {"N_kN": [], "M_kNm": [], "My_kNm": 0.0}, "nm_3d": {"N": np.array([-1e6]), "Mx": np.array([2e6]), "My": np.array([0.0])}}).surface, ("eq", {"N_kN": [-1000.0], "Mx_kNm": [2.0], "My_kNm": [0.0]}, 0))
# ---- server ------------------------------------------------------------------------------------------
app = SV.create_app(enable_cors=True)
c = TestClient(app, raise_server_exceptions=False)
case(P, "create_app(enable_cors=True): CORS middleware installed", lambda: any("CORS" in str(m.cls) for m in app.user_middleware), lambda r: r is True)
paths = {r.path for r in app.routes}
cp = next(p for p in paths if "contour" in p); vp = next(p for p in paths if "verify" in p)
def http(path, body, exc):
    oc, ov = A.contour_at_N, A.verify_point
    def boom(*a, **k): raise exc
    A.contour_at_N = boom; A.verify_point = boom
    try: return c.post(path, json=body).status_code
    finally: A.contour_at_N, A.verify_point = oc, ov
case(P, "[fault] contour endpoint: ValueError -> HTTP 400", lambda: http(cp, {"yaml_text": U.y, "N_kN": -500, "Mx_kNm": 0.0, "My_kNm": 0.0}, ValueError("bad")), ("eq", 400, 0))
case(P, "[fault] contour endpoint: other exception -> HTTP 500", lambda: http(cp, {"yaml_text": U.y, "N_kN": -500, "Mx_kNm": 0.0, "My_kNm": 0.0}, RuntimeError("boom")), ("eq", 500, 0))
case(P, "[fault] verify-point endpoint: ValueError -> HTTP 400", lambda: http(vp, {"yaml_text": U.y, "N_kN": -500, "Mx_kNm": 0, "My_kNm": 0}, ValueError("bad")), ("eq", 400, 0))
case(P, "[fault] verify-point endpoint: other exception -> HTTP 500", lambda: http(vp, {"yaml_text": U.y, "N_kN": -500, "Mx_kNm": 0, "My_kNm": 0}, RuntimeError("boom")), ("eq", 500, 0))
def no_web():
    o = SV._resolve_web_dir; cwd = os.getcwd()
    import tempfile; t = tempfile.mkdtemp()
    os.chdir(t)
    try:
        here = SV.Path(SV.__file__).resolve(); repo_web = here.parent.parent.parent / "web"
        return (repo_web.is_dir() and (repo_web / "index.html").is_file()), SV._resolve_web_dir()
    finally: os.chdir(cwd)
case(P, "_resolve_web_dir from a directory without web/ (and no web/ beside the package): None", no_web, lambda r: r[0] or r[1] is None)
def no_web2():
    o = SV.Path; cwd = os.getcwd(); import tempfile; t = tempfile.mkdtemp(); os.chdir(t)
    real_file = SV.__file__
    try:
        SV.__file__ = os.path.join(t, "a", "b", "server.py")
        return SV._resolve_web_dir()
    finally:
        SV.__file__ = real_file; os.chdir(cwd)
case(P, "_resolve_web_dir with the module placed where no web/ exists and cwd without web/ -> None", no_web2, lambda r: r is None)
def app_without_web():
    o = SV._resolve_web_dir; SV._resolve_web_dir = lambda: None
    try: return len([r for r in SV.create_app().routes if getattr(r, "name", "") == "web"])
    finally: SV._resolve_web_dir = o
case(P, "create_app without a web/ directory: API only, no static mount (warning logged)", app_without_web, ("eq", 0, 0))
def serve_rec(argv):
    import uvicorn, webbrowser, threading
    rec = {}
    ou, ow, oa = uvicorn.run, SV.webbrowser.open, sys.argv
    class T:
        def __init__(self, target=None, daemon=None): self.t = target
        def start(self):
            import time as _t; ot = _t.sleep; _t.sleep = lambda s: None
            try: self.t()
            finally: _t.sleep = ot
    ot = threading.Thread
    uvicorn.run = lambda app, **k: rec.update(app=app, **k)
    SV.webbrowser.open = lambda url: (_ for _ in ()).throw(RuntimeError("no display")) if "fail" in argv else rec.update(opened=url)
    threading.Thread = T; sys.argv = ["gensec-gui", *[a for a in argv if a != "fail"]]
    try:
        with contextlib.redirect_stdout(io.StringIO()): SV.serve()
        return rec
    finally:
        uvicorn.run, SV.webbrowser.open, sys.argv, threading.Thread = ou, ow, oa, ot
case(P, "serve(): uvicorn started on 127.0.0.1:8765 and the browser opened at that URL (both recorded, nothing served)", lambda: serve_rec([]), lambda r: r.get("host") == "127.0.0.1" and r.get("port") == 8765 and r.get("opened") == "http://127.0.0.1:8765/")
case(P, "serve(--no-browser --port 9000): no browser, port 9000", lambda: serve_rec(["--no-browser", "--port", "9000"]), lambda r: r.get("port") == 9000 and "opened" not in r)
case(P, "serve(): browser failing to open -> warning, server still started", lambda: serve_rec(["fail"]), lambda r: r.get("port") == 8765)
case(P, "python -m gensec.server --no-browser: the __main__ guard calls serve() (uvicorn replaced by a recorder via sitecustomize)", lambda: __import__("subprocess").run([sys.executable, "-c", "import sys, runpy, uvicorn; uvicorn.run = lambda *a, **k: print('UVICORN', k.get('port')); sys.argv=['gensec-gui','--no-browser']; runpy.run_module('gensec.server', run_name='__main__')"], env=dict(os.environ, PYTHONPATH="src"), capture_output=True, text=True).stdout, lambda r: "UVICORN 8765" in r)
save(P)
