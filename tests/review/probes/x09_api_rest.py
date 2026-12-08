"""API paths never executed before: combinations / envelopes / anchored combinations in api.analyze, api.inspect,
api.render_plot.
(1) Envelope and combination rows against the CLI run of the same input (x02: E_ok verified, E_fail and E_fact not;
    E_none has no member) and against statics for a simple combination 1.0*D_in + 0.5*D_in = (-1200 kN, -375 kNm): outside
    (M_Rd at -1200 kN ~ 340 kNm).
(2) Anchored combination of the two-stage composite case p30 (SLS only there; ULS row expected for combination S):
    does the API list it, and with which resultant (hand: N = 0, Mx = -210 kNm)?
(3) api.inspect on the L-section of w06: A = 9.0e4, Ix = 1.675e9, Iy = 6.75e8, Ixy = -5.0e8, Z_x = 9.75e6, Z_y = 6.45e6.
(4) api.render_plot for every kind: an image is returned or the refusal is explicit."""
import sys, os, warnings, base64, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, x02_envelopes as X2, w06_section_report_polydraw as W6
with contextlib.redirect_stdout(io.StringIO()):
    import p30_two_stage_composite as P30
from gensec import api
def row(r): return {k: getattr(r, k) for k in ("name", "kind", "status", "eta_3D", "eta_2D") if hasattr(r, k)} | {k: getattr(r, k) for k in ("N_kN", "Mx_kNm", "My_kNm", "verified", "inside") if hasattr(r, k)}
if __name__ == "__main__":
    y = X2.Y("".join(X2.ENV[k] for k in ("E_ok", "E_fail", "E_fact", "E_none"))).replace("envelopes:", "combinations:\n  - name: C15\n    components: [{ref: D_in, factor: 1.0}, {ref: D_in, factor: 0.5}]\nenvelopes:")
    a = api.analyze(yaml_text=y)
    print("(1) fields of a row:", list(a.verification[0].model_dump().keys()))
    for r in a.verification: print("    ", {k: v for k, v in r.model_dump().items() if v is not None})
    try:
        a2 = api.analyze(yaml_text=P30.Y)
        print("(2) rows:", [{k: v for k, v in r.model_dump().items() if v is not None} for r in a2.verification])
        print("    combinations info:", [c.model_dump() for c in a2.combinations] if hasattr(a2, "combinations") else None)
    except Exception as ex: print("(2)", type(ex).__name__, str(ex)[:300])
    ins = api.inspect(yaml_text=W6.Y)
    p = ins.properties.model_dump() if ins.properties is not None else None
    print("(3) inspect:", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in (p or {}).items() if not isinstance(v, (list, dict))}, "| other fields:", [k for k in ins.model_dump() if k != "properties"])
    y4 = X2.Y("")
    y4 = y4.replace("envelopes:\n", "")
    for kind, kw in (("nm", {}), ("nm_y", {}), ("section", {}), ("mxmy", {"N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}), ("mchi", {"N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}), ("polar", {"N_kN": -800.0, "Mx_kNm": 0.0, "My_kNm": 0.0}), ("surface", {}), ("bogus", {})):
        try:
            im = api.render_plot(kind, yaml_text=y4, **kw); raw = base64.b64decode(im.data_base64)
            print(f"(4) {kind:8s}: {len(raw)} bytes, PNG header {raw[:4] == bytes([0x89, 0x50, 0x4E, 0x47])}")
        except Exception as ex: print(f"(4) {kind:8s}: {type(ex).__name__}: {str(ex)[:160]}")
