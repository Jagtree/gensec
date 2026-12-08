"""(1) Engineer-declared rules of a losses model (`declared: {quantity: {value, source, domain}}`).
    Case of x06 with Q = -500 kN at 128 d: the concrete reaches 19.80 MPa, above 0.45 f_ck(t) = 18.0 MPa, and the run is
    refused.  Declared linearity_limit = 25 MPa over [0, 20000] d -> must run; over [0, 100] d (not covering 128 d) ->
    must still refuse; declared with an unknown quantity name -> must refuse.
(2) Refusal sweep on the branches of the loader that no earlier probe reached: each malformed input must raise."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, v13_activate_bulk as V13, v16_exports as V
from gensec.solver.timeline import ConstructionTimeline
def interval_case(declared):
    y = (Q.Y % {"wic": "false"}).replace("relaxation_reduction: 0.8", "relaxation_reduction: 0.0" + ("" if declared is None else f"\n    declared: {declared}"))
    y = y.replace("  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}", "  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}\n  - {name: QQ, N_kN: -500.0, Mx_kNm: 0.0, My_kNm: 0.0}")
    a = y.index("  - interval:"); b = y.index("  - point:  t1")
    y = y[:a] + "  - interval:\n      days: 100\n      losses:\n        base: {model: rheo, age: 28, curing: 3}\n  - load:   {demand: QQ}\n  - interval:\n      days: 9900\n      losses:\n        base: {model: rheo}\n" + y[b:]
    y = y.replace("history_factors: {G: 1.0}", "history_factors: {G: 1.0, QQ: 1.0}")
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    res = tl.resolve(sec, ddb)
    return [-float(tr.d_sigma_p['P1']) for v in res.losses_trace.values() for tr in v]
def sweep():
    e = 5.858e-4; base = V13.Y(e, -100.0, 0.0); out = []
    cases = {
      "activate_bulk: unknown zone": base.replace("activate_bulk: {topping:", "activate_bulk: {nozone:"),
      "activate_bulk: datum without chi_x": base.replace(", chi_x: 0.0, chi_y: 0.0}}}", "}}}"),
      "activate_bulk: datum NaN": base.replace("eps0: 0.0005858", "eps0: .nan") if "eps0: 0.0005858" in base else base.replace(f"eps0: {e}", "eps0: .nan"),
      "section_ops: unknown operation": base.replace("section_ops: {activate_bulk:", "section_ops: {melt:"),
      "stage component: unknown demand": base.replace("components: [{ref: Q, factor: 1.0}]", "components: [{ref: NOPE, factor: 1.0}]"),
      "stage component: factor NaN": base.replace("components: [{ref: Q, factor: 1.0}]", "components: [{ref: Q, factor: .nan}]"),
      "stage without name": base.replace("      - name: loaded\n", "      - \n", 1).replace("      - \n        components: [{ref: Q", "      - components: [{ref: Q"),
      "combination with both stages and components": base.replace("  - name: S\n    stages:", "  - name: S\n    components: [{ref: Q, factor: 1.0}]\n    stages:"),
      "deactivate: unknown element": base.replace("section_ops: {activate_bulk: {topping: {eps0: %s, chi_x: 0.0, chi_y: 0.0}}}" % e, "section_ops: {deactivate: [R99]}"),
      "eps_override: unknown element": base.replace("section_ops: {activate_bulk: {topping: {eps0: %s, chi_x: 0.0, chi_y: 0.0}}}" % e, "section_ops: {eps_override: {R99: 0.001}}"),
      "prestress_actions: unknown tendon": base.replace("        components: []\n", "        components: []\n        prestress_actions: [{tendon: P9, P_kN: 100.0}]\n"),
      "material zone outside the section": base.replace("exterior: [[0, 400], [300, 400], [300, 500], [0, 500]]", "exterior: [[1000, 400], [1300, 400], [1300, 500], [1000, 500]]"),
      "material zone with unknown material": base.replace("      material: ctop", "      material: nomat"),
      "duplicate demand name": base.replace("  - {name: Q, N_kN", "  - {name: G1, N_kN"),
      "envelope member with unknown ref": V.Y.replace("output:", "envelopes:\n  - name: E\n    members:\n      - {ref: NOPE}\noutput:"),
      "envelope member factor NaN": V.Y.replace("output:", "envelopes:\n  - name: E\n    members:\n      - {ref: D1, factor: .nan}\noutput:"),
    }
    for lab, y in cases.items():
        if y in (base, V.Y): out.append((lab, "PROBE ERROR: input not modified")); continue
        try:
            o, js, names, d = gs.run_cli(y, extra=("--n-points", "30"))
            ok = "Done." in o and "[stderr]" not in o
            c = js.get("combination_summary.json") or js.get("envelope_summary.json")
            brief = ""
            if isinstance(c, dict):
                L = c.get("combinations") or c.get("envelopes") or []
                brief = str([{k: x.get(k) for k in ("name", "verified", "eta_governing", "eta_max")} for x in L])[:160]
            out.append((lab, ("ACCEPTED " + brief) if ok else "refused: " + [l for l in o.strip().splitlines() if l.strip()][-1][:150]))
        except Exception as ex: out.append((lab, "refused: " + str(ex)[:150]))
    return out
if __name__ == "__main__":
    for lab, dec in (("none", None), ("linearity_limit 25 MPa on [0, 20000] d", "{linearity_limit: {value: 25.0, source: 'test report', domain: [0, 20000]}}"),
                     ("linearity_limit 25 MPa on [0, 100] d", "{linearity_limit: {value: 25.0, source: 'test report', domain: [0, 100]}}"),
                     ("unknown quantity", "{banana: {value: 1.0, source: 'x'}}"), ("no source", "{linearity_limit: {value: 25.0}}")):
        try: print(f"(1) declared {lab}: runs, interval losses {np.round(interval_case(dec), 2).tolist()}")
        except Exception as ex: print(f"(1) declared {lab}: refused: {str(ex)[:170]}")
    for lab, r in sweep(): print(f"(2) {lab:46s}: {r}")
