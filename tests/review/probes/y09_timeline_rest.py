"""Timeline branches never executed before.
(1) `cast` with an explicit datum (two-stage composite of p30): the auto datum of the run is read, then declared
    explicitly with the same three numbers -> every stress must be identical; declared as zeros -> the topping takes
    stress at casting (a different, declared, problem): values printed.
(2) A load event between two `stress` events while a tendon is jacked but not grouted: the package states it cannot
    model it -> must refuse.
(3) Driver option scheme='coupled' (not reachable from YAML) on the staged-injection example, where every tendon is
    grouted before the next jack: anchored tendons are bonded, so 'coupled' must change nothing.
(4) PrestressLedger.as_dict(): the flat record must carry the same sigma as the ledger cells.
(5) Top-level `rheology:` switch values."""
import sys, os, warnings, io, contextlib, copy
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, yaml
with contextlib.redirect_stdout(io.StringIO()):
    import p30_two_stage_composite as P30, q02_interval as Q
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline
from gensec.solver.timeline_run import run_sls
import gensec.solver.posttension as pt, gensec.solver.timeline as tlm
def resolve(d):
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    return tl, tl.resolve(d['section'], ddb)
def sls_end(y):
    rec = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]
    r = next(iter(rec["points"].values())) if "points" in rec else rec.get("result", rec)
    st = r["stages"][-1]; b = st["fiber_field"]["bulk"]; yy = np.asarray(b["y"]); s = np.asarray(b["sigma"])
    g = lambda v: float(s[np.isclose(yy, v)].mean())
    return [round(g(v), 3) for v in (5.0, 595.0, 605.0, 795.0)]
def explicit_datum():
    tl, res = resolve(gs.load(P30.Y)); dat = res.datums
    key = next(k for k in (dat if isinstance(dat, dict) else range(len(dat))) if dat[k] is not None and np.any(np.asarray(dat[k]) != 0))
    e0, cx, cy = [float(v) for v in np.ravel(dat[key])]
    line = next(l for l in P30.Y.splitlines() if "cast:" in l and "datum" in l)
    y_exp = P30.Y.replace(line, line.replace("datum: auto", f"datum: {{eps0: {e0!r}, chi_x: {cx!r}, chi_y: {cy!r}}}"))
    y_zero = P30.Y.replace(line, line.replace("datum: auto", "datum: {eps0: 0.0, chi_x: 0.0, chi_y: 0.0}"))
    return (e0, cx, cy), sls_end(P30.Y), sls_end(y_exp), sls_end(y_zero)
def load_between_jacks():
    d = yaml.safe_load(open("examples/example_staged_injection.yaml")); h = d["construction_history"]
    # keep only stress events (drop grouts and what follows them) and put a load between the first two jacks
    st = [e for e in h if "stress" in e][:2]; ld = next(e for e in h if "load" in e)
    d["construction_history"] = [ld, st[0], copy.deepcopy(ld), st[1], {"point": "p"}]
    d["combinations"] = [{"name": "C", "at": "p", "history_factors": {ld["load"]["demand"]: 1.0}, "gamma_P": 1.0, "components": []}]
    out, js, names, dd = gs.run_cli(yaml.safe_dump(d), extra=("--n-points", "30"))
    tail = " ".join(l.strip() for l in out.strip().splitlines()[-4:])[-330:]
    c = js.get("combination_summary.json")
    return ("ACCEPTED: " + str([{k: x.get(k) for k in ("name", "verified")} for x in c["combinations"]])) if "Done." in out and "[stderr]" not in out else "refused: " + tail
def coupled():
    o = pt.solve_posttension_sequence; seen = []
    def w(section, **kw):
        r1 = o(section, **kw); kw2 = dict(kw); kw2["scheme"] = "coupled"
        try: r2 = o(section, **kw2); seen.append((np.asarray(r1.sigma_p_after, float) if hasattr(r1, "sigma_p_after") else np.asarray(r1.stages[-1].sigma_p, float), np.asarray(r2.sigma_p_after, float) if hasattr(r2, "sigma_p_after") else np.asarray(r2.stages[-1].sigma_p, float)))
        except Exception as ex: seen.append(("coupled raised", f"{type(ex).__name__}: {str(ex)[:150]}"))
        return r1
    pt.solve_posttension_sequence = w
    if hasattr(tlm, "solve_posttension_sequence"): tlm.solve_posttension_sequence = w
    try: tl, res = resolve(load_yaml("examples/example_staged_injection.yaml"))
    finally:
        pt.solve_posttension_sequence = o
        if hasattr(tlm, "solve_posttension_sequence"): tlm.solve_posttension_sequence = o
    return seen, res
if __name__ == "__main__":
    dat, s_auto, s_exp, s_zero = explicit_datum()
    print(f"(1) auto datum {tuple(f'{v:.6e}' for v in dat)} | stresses at y = 5, 595, 605, 795: auto {s_auto} | explicit, same numbers {s_exp} | explicit zeros {s_zero}")
    print("(2) load between two jacks with an open tendon:", load_between_jacks())
    seen, res = coupled()
    for a, b in seen: print("(3) one_pass:", np.round(a, 3) if not isinstance(a, str) else a, "| coupled:", np.round(b, 3) if not isinstance(b, str) else b)
    led = res.ledger; flat = led.as_dict(); ks = [k for k in flat if k.endswith(".sigma")]
    print(f"(4) ledger.as_dict: {len(flat)} entries; sigma entries {[(k, round(flat[k], 3)) for k in ks[:6]]}")
    for val in ("on", "off", "declared", "true", "maybe"):
        y = (Q.Y % {"wic": "false"}); y = y.replace("code: ec2", f"code: ec2\nrheology: {val}", 1) if "rheology:" not in y.split("losses_models")[0] else y
        try:
            d5 = gs.load(y); ddb5 = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d5['demands']}
            res = ConstructionTimeline.from_document(d5).resolve(d5['section'], ddb5); print(f"(5) rheology: {val} -> loads; interval loss {[-round(float(tr.d_sigma_p['P1']), 2) for v in res.losses_trace.values() for tr in v]}")
        except Exception as ex: print(f"(5) rheology: {val} -> refused: {str(ex)[:150]}")
