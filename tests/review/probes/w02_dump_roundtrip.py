"""Timeline dump: (1) round trip and content digest, (2) what the dump says after an interval whose loss is known by hand
(q04: d_sigma_p = 187.17 MPa reproduced by eq. (5.46)), (3) zone datum / rebar / combination entries on the composite example."""
import sys, os, warnings, json, copy
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, w01_dump_structure as W, q02_interval as Q
from gensec.output import timeline_dump as TD
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline
dump, tl, res, sec, d = W.build(Q.Y % {"wic": "false"})
txt = TD.dump_json(dump); back = TD.load_dump(json.loads(txt))
print("round trip equal:", back == json.loads(txt), "| digest:", dump["content_digest"])
dump2 = W.build(Q.Y % {"wic": "false"})[0]; print("same input -> same digest:", dump2["content_digest"] == dump["content_digest"])
for lab, mut in (("sigma_p0 edited", lambda o: o["tendons"][0].__setitem__("sigma_p0", 1200.0)), ("step removed", lambda o: o["steps"].pop()), ("schema_version 9.9", lambda o: o.__setitem__("schema_version", "9.9"))):
    o = json.loads(txt); mut(o)
    try: TD.load_dump(o); print(f"tampered ({lab}): accepted")
    except Exception as e: print(f"tampered ({lab}): refused: {type(e).__name__}: {str(e)[:110]}")
s = dump["steps"][3]; tr = res.losses_trace[3][0]
print("interval step tendon record: sigma =", s["tendons"]["P1"]["sigma"], "MPa (hand after the interval: 1300 - 187.17 = 1112.83) | keys of the step:", [k for k in s])
print("words loss/delta anywhere in the dump:", [w for w in ("d_sigma", "delta_sigma", "loss_MPa", "relaxation", "creep", "shrink") if w in json.dumps(dump)])
# composite example
dd = load_yaml("examples/example_composite_timeline.yaml"); sec2 = dd["section"]
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in dd['demands']}
tl2 = ConstructionTimeline.from_block(dd['construction_history'], losses_models=dd.get('losses_models'), zone_rheology=dd.get('zone_rheology')); r2 = tl2.resolve(sec2, ddb)
d2 = TD.build_timeline_dump(tl2, r2, sec2, ddb, combinations=dd.get("combinations", ()))
for z in d2["zones"]: print("zone", z["name"], "cast_at_step", z["cast_at_step"], "datum", z["datum"])
print("engine datums:", {k: [float(x) for x in np.ravel(v)] if v is not None else None for k, v in (r2.datums.items() if isinstance(r2.datums, dict) else enumerate(r2.datums))})
print("combinations:", json.dumps(d2["combinations"])[:700])
print("rebars step 0:", json.dumps(d2["steps"][0]["rebars"])[:300])
