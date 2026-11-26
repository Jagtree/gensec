"""Structure of the timeline dump on the interval hand case of q02/q04 (stress -> grout -> interval)."""
import sys, os, warnings, json
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, q02_interval as Q
from gensec.solver.timeline import ConstructionTimeline
from gensec.output import timeline_dump as TD
def build(y):
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    res = tl.resolve(sec, ddb)
    return TD.build_timeline_dump(tl, res, sec, ddb), tl, res, sec, d
def tr(o, d=0):
    if isinstance(o, dict): return {k: tr(v, d + 1) for k, v in o.items()}
    if isinstance(o, list): return [tr(x, d + 1) for x in o[:3]] + ([f"... {len(o)} items"] if len(o) > 3 else [])
    return round(o, 6) if isinstance(o, float) else o
if __name__ == "__main__":
    dump, tl, res, sec, d = build(Q.Y % {"wic": "false"})
    print(json.dumps(tr(dump), indent=1)[:9000])
