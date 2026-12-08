"""Intervals placed between tendon events on the staged-injection section
(400x1200, three tendons).  (a) interval while a stressed tendon is still unbonded;
(b) interval between the grout of P1 and the jacking of P2."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
import gensec.solver.posttension as pt
from gensec.solver.timeline import ConstructionTimeline
src = open("examples/example_staged_injection.yaml").read()
a = src.index("construction_history:")
head = src[:a].replace("demands:", """losses_models:
  rheo: {provider: ec2, fck: 40.0, cement_class: N, RH: 70.0, chi: lump, relaxation_reduction: 0.8, relaxation_class: 2}
zone_rheology:
  base: {model: rheo, age: 28, curing: 3}
demands:""", 1)
if "schema_version" not in head: head = head.replace("code: ec2", "code: ec2\nschema_version: 1", 1)
INT = "  - interval:\n      days: 60\n      losses:\n        base: {model: rheo, age: 28, curing: 3}\n"
H = {"a: interval with P1 stressed, not grouted": "  - load: {demand: G1}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n" + INT + "  - stress: {tendons: [P2], sigma_p0: 1300.0}\n  - grout: {tendons: [P1, P2]}\n  - point: end\n",
     "b: interval between grout P1 and stress P2": "  - load: {demand: G1}\n  - stress: {tendons: [P1], sigma_p0: 1300.0}\n  - grout: {tendons: [P1]}\n" + INT + "  - stress: {tendons: [P2], sigma_p0: 1300.0}\n  - grout: {tendons: [P2]}\n  - point: end\n"}
def resolve(hist):
    y = head + "construction_history:\n" + hist + "combinations:\n  - name: C\n    at: end\n    history_factors: {G1: 1.0}\n    gamma_P: 1.0\n    components: []\n"
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    return d, tl, tl.resolve(sec, ddb), ddb
if __name__ == "__main__":
    for lab, hist in H.items():
        print("---", lab)
        seen = []
        o = pt.grout_selfconsistent
        def w(section, result, indices, _o=o, **kw):
            seen.append((list(indices), np.round(np.asarray(result.eps_pe_eff) * 195000, 2).tolist())); return _o(section, result, indices, **kw)
        pt.grout_selfconsistent = w
        try:
            d, tl, res, ddb = resolve(hist)
            print("   grout calls (indices, driver sigma_p_after):", seen)
            print("   grout_eps_init [permil]:", {k: round(v * 1e3, 4) for k, v in res.grout_eps_init.items()})
            for ev, trs in res.losses_trace.items():
                tr = trs[0]; print(f"   interval at event {ev}: sigma_p0 {tr.sigma_p0} -> sigma_p {tr.sigma_p}, eps_override {tr.eps_override}")
            print("   losses_ops:", {k: {kk: vv for kk, vv in v.items() if kk == 'eps_override'} for k, v in res.losses_ops.items()})
        except Exception as e:
            print("   refused:", type(e).__name__, str(e)[:420])
        finally:
            pt.grout_selfconsistent = o
