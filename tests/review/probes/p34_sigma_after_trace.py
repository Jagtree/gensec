"""Author's 'related issue': which force does the walk carry for a tendon that is
stressed, shortened by a later jack, and only then grouted?
History: load G1, stress P1, stress P2, stress P3, point 'jacked', grout all, point 'grouted'."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs
from gensec.solver.timeline import ConstructionTimeline
src = open("examples/example_staged_injection.yaml").read()
a = src.index("construction_history:"); b = src.index("combinations:")
y = src[:a] + """construction_history:
  - load:   {demand: G1}
  - stress: {tendons: [P1], sigma_p0: 1300.0}
  - stress: {tendons: [P2], sigma_p0: 1300.0}
  - stress: {tendons: [P3], sigma_p0: 1300.0}
  - point:  jacked
  - grout:  {tendons: [P1, P2, P3]}
  - point:  grouted
""" + """combinations:
  - name: C
    at: [jacked, grouted]
    history_factors: {G1: 1.0}
    gamma_P: 1.0
    components: []
"""
d = gs.load(y); sec = d["section"]
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
import gensec.solver.posttension as pt, numpy as np
_o=pt.grout_selfconsistent
def _w(section,result,indices,**kw):
    print("sigma_p_after at grout [MPa]:", np.round(np.asarray(result.eps_pe_eff)*195000,2), "demand_after N [kN]:", round(kw["demand_after"][0]/1e3,1))
    return _o(section,result,indices,**kw)
pt.grout_selfconsistent=_w
res = tl.resolve(sec, ddb)
print("eps_init", res.grout_eps_init)
for point, stages, inactive in tl.compile_combination(d["combinations"][0], res, sec, ddb):
    N = M = 0.0
    print("point", point)
    for s in stages:
        dN = sum(c.get("N", 0.0) * c.get("factor", 1.0) for c in s.get("components", [])) if s.get("components") else 0.0
        acts = s.get("_prestress_actions", [])
        print("   ", s["name"], "components", s.get("components"), "| n_actions", len(acts), [(round(getattr(a_, 'N', float('nan'))/1e3, 2) if hasattr(a_, 'N') else a_) for a_ in acts][:4])
print("ledger:")
for n in ("P1", "P2", "P3"):
    try:
        f = res.ledger.final(n)
        print("  ", n, {k: (round(getattr(f, k), 3) if isinstance(getattr(f, k), float) else getattr(f, k)) for k in dir(f) if not k.startswith('_') and not callable(getattr(f, k))})
    except Exception as e:
        print("  ", n, "final() ->", type(e).__name__, e)
import gensec.solver.posttension as pt
