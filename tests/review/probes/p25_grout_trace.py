"""Trace (runtime wrapper, source untouched) what the grout reconciliation
receives: moduli map, demand after grouting, target tendon strains."""
import warnings, numpy as np
warnings.simplefilter("ignore")
import gensec.solver.posttension as pt
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline
orig = pt.grout_selfconsistent
def wrap(section, result, indices, **kw):
    out = orig(section, result, indices, **kw)
    print("grout indices", list(indices), "demand_after[kN,kNm]", [round(v/1e3 if i == 0 else v/1e6, 3) for i, v in enumerate(kw["demand_after"])],
          "modmap", kw.get("modmap"), "\n   eps_pe_eff", np.round(np.asarray(result.eps_pe_eff)*1e3, 5), "-> sigma", np.round(np.asarray(result.eps_pe_eff)*195000, 2),
          "\n   eps_init", {k: round(v*1e3, 5) for k, v in out[1].items()})
    return out
pt.grout_selfconsistent = wrap
d = load_yaml("examples/example_staged_injection.yaml")
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
res = tl.resolve(d['section'], ddb)
