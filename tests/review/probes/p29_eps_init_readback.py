"""Read-back of the locked-in tendon strains GenSec stores (grout_eps_init)
in GenSec's own linear view of the fully bonded section, under the TRUE
external demand at the last grout (G1 only; no tendon is unbonded any more).
Physical requirement: P3, jacked last at 1300 MPa and grouted with nothing
in between, reads 1300 MPa.  Hand values (probe p26): 1197.5 / 1254.5 / 1300."""
import warnings, numpy as np
warnings.simplefilter("ignore")
import gensec.solver.posttension as pt
from gensec.solver.integrator import FiberSolver
from gensec.solver.section_state import materialize_view
from gensec.solver.sls import sls_view
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline
calls = []
orig = pt.grout_selfconsistent
def wrap(section, result, indices, **kw):
    out = orig(section, result, indices, **kw); calls.append((list(indices), kw, out[1])); return out
pt.grout_selfconsistent = wrap
d = load_yaml("examples/example_staged_injection.yaml"); sec = d['section']
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
res = ConstructionTimeline.from_block(d['construction_history']).resolve(sec, ddb)
idx, kw, eps3 = calls[-1]
st = pt._bonded_state(sec, kw["base_state"], idx, [eps3[j] for j in idx])
solver = FiberSolver(sls_view(materialize_view(sec, st), kw["modmap"]))
names = [t.name for t in sec.tendons]; y = np.asarray(sec.y_tendons, float)
ein = np.array([res.grout_eps_init[n] for n in names])
for lab, dem in (("true external demand (G1)", (-420e3, -640e6, 0.0)), ("demand GenSec used ('demand_after')", kw["demand_after"])):
    s = solver.solve_equilibrium(*dem)
    sig = 195000.0 * (ein + s["eps0"] + s["chi_x"] * (y - solver.y_ref))
    print(f"{lab:36s} N={dem[0]/1e3:9.1f} kN Mx={dem[1]/1e6:8.1f} kNm conv={s['converged']} -> sigma_p =", np.round(sig, 2))
