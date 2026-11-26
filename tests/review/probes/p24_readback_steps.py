"""Read-back of every bonded tendon right after each grout event, with the
section GenSec itself materialises for that stage (demand = G1 external +
equivalent action of the tendons stressed but not yet grouted: none here)."""
import warnings, numpy as np
warnings.simplefilter("ignore")
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline, _state_solver
from gensec.solver.section_state import StagedDomainManager
d = load_yaml("examples/example_staged_injection.yaml")
sec = d['section']
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
res = tl.resolve(sec, ddb)
combo = {"name": "RB", "at": "transfer", "history_factors": {"G1": 1.0}, "gamma_P": 1.0, "components": []}
(point, stages, inactive), = tl.compile_combination(combo, res, sec, ddb)
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 30})
states, hashes, bundles, deact = mgr.resolve_stages(stages)
bulk = sec.bulk_material if hasattr(sec, "bulk_material") else None
print("bulk law:", type(bulk).__name__, "sigma(-0.0002)=", float(bulk.stress(-0.0002)) if bulk is not None else None)
for k, s in enumerate(stages):
    if not s["name"].startswith("grout"):
        continue
    sv = _state_solver(mgr, states[k])
    g = sv.solve_equilibrium(-420e3, -640e6, 0.0)
    active = [t.name for t in sec.tendons if t.name in res.grout_eps_init and res.stressed[t.name] < int(s["name"][6:-1])]
    out = []
    for t in sec.tendons:
        if t.name in active:
            e_sec = g["eps0"] + g["chi_x"] * (t.y - sv.y_ref)
            out.append(f"{t.name}: eps_sec={e_sec:+.4e} sigma={195000*(e_sec+res.grout_eps_init[t.name]):.2f}")
    print(s["name"], "conv", g["converged"], " | ".join(out))
