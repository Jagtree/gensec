"""Read back tendon stresses in the fully grouted section at 'transfer'
(external demand = G1) and compare with the linear staged hand values."""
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
comp = tl.compile_combination(combo, res, sec, ddb)
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 30})
for point, stages, inactive in comp:
    for s in stages:
        print(s["name"], {k: (v if k != "_prestress_actions" else "...") for k, v in s.items() if k != "name"})
    states, hashes, bundles, deact = mgr.resolve_stages(stages)
    sv = _state_solver(mgr, states[-1])
    print(type(sv), type(states[-1]))
    for (N, M, lab) in ((-420e3, -640e6, "G1 (transfer)"), (0.0, 0.0, "zero demand"), (-420e3, -1160e6, "G1+Q")):
        g = sv.solve_equilibrium(N, M, 0.0)
        print(lab, "converged", g["converged"], "eps0", g["eps0"], "chi_x", g["chi_x"], "y_ref", sv.y_ref)
        for t in sec.tendons:
            e_sec = g["eps0"] + g["chi_x"] * (t.y - sv.y_ref)
            e_tot = e_sec + res.grout_eps_init[t.name]
            print(f"   {t.name}: section strain {e_sec:+.6e}  total {e_tot:.6e}  sigma=Ep*eps {195000*e_tot:.3f}  law {float(t.material.stress(e_tot)):.3f}")
