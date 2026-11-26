"""Effect of R-15 on the ULS resistance of the fully grouted section of
example_staged_injection.yaml: sagging moment at N = -420 kN with the top fibre at
eps_cu2 = -3.5 permil, for whatever grout_eps_init the imported gensec produces.
Run twice: PYTHONPATH=src (as shipped) and PYTHONPATH=/tmp/fix/src (author's R-15 fix)."""
import warnings, numpy as np
warnings.simplefilter("ignore")
from scipy.optimize import brentq
from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline, _state_solver
from gensec.solver.section_state import StagedDomainManager
d = load_yaml("examples/example_staged_injection.yaml"); sec = d['section']
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
res = tl.resolve(sec, ddb)
combo = {"name": "RB", "at": "transfer", "history_factors": {"G1": 1.0}, "gamma_P": 1.0, "components": []}
(point, stages, inactive), = tl.compile_combination(combo, res, sec, ddb)
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 30})
states, *_ = mgr.resolve_stages(stages)
sv = _state_solver(mgr, states[-1]); yr = sv.y_ref; H = 1200.0
def NM(chi):                       # top fibre fixed at -3.5 permil, sagging: chi < 0
    e0 = -3.5e-3 - chi * (H - yr)
    r = sv.integrate(e0, chi, 0.0); return r[0], r[1], e0
chi = brentq(lambda c: NM(c)[0] + 420e3, -2e-5, -1e-7, xtol=1e-16)
N, M, e0 = NM(chi)
print("grout_eps_init [permil]:", {k: round(v * 1e3, 4) for k, v in res.grout_eps_init.items()})
for t in sec.tendons:
    et = e0 + chi * (t.y - yr) + res.grout_eps_init[t.name]
    print(f"   {t.name}: total strain {et*1e3:.3f} permil, stress {float(t.material.stress(et)):.1f} MPa")
print(f"N = {N/1e3:.1f} kN, M_Rd (sagging, top fibre at eps_cu2) = {M/1e6:.1f} kNm, neutral axis depth {3.5e-3/abs(chi):.0f} mm")
