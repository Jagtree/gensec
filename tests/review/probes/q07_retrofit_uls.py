"""Retrofit case of q06 on the resolution / ULS side: what the driver computes for
the pre-existing tendon when the new one is jacked, and how the pre-existing
tendon enters the stage state.  Hand: P1 1000 -> 941.43 MPa."""
import sys, os, warnings, pprint
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q06_retrofit as Q
import gensec.solver.posttension as pt, gensec.solver.timeline as tlm
from gensec.solver.timeline import ConstructionTimeline, _state_solver
from gensec.solver.section_state import StagedDomainManager
o = pt.solve_posttension_sequence
def w(section, **kw):
    r = o(section, **kw)
    print("driver call: already_bonded =", kw.get("already_bonded"), "| sigma_p per step:", [np.round(s.sigma_p, 2).tolist() for s in r.stages], "| eps_pe_eff*Ep:", np.round(np.asarray(r.eps_pe_eff) * 195000, 2).tolist())
    return r
pt.solve_posttension_sequence = w
if hasattr(tlm, "solve_posttension_sequence"): tlm.solve_posttension_sequence = w
Ec = 22000 * 4.8 ** 0.3
Y = Q.Y.replace("  - point:  jacked\n", "  - point:  jacked\n  - grout:  {tendons: [P2]}\n  - point:  grouted\n").replace("at: [existing, jacked]", "at: [existing, jacked, grouted]")
i = Y.index("    sls:"); Y = Y[:i]
d = gs.load(Y % {"eps0": repr(-1000e3 / (Ec * 89000.0))}); sec = d["section"]
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history'])
res = tl.resolve(sec, ddb)
print("grout_eps_init:", res.grout_eps_init, "| pre_post:", res.pre_post)
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 30})
for point, stages, inactive in tl.compile_combination(d["combinations"][0], res, sec, ddb):
    print("point", point, "inactive", inactive)
    for s in stages:
        print("    ", s["name"], "ops:", s.get("section_ops"), "| actions:", [round(a.N / 1e3, 1) for a in s.get("_prestress_actions", [])])
print("--- stage states: internal force of the section at zero strain plane (= sum of tendon prestress forces)")
for point, stages, inactive in tl.compile_combination(d["combinations"][0], res, sec, ddb):
    states, hashes, bundles, deact = mgr.resolve_stages(stages)
    sv = _state_solver(mgr, states[-1])
    N0 = sv.integrate(0.0, 0.0, 0.0)[0]
    print(f"point {point:9s}: N(plane=0) = {N0/1e3:9.2f} kN   [P1 at 5.4472e-3 alone -> +1062.2 kN; P1 and P2 -> +2184.3 kN; no prestrain -> 0]")
