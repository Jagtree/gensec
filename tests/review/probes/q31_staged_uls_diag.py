"""Diagnosis of q30: (1) GenSec's monolithic domain of the same section; (2) the staged
point cloud itself (where are the points?); (3) the staged solver at demands inside the
reference domain."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q30_staged_uls as Q
from gensec.solver.timeline import ConstructionTimeline
from gensec.solver.section_state import StagedDomainManager
i = Q.Y.index("construction_history:")
mono = Q.Y[:i].replace("schema_version: 1\n", "")
res0, ctx = gs.verify(mono, n_points=200)
nm = ctx["nm_data"] if "nm_data" in ctx else ctx["nm_gen"].generate(n_points=200); g0 = np.column_stack([np.asarray(nm["N"], float), np.asarray(nm["M"], float)])
d = gs.load(Q.Y); sec = d["section"]
ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
tl = ConstructionTimeline.from_block(d['construction_history']); res = tl.resolve(sec, ddb)
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 200})
(point, stages, inactive), = tl.compile_combination(d["combinations"][0], res, sec, ddb)
states, hashes, bundles, deact = mgr.resolve_stages(stages)
cl = bundles[-1].cloud; g = np.column_stack([np.asarray(cl["N"], float), np.asarray(cl["M"], float)])
print("stages:", [(s["name"], s.get("section_ops")) for s in stages])
print(f"points: monolithic {len(g0)}, staged {len(g)}")
for Nq in (-500e3, -1000e3, -2000e3, -3000e3):
    a0, a = Q.m_at(g0, Nq), Q.m_at(g, Nq)
    print(f"   N = {Nq/1e3:6.0f} kN: gensec monolithic M in [{a0[0]/1e6:7.1f}, {a0[1]/1e6:7.1f}] ; gensec staged [{a[0]/1e6:7.1f}, {a[1]/1e6:7.1f}] kNm")
sv = bundles[-1].solver
for (N, M) in ((-500e3, 160e6), (-500e3, -160e6), (-500e3, 100e6), (-2000e3, 380e6), (-2000e3, -380e6)):
    r = sv.solve_equilibrium(N, M, 0.0)
    e = r["eps0"] + r["chi_x"] * (np.array([0.0, 600.0, 800.0]) - sv.y_ref)
    print(f"   staged solver N = {N/1e3:.0f}, M = {M/1e6:.0f}: converged {r['converged']}, plane strain at y=0/600/800 [permil]: {np.round(e*1e3, 3)}")
print("y_ref of the staged solver:", sv.y_ref, "| chi range in the staged cloud:", float(np.min(cl["chi"])), float(np.max(cl["chi"])))
print("--- attained moment (GenSec's admissible-state sweep) on the staged section vs the reference")
ref = Q.reference(res.datums[1][:2]); ref0 = Q.reference((0.0, 0.0))
nmg = bundles[-1].nm_gen
for Nq in (-500e3, -1000e3, -2000e3, -3000e3, -3600e3):
    try:
        a = [nmg.attained_moment(Nq, direction='x', side=sd) for sd in (-1, 1)]
        a = [x[0] if isinstance(x, (tuple, list)) else (x.get("M", x) if isinstance(x, dict) else x) for x in a]
    except Exception as e:
        a = [str(e)[:80]] * 2
    r_, m0 = Q.m_at(ref, Nq), Q.m_at(ref0, Nq)
    fa = lambda v: f"{v/1e6:8.1f}" if isinstance(v, (int, float, np.floating)) else str(v)
    print(f"   N = {Nq/1e3:6.0f} kN: gensec attained {fa(a[0])} {fa(a[1])} | reference staged {r_[0]/1e6:8.1f} {r_[1]/1e6:8.1f} | reference without datum {m0[0]/1e6:8.1f} {m0[1]/1e6:8.1f} kNm")
