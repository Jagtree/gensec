"""Stage domain after `activate_bulk` (input of v13, datum = base plane): is the cumulative demand (-1020 kN, +51 kNm) inside?
Independent facts: the plane eps = -5.858e-4 (uniform) is admissible and integrates to exactly that demand
(base -8.5 MPa on 120000 mm2, topping at zero mechanical strain); the plane eps = -2e-3 uniform gives
N = -(17*120000 + 15.54*30000) = -2506.3 kN ; M = 2040e3*50 - 466.3e3*200 = +8.7 kNm (about y = 250)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, v13_activate_bulk as V
from scipy.spatial import ConvexHull, Delaunay
from gensec.solver.section_state import StagedDomainManager
from gensec.solver.timeline import _state_solver
e = -2e-3 * (1 - np.sqrt(0.5))
d = gs.load(V.Y(e, -1300.0, 0.0)); sec = d["section"]
ddb = {x['name']: x for x in d['demands']}
combo = d["combinations"][0]
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 80})
states, hashes, bundles, deact = mgr.resolve_stages(combo["stages"])
for k, st in enumerate(combo["stages"]):
    b = bundles[k]; c = b.cloud if hasattr(b, "cloud") else b["cloud"]
    N = np.asarray(c["N"] if isinstance(c, dict) else c[:, 0], float); M = np.asarray(c["M"] if isinstance(c, dict) and "M" in c else (c["Mx"] if isinstance(c, dict) else c[:, 1]), float)
    P = np.column_stack([N, M]) ; ok = np.all(np.isfinite(P), axis=1); P = P[ok]
    inside = Delaunay(P[ConvexHull(P).vertices]).find_simplex([[-1020e3, 51e6]])[0] >= 0
    lo, hi = gs.hull_m_at_n(P[:, 0], P[:, 1], -1020e3)
    print(f"stage {st['name']:10s}: cloud {len(P)} pts, N in [{P[:,0].min()/1e3:.1f}, {P[:,0].max()/1e3:.1f}] kN | M range at N=-1020: [{lo/1e6:.2f}, {hi/1e6:.2f}] kNm | (-1020, +51) inside hull: {inside}")
    sv = _state_solver(mgr, states[k])
    r = sv.integrate(e, 0.0, 0.0); print(f"      state solver, plane eps={e:.4e}: N = {r[0]/1e3:.2f} kN, Mx = {r[1]/1e6:.2f} kNm")
    r = sv.integrate(-2e-3, 0.0, 0.0); print(f"      state solver, plane eps=-2e-3    : N = {r[0]/1e3:.2f} kN, Mx = {r[1]/1e6:.2f} kNm")
    try:
        g = sv.solve_equilibrium(-1020e3, 51e6, 0.0); print(f"      equilibrium at (-1020, +51): eps0 {g['eps0']:.4e} chi_x {g['chi_x']:.3e} converged {g.get('converged')}")
    except Exception as ex: print("      equilibrium:", str(ex)[:150])
