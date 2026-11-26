"""State after the interval (concentric case q02): tendon read-back in a linear
view of the stage state GenSec materialises at t1, under the external demand.
Expected: tendon = 1300 - 187.17 = 1112.83 MPa (GenSec's own loss), and by statics
concrete = -(1112.83e3 + 1e3)/89000 = -12.515 MPa."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, q02_interval as Q
import gensec.solver.posttension as pt
from gensec.solver.integrator import FiberSolver
from gensec.solver.section_state import materialize_view, StagedDomainManager
from gensec.solver.sls import sls_view
from gensec.solver.timeline import _state_solver
cap = {}
o = pt.grout_selfconsistent
def w(section, result, indices, **kw):
    cap["modmap"] = kw["modmap"]; return o(section, result, indices, **kw)
pt.grout_selfconsistent = w
d, tl, res, ddb = Q.resolve(); sec = d["section"]
mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 30})
for point, stages, inactive in tl.compile_combination(d["combinations"][0], res, sec, ddb):
    print("point", point, [(s["name"], s.get("section_ops")) for s in stages])
    states, *_ = mgr.resolve_stages(stages)
    st = states[-1]
    view = materialize_view(sec, st)
    lin = FiberSolver(sls_view(view, cap["modmap"]))
    g = lin.solve_equilibrium(-1e3, 0.0, 0.0)
    N0 = lin.integrate(0.0, 0.0, 0.0)[0]
    print(f"   linear view: plane eps0 = {g['eps0']:+.5e}; internal force at zero plane = {N0/1e3:.2f} kN")
    for a in ("eps_tendon_init", "tendon_eps_init", "eps_init", "eps_pe"):
        if hasattr(view, a): print("   view.%s =" % a, np.asarray(getattr(view, a)))
    ops = [s.get("section_ops") or {} for s in stages]
    e_ov = [o_["eps_override"][0] for o_ in ops if "eps_override" in o_][-1]
    sig = 195000.0 * (e_ov + g["eps0"])
    print(f"   tendon read-back = Ep*(eps_override + plane) = {sig:.2f} MPa" + ("" if point == "t0" else
          f"   | loss trace: {1300 + res.losses_trace[3][0].d_sigma_p['P1']:.2f} MPa | elastic re-solve of the stored imposed strain, by hand: "
          f"{1300 - (195000*9.2023e-4 + 34.21)/(1 + 195000/35220.46*1000/89000):.2f} MPa"))
