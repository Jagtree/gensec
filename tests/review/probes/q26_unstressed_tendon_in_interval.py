"""History b of q24: tendon P3 is declared in the section but never stressed nor grouted.
Is it part of the resisting section after the interval?  Test by statics: pull the final
stage section to a uniform strain of +2 permil (concrete has no tension): the axial force is
the sum of the steel forces.  Rebars 628 mm2 * 391.3 MPa = 245.7 kN.  Bonded tendons add
A_p * sigma_p(eps_init + 0.002)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, q24_interval_between_jacks as Q
from gensec.solver.timeline import _state_solver
from gensec.solver.section_state import StagedDomainManager
INT = Q.INT
hist_no = Q.H["b: interval between grout P1 and stress P2"].replace(INT, "")
for lab, hist in (("with the interval", Q.H["b: interval between grout P1 and stress P2"]), ("same history without the interval", hist_no)):
    d, tl, res, ddb = Q.resolve(hist); sec = d["section"]
    mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 30})
    (point, stages, inactive), = tl.compile_combination(d["combinations"][0], res, sec, ddb)
    states, *_ = mgr.resolve_stages(stages)
    sv = _state_solver(mgr, states[-1])
    N = sv.integrate(0.002, 0.0, 0.0)[0]
    mat = sec.tendons[0].material
    f = lambda e: float(mat.stress(e)) * 1500.0
    e1 = [v for s in stages for k, v in ((s.get("section_ops") or {}).get("eps_override") or {}).items() if k == 2][-1]
    e2 = res.grout_eps_init["P2"]
    exp2 = 628.3 * 391.3 + f(e1 + 0.002) + f(e2 + 0.002)
    print(f"{lab}: N(eps = +2 permil) = {N/1e3:9.1f} kN | rebars + P1 + P2 = {exp2/1e3:9.1f} kN | + P3 as passive bonded strand = {(exp2 + f(0.002))/1e3:9.1f} kN | inactive reported: {inactive}")
    print("     section_ops:", [(s["name"], s.get("section_ops")) for s in stages if s.get("section_ops")])
