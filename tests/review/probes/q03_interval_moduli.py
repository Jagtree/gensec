"""Which modulus does each stage of the loss history use? (runtime wrapper)"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, q02_interval as Q
import gensec.solver.posttension as pt, gensec.solver.losses as ls
o = pt.grout_selfconsistent
def w(section, result, indices, **kw):
    print("grout: datum modmap bulk =", kw["modmap"].bulk if kw.get("modmap") is not None else None, "| demand_after N =", kw["demand_after"][0])
    return o(section, result, indices, **kw)
pt.grout_selfconsistent = w
o2 = ls.compute_interval_losses
def w2(base_section, state, **kw):
    print("interval kwargs:", {k: (v if not hasattr(v, '__len__') or isinstance(v, (str, tuple)) else type(v).__name__) for k, v in kw.items() if k not in ("models",)})
    return o2(base_section, state, **kw)
ls.compute_interval_losses = w2
import gensec.solver.timeline as tlm
if hasattr(tlm, "compute_interval_losses"): tlm.compute_interval_losses = w2
d, tl, res, ddb = Q.resolve()
tr = res.losses_trace[3][0]
print("E implied by sigma_c_tendon / (eps_init - sigma_p0/Ep):", tr.sigma_c_tendon["P1"] / -(res.grout_eps_init["P1"] - 1300 / 195000))
print("statics: concrete stress = -(1300e3+1e3)/(90000-1000) = %.3f MPa (net) ; %.3f (gross)" % (-1301e3 / 89000, -1301e3 / 90000))
