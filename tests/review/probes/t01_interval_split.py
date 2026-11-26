"""Consecutive intervals: is the result independent of how the same time span is split?

Concentric case of q02 (300x300 C40, tendon 1000 mm2 at 1300 MPa, grouted, external N = -1 kN, t0 = 28 d).
A: one interval of 10000 d.   B: 100 d + 9900 d.   C: 10 + 90 + 900 + 9000 d.
Reference: step-by-step solution of the linear-viscoelastic problem (superposition of creep, EN 1992-1-1
Annex B compliance J(t,t') = 1/E(t') + phi(t,t')/Ecm, shrinkage of 3.1.4, relaxation of 3.3.2 class 2 with the
0.8 factor applied as an intrinsic stress loss), 400 log-spaced steps -- reviewer's code below.
Eq. (5.46) (age-adjusted, chi = 0.8) is the one-step approximation of the same problem: 184.93 MPa."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q02_interval as Q
from gensec.solver.timeline import ConstructionTimeline
from p16_annexB import phi_ref, ecd_ref, eca_ref, relax_ref
Ep, Ecm, Ac, Ap = 195000.0, 22000 * 4.8 ** 0.3, 89000.0, 1000.0
bcc = lambda t: np.exp(0.25 * (1 - np.sqrt(28.0 / t)))
def stepwise(T=10000.0, n=400):
    t = 28.0 + np.concatenate([[0.0], np.logspace(-3, np.log10(T), n)])
    J = lambda tt, tp: 1.0 / (Ecm * bcc(tp) ** 0.3) + phi_ref(40, "N", 70, 150.0, tt, tp) / Ecm
    cs = lambda tt: -((ecd_ref(40, "N", 70, 150.0, tt, 3.0) + eca_ref(40, tt)) - (ecd_ref(40, "N", 70, 150.0, 28.0, 3.0) + eca_ref(40, 28.0)))
    rel = lambda tt: 0.8 * 1300.0 * relax_ref(2, 2.5, 1300.0 / 1860.0, (tt - 28.0) * 24.0) if tt > 28.0 else 0.0
    sc0 = -(1300e3 + 1e3) / Ac
    dsig = [sc0]; tp = [28.0]                    # stress increments of the concrete and their ages
    eps0 = sc0 * J(28.0 + 1e-9, 28.0)            # strain right after loading
    sp = 1300.0
    for k in range(1, len(t)):
        tm = 0.5 * (t[k] + t[k - 1])             # increment applied at mid-step
        # strain at t[k] from all previous increments + unknown increment x at tm
        e_prev = sum(d * J(t[k], a) for d, a in zip(dsig, tp)) + cs(t[k])
        Jk = J(t[k], tm)
        # tendon: sp = 1300 + Ep*(eps - eps0) - rel ; equilibrium: (sum dsig + x)*Ac + sp*Ap = -1e3
        # eps = e_prev + x*Jk
        S = sum(dsig)
        x = (-1e3 - S * Ac - Ap * (1300.0 + Ep * (e_prev - eps0) - rel(t[k]))) / (Ac + Ap * Ep * Jk)
        dsig.append(x); tp.append(tm)
        sp = 1300.0 + Ep * (e_prev + x * Jk - eps0) - rel(t[k])
    return 1300.0 - sp
def gensec(parts):
    ages = 28 + np.concatenate([[0], np.cumsum(parts)[:-1]])
    ints = "".join(f"  - interval:\n      days: {d}\n      losses:\n        base: {{model: rheo, age: {int(a)}, curing: 3}}\n" for d, a in zip(parts, ages))
    y = Q.Y % {"wic": "false"}
    a = y.index("  - interval:"); b = y.index("  - point:  t1")
    y = y[:a] + ints + y[b:]
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    res = tl.resolve(sec, ddb)
    trs = [res.losses_trace[k][0] for k in sorted(res.losses_trace)]
    return trs
if __name__ == "__main__":
    print(f"reference, step-by-step superposition: loss = {stepwise():.2f} MPa (n = 400), {stepwise(n=200):.2f} (n = 200)")
    for lab, parts in (("A 10000", [10000]), ("B 100 + 9900", [100, 9900]), ("C 10 + 90 + 900 + 9000", [10, 90, 900, 9000])):
        trs = gensec(parts)
        tot = 1300.0 - trs[-1].sigma_p["P1"]
        print(f"gensec {lab:24s}: total loss {tot:7.2f} MPa | per interval: " + ", ".join(f"{-t.d_sigma_p['P1']:.2f} (relax {-t.d_sigma_pr['P1']:.2f}, phi {t.phi[0]:.3f}, sigma_c {t.sigma_c_tendon['P1']:.2f})" for t in trs))
