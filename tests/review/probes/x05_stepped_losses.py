"""Stepped interval (`steps:` of a losses model) against the reviewer's step-by-step solution.
Case of q02/q04: 300x300, C40, cement N, RH 70 %, h0 = 150 mm, one centred bonded tendon 1000 mm2 at 1300 MPa, t0 = 28 d,
10000 d.  Relaxation switched off (relaxation_reduction: 0) so that the reference needs creep and shrinkage only.
Reference (general method, no ageing coefficient): unknown concrete stress history sigma_c(t) on Ac,net = 89000 mm2,
    eps_c(t) - eps_c(t0) = sigma_c0*[J(t,t0) - J(t0,t0)] + sum_i d_sigma_c,i * J(t, t_i) + eps_sh(t) - eps_sh(t0)
    d_sigma_p = Ep * (eps_c(t) - eps_c(t0)) ;   Ac,net * d_sigma_c = -Ap * d_sigma_p
    J(t,t') = 1/Ecm(t') + phi_AnnexB(t,t')/Ecm ; eps_sh = -(eps_cd + eps_ca) ; 800 log-spaced steps, mid-step loading ages.
sigma_c0 is taken from GenSec's own state at t0 (-14.907 MPa; the difference from statics is R-14) so that only the
time integration is compared.  Single-step AAEM (chi = 0.8) is eq. (5.46) without the relaxation term."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q
    from p16_annexB import phi_ref, ecd_ref, eca_ref
from gensec.solver.timeline import ConstructionTimeline
Ep, Ecm, Ac, Ap = 195000.0, 22000 * 4.8 ** 0.3, 89000.0, 1000.0
E = lambda t: Ecm * np.exp(0.25 * (1 - np.sqrt(28.0 / t))) ** 0.3
J = lambda t, tp: 1.0 / E(tp) + phi_ref(40, "N", 70, 150.0, t, tp) / Ecm
esh = lambda t: -(ecd_ref(40, "N", 70, 150.0, t, 3.0) + eca_ref(40, t))
def reference(sig_c0, T=10000.0, t0=28.0, n=800):
    t = t0 + np.concatenate([[0.0], np.logspace(-3, np.log10(T), n)])
    ds, ta = [], []; dsp = 0.0
    for k in range(1, len(t)):
        tm = 0.5 * (t[k] + t[k - 1])
        known = sig_c0 * (J(t[k], t0) - J(t0, t0)) + sum(d * J(t[k], a) for d, a in zip(ds, ta)) + esh(t[k]) - esh(t0)
        # unknown increment x of concrete stress applied at tm: eps = known + x*J(t_k, tm);  total d_sigma_c = sum(ds) + x = -Ap/Ac * Ep * eps
        S = sum(ds); jk = J(t[k], tm)
        x = (-(Ap / Ac) * Ep * known - S) / (1.0 + (Ap / Ac) * Ep * jk)
        ds.append(x); ta.append(tm); dsp = Ep * (known + x * jk)
    return -dsp
def gensec(steps, chi="lump"):
    y = (Q.Y % {"wic": "false"}).replace("relaxation_reduction: 0.8", "relaxation_reduction: 0.0").replace("chi: lump", f"chi: {chi}")
    if steps is not None: y = y.replace("    relaxation_reduction: 0.0", f"    relaxation_reduction: 0.0\n    steps: {list(steps)}")
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    res = tl.resolve(sec, ddb); trs = res.losses_trace[3]
    return -sum(float(tr.d_sigma_p['P1']) for tr in trs), float(trs[0].sigma_c_tendon['P1']), len(trs)
if __name__ == "__main__":
    g1, sc0, n1 = gensec(None)
    ref = reference(sc0)
    print(f"sigma_c0 (GenSec state at t0) = {sc0:.3f} MPa | reference step-by-step loss = {ref:.2f} MPa")
    print(f"GenSec single step (chi 0.8): {g1:.2f} MPa ({(g1/ref-1)*100:+.2f} %)  [{n1} trace]")
    for lab, st in (("steps [100]", [100]), ("steps [10, 100, 1000]", [10, 100, 1000]), ("12 log steps", [float(f'{v:.4g}') for v in np.logspace(0, np.log10(8000), 12)]), ("30 log steps", [float(f'{v:.5g}') for v in np.logspace(-1, np.log10(9000), 30)])):
        for chi in ("lump", "from_J"):
            try:
                g, _, n = gensec(st, chi); print(f"GenSec {lab:22s} chi {chi:7s}: {g:.2f} MPa ({(g/ref-1)*100:+.2f} %)  [{n} traces]")
            except Exception as ex: print(f"GenSec {lab} chi {chi}: {type(ex).__name__}: {str(ex)[:200]}")
