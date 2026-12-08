"""Creep of a load applied between two intervals (the load-dating branch of compute_interval_losses).
Case of x05 (relaxation off): t0 = 28 d, interval 1 = 100 d, then Q = -200 kN centred (age 128 d), interval 2 = 9900 d.
Reference: the step-by-step solution of x05 with one more concrete stress step at age 128 d,
    x_Q = Q / (Ac,net + (Ep/E_Q) * Ap)      (elastic share of the bonded section; E_Q = modulus at loading, two variants shown)
whose creep J(t,128) - J(128,128) enters the later strain; the elastic part of Q is not a loss.
Without Q the two intervals must add up to the single 10000 d result of x05 (157.7 MPa)."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, x05_stepped_losses as X
from gensec.solver.timeline import ConstructionTimeline
Ep, Ecm, Ac, Ap, J, esh, E = X.Ep, X.Ecm, X.Ac, X.Ap, X.J, X.esh, X.E
def reference(sig_c0, Qn, EQ, t0=28.0, tq=128.0, T=10028.0, n=500):
    t = np.concatenate([t0 + np.concatenate([[0.0], np.logspace(-3, np.log10(tq - t0), n)]), tq + np.logspace(-3, np.log10(T - tq), n)])
    xQ = Qn / (Ac + (Ep / EQ) * Ap)
    ds, ta = [], []; loss = []; l1 = None
    for k in range(1, len(t)):
        tm = 0.5 * (t[k] + t[k - 1]) if not (t[k - 1] <= tq < t[k]) else 0.5 * (tq + t[k])
        known = sig_c0 * (J(t[k], t0) - J(t0, t0)) + sum(d * J(t[k], a) for d, a in zip(ds, ta)) + esh(t[k]) - esh(t0)
        if t[k] > tq: known += xQ * (J(t[k], tq) - J(tq, tq))
        S = sum(ds); jk = J(t[k], tm)
        x = (-(Ap / Ac) * Ep * known - S) / (1.0 + (Ap / Ac) * Ep * jk)
        ds.append(x); ta.append(tm); dsp = -Ep * (known + x * jk)
        if t[k] <= tq + 1e-9: l1 = dsp
    return l1, dsp - l1, xQ
def gensec(with_Q):
    y = (Q.Y % {"wic": "false"}).replace("relaxation_reduction: 0.8", "relaxation_reduction: 0.0")
    y = y.replace("  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}", "  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}\n  - {name: QQ, N_kN: -200.0, Mx_kNm: 0.0, My_kNm: 0.0}")
    a = y.index("  - interval:"); b = y.index("  - point:  t1")
    blk = lambda days, first=True: f"  - interval:\n      days: {days}\n      losses:\n        base: {{model: rheo{', age: 28, curing: 3' if first else ''}}}\n"
    y = y[:a] + blk(100) + ("  - load:   {demand: QQ}\n" if with_Q else "") + blk(9900, False) + y[b:]
    y = y.replace("history_factors: {G: 1.0}", "history_factors: {G: 1.0, QQ: 1.0}" if with_Q else "history_factors: {G: 1.0}")
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    res = tl.resolve(sec, ddb)
    out = {k: [-float(tr.d_sigma_p['P1']) for tr in v] for k, v in res.losses_trace.items()}
    sc = [float(tr.sigma_c_tendon['P1']) for v in res.losses_trace.values() for tr in v]
    return out, sc
if __name__ == "__main__":
    for with_Q in (False, True):
        try:
            out, sc = gensec(with_Q)
        except Exception as ex:
            print(f"with Q = {with_Q}: {type(ex).__name__}: {str(ex)[:400]}"); continue
        l = [v[0] for v in out.values()]
        print(f"GenSec, Q {'applied at 128 d' if with_Q else 'absent':16s}: interval losses {np.round(l, 2).tolist()} sum {sum(l):.2f} MPa | concrete stress at the tendon at the start of each interval {np.round(sc, 3).tolist()}")
        for lab, EQ in (("E_Q = Ecm(28)", Ecm), ("E_Q = Ecm(128 d)", float(E(128.0)))):
            r1, r2, xQ = reference(sc[0], -200e3 if with_Q else 0.0, EQ)
            print(f"   reference ({lab}): {r1:.2f} + {r2:.2f} = {r1 + r2:.2f} MPa  (x_Q = {xQ:.3f} MPa)  -> GenSec/reference: {l[0]/r1:.4f}, {l[1]/r2:.4f}, total {sum(l)/(r1+r2):.4f}")
