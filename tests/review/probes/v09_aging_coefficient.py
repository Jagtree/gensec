"""Ageing coefficient derived from the compliance (`chi: from_J`) against the reviewer's own computation.
Definition (Trost-Bazant): chi(t,t0) = E(t0)/(E(t0) - R(t,t0)) - 1/phi(t,t0), with R the relaxation function
(stress at t for a unit strain imposed at t0), obtained here by solving the Volterra equation
    1 = J(t,t0)*R(t0,t0) + integral J(t,t') dR(t')     on 600 log-spaced steps (trapezoidal rule),
with J(t,t') = 1/E(t') + phi_AnnexB(t,t')/Ecm, E(t') = Ecm*beta_cc(t')^0.3 (C40, cement N, RH 70 %, h0 = 150 mm)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q02_interval as Q
from p16_annexB import phi_ref
from gensec.solver.timeline import ConstructionTimeline
Ecm = 22000 * 4.8 ** 0.3
bcc = lambda t: np.exp(0.25 * (1 - np.sqrt(28.0 / t)))
E = lambda t: Ecm * bcc(t) ** 0.3
J = lambda t, tp: 1.0 / E(tp) + phi_ref(40, "N", 70, 150.0, t, tp) / Ecm
def chi_ref(t0, T, n=600):
    t = t0 + np.concatenate([[0.0], np.logspace(-4, np.log10(T), n)])
    dR = [E(t0)]; tp = [t0]                       # first increment: instantaneous stress E(t0) at t0
    for k in range(1, len(t)):
        tm = 0.5 * (t[k] + t[k - 1])
        acc = sum(d * J(t[k], a) for d, a in zip(dR, tp))
        dR.append((1.0 - acc) / J(t[k], tm)); tp.append(tm)
    R = sum(dR); phi = E(t0) * J(t[-1], t0) - 1.0
    return E(t0) / (E(t0) - R) - 1.0 / phi, R, phi
def gensec_chi(t0, T):
    y = (Q.Y % {"wic": "false"}).replace("chi: lump", "chi: from_J\n    n_steps: 100").replace("days: 10000", f"days: {T}").replace("{model: rheo, age: 28,", "{model: rheo, age: %d," % t0)
    d = gs.load(y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    tr = tl.resolve(sec, ddb).losses_trace[3][0]
    return float(tr.chi[0]), float(tr.phi[0])
if __name__ == "__main__":
    for t0, T in ((28, 10000), (28, 100), (7, 10000), (90, 10000)):
        c, R, phi = chi_ref(float(t0), float(T))
        try:
            g, gphi = gensec_chi(t0, T)
            print(f"t0 = {t0:3d} d, duration {T:6d} d: chi reference {c:.4f} (phi' {phi:.4f}, R/E(t0) {R/E(t0):.4f}) | gensec chi {g:.4f} (phi {gphi:.4f})")
        except Exception as ex:
            print(f"t0 = {t0}, T = {T}: reference chi {c:.4f} | gensec: {type(ex).__name__}: {str(ex)[:160]}")
