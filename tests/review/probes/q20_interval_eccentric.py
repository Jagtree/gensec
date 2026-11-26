"""Interval loss with an ECCENTRIC tendon, by hand with EN 1992-1-1 eq. (5.46).

Section 300 x 600 (Ac = 180000, u = 1800 -> h0 = 200 mm), C40, cement N, RH 70 %.
Tendon Ap = 1000 mm2 at y = 150 (z_cp = 150 mm below the centroid), sigma_pi = 1000 MPa,
grouted, external N = -1 kN, interval 10000 d from t0 = 28 d, curing 3 d.
Net concrete section (duct of 1000 mm2 at y = 150 removed):
    Ac,n = 179000 ; centroid shift = 1000*150/179000 = 0.838 mm upwards
    Ic,n = 300*600^3/12 + 180000*0.838^2 - 1000*150.838^2 = 5.3774e9 mm4 ; z_cp,n = 150.838
    sigma_c,QP(tendon) = -P/Ac,n - P*z^2/Ic,n            with P = 1000 kN (+1 kN axial)
    d_sigma_p = [eps_cs*Ep + 0.8*d_pr + (Ep/Ecm)*phi*|sigma_c|] /
                [1 + (Ep/Ecm)*(Ap/Ac,n)*(1 + Ac,n*z^2/Ic,n)*(1 + 0.8*phi)]
"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q02_interval as Q
from gensec.solver.timeline import ConstructionTimeline
from p16_annexB import phi_ref, ecd_ref, eca_ref, relax_ref
Ep, Ecm = 195000.0, 22000 * 4.8 ** 0.3
Ap = 1000.0; An = 179000.0; sh = 1000 * 150 / An; In = 300 * 600 ** 3 / 12 + 180000 * sh ** 2 - 1000 * (150 + sh) ** 2; z = 150 + sh
h0 = 200.0
phi = phi_ref(40, "N", 70, h0, 10028.0, 28.0)
ecs = (ecd_ref(40, "N", 70, h0, 10028.0, 3.0) + eca_ref(40, 10028.0)) - (ecd_ref(40, "N", 70, h0, 28.0, 3.0) + eca_ref(40, 28.0))
dpr = 1000.0 * relax_ref(2, 2.5, 1000.0 / 1860.0, 240000.0)
sig_c = -(1000e3 + 1e3) / An - 1000e3 * z * z / In
def loss(sc):
    return (ecs * Ep + 0.8 * dpr + (Ep / Ecm) * phi * abs(sc)) / (1 + (Ep / Ecm) * (Ap / An) * (1 + An * z * z / In) * (1 + 0.8 * phi))
HAND = dict(phi=phi, eps_cs=ecs, sigma_c=sig_c, d_sigma=loss(sig_c))
Y = Q.Y.replace("  H: 300\n", "  H: 600\n").replace("{name: P1, y: 150, x: 150,", "{name: P1, y: 150, x: 150,").replace("n_fibers_y: 60", "n_fibers_y: 120").replace("sigma_p0: 1300.0", "sigma_p0: 1000.0")
def resolve():
    d = gs.load(Y % {"wic": "false"}); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    return d, tl, tl.resolve(sec, ddb), ddb
if __name__ == "__main__":
    d, tl, res, ddb = resolve()
    tr = res.losses_trace[3][0]
    print(f"phi        hand {phi:.4f}  gensec {tr.phi[0]:.4f}")
    print(f"sigma_c    statics {sig_c:.3f} MPa  gensec {tr.sigma_c_tendon['P1']:.3f} MPa")
    print(f"d_sigma_p  hand (5.46) {HAND['d_sigma']:.2f} MPa  gensec {-tr.d_sigma_p['P1']:.2f} MPa   | (5.46) fed with gensec sigma_c: {loss(tr.sigma_c_tendon['P1']):.2f}")
    print("plane delta of the bulk:", tr.bulk_plane_delta if hasattr(tr, "bulk_plane_delta") else [a for a in dir(tr) if not a.startswith('_')])
