"""Interval loss of probe q02 by hand, EN 1992-1-1 eq. (5.46).

Section 300x300 (Ac gross 90000, u = 1200 -> h0 = 150 mm), C40, cement N, RH 70 %.
Tendon: Ap = 1000 mm2 centred (z_cp = 0), Y1860, sigma_pi = 1300 MPa (mu = 0.699),
relaxation class 2, rho1000 = 2.5 %.  Loaded at t0 = 28 d, curing ends ts = 3 d,
interval 10000 d (240 000 h).
    phi   = phi(10028, 28)                         Annex B
    eps_cs = [eps_cd + eps_ca](10028) - [..](28)   3.1.4(6), Annex B.2
    d_pr  = sigma_pi * (3.29)                       3.3.2(7)
    sigma_c,QP = -(1300e3 + 1e3)/(Ac - Ap)          statics
    d_sigma_p = [eps_cs*Ep + 0.8*d_pr + (Ep/Ecm)*phi*sigma_c] /
                [1 + (Ep/Ecm)*(Ap/Ac)*(1 + 0.8*phi)]            (5.46), z_cp = 0
"""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from p16_annexB import phi_ref, ecd_ref, eca_ref, relax_ref
Ep, Ecm = 195000.0, 22000 * 4.8 ** 0.3
Ac, Ap, h0 = 90000.0, 1000.0, 150.0
phi = phi_ref(40, "N", 70, h0, 10028.0, 28.0)
ecs = (ecd_ref(40, "N", 70, h0, 10028.0, 3.0) + eca_ref(40, 10028.0)) - (ecd_ref(40, "N", 70, h0, 28.0, 3.0) + eca_ref(40, 28.0))
dpr = 1300.0 * relax_ref(2, 2.5, 1300.0 / 1860.0, 240000.0)
def loss(sig_c, Ac_):
    num = ecs * Ep + 0.8 * dpr + (Ep / Ecm) * phi * abs(sig_c)
    return num / (1 + (Ep / Ecm) * (Ap / Ac_) * (1 + 0.8 * phi))
HAND = dict(phi=phi, eps_cs=ecs, d_pr=dpr, d_sigma_net=loss(1301e3 / (Ac - Ap), Ac - Ap), d_sigma_gross=loss(1301e3 / Ac, Ac))
if __name__ == "__main__":
    import q02_interval as Q
    d, tl, res, ddb = Q.resolve()
    tr = res.losses_trace[3][0]
    print(f"phi            hand {phi:.4f}   gensec {tr.phi[0]:.4f}")
    print(f"eps_cs         hand {ecs*1e6:.1f}e-6   gensec (imposed zone strain incl. creep) {tr.eps_imp_zone[0][0]*1e6:.1f}e-6 ; phi*sigma_c/Ecm hand {phi*1301e3/89000/Ecm*1e6:.1f}e-6 -> shrinkage implied {(-tr.eps_imp_zone[0][0] - tr.phi[0]*abs(tr.sigma_c_tendon['P1'])/Ecm)*1e6:.1f}e-6")
    print(f"relaxation     hand {dpr:.2f} MPa (x0.8 = {0.8*dpr:.2f})   gensec {-tr.d_sigma_pr['P1']:.2f} MPa")
    print(f"sigma_c,QP     statics {-1301e3/89000:.3f} (net) / {-1301e3/90000:.3f} (gross)   gensec {tr.sigma_c_tendon['P1']:.3f} MPa")
    print(f"d_sigma_p      hand (5.46) {HAND['d_sigma_net']:.2f} (net Ac) / {HAND['d_sigma_gross']:.2f} (gross Ac)   gensec {-tr.d_sigma_p['P1']:.2f} MPa")
    print(f"               (5.46) fed with gensec's sigma_c: {loss(abs(tr.sigma_c_tendon['P1']), Ac - Ap):.2f}")
    # equilibrium after the interval: tendon force must equal concrete force (+1 kN)
    dsc = tr.d_sigma_zone[0][0]
    print(f"equilibrium of increments: d_sigma_c*(Ac-Ap) = {dsc*(Ac-Ap)/1e3:.2f} kN ; -d_sigma_p*Ap = {-tr.d_sigma_p['P1']*Ap/1e3:.2f} kN")
