"""Two-zone composite interval (q22) by hand, age-adjusted effective modulus method.

Zones: precast 300x600 (y 0..600, C45, loaded at 60 d), topping 300x200 (y 600..800, C30,
cast on the loaded precast, 7 d old at the start of the interval).  No reinforcement.
Start of interval: precast carries G1 alone (N = -900 kN applied at y = 400, Mx = -60 kNm):
    sigma0(y) = -5.0 - (150e6/5.4e9)*(y - 300)   [MPa]   ; topping stress-free.
Over the interval each zone i wants the free strain
    eps_free,i(y) = phi_i*sigma0_i(y)/E_i + eps_cs,i            (shortening negative)
and the section stays plane: d_eps(y) = a + b*(y - 400).  Age-adjusted modulus
    Ebar_i = E_i/(1 + chi*phi_i), chi = 0.8 ; d_sigma_i = Ebar_i*(d_eps - eps_free,i)
Equilibrium of the increments (no change of external load): sum d_sigma dA = 0, sum d_sigma (y-400) dA = 0.
phi and eps_cs: EN 1992-1-1 Annex B / 3.1.4 with the reviewer's functions (p16_annexB)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np
from p16_annexB import phi_ref, ecd_ref, eca_ref
# modulus at the age of loading, EN 1992-1-1 3.1.3(3) with 3.1.2(6), cement N (s = 0.25):
# E(t0) = Ecm * (exp(s*(1 - sqrt(28/t0))))^0.3 ; the creep coefficient is referred to it:
# phi' = phi_AnnexB * E(t0)/Ecm, so that phi'*sigma/E(t0) = phi_AnnexB*sigma/Ecm.
bcc = lambda t: np.exp(0.25 * (1 - np.sqrt(28.0 / t)))
E1 = 22000 * 5.3 ** 0.3 * bcc(60.0) ** 0.3; E2 = 22000 * 3.8 ** 0.3 * bcc(7.0) ** 0.3
def annexb(h01, h02):
    phi1 = phi_ref(45, "N", 70, h01, 10060.0, 60.0); phi2 = phi_ref(30, "N", 70, h02, 10007.0, 7.0)
    cs1 = (ecd_ref(45, "N", 70, h01, 10060.0, 3.0) + eca_ref(45, 10060.0)) - (ecd_ref(45, "N", 70, h01, 60.0, 3.0) + eca_ref(45, 60.0))
    cs2 = (ecd_ref(30, "N", 70, h02, 10007.0, 3.0) + eca_ref(30, 10007.0)) - (ecd_ref(30, "N", 70, h02, 7.0, 3.0) + eca_ref(30, 7.0))
    return phi1, phi2, cs1, cs2
def aaem(phi1, phi2, cs1, cs2, chi=0.8, s0=lambda y: -5.0 - (150e6 / 5.4e9) * (y - 300.0)):
    ys = (np.arange(8000) + 0.5) * 0.1; dA = 300 * 0.1
    z1 = ys < 600
    free = np.where(z1, phi1 * s0(ys) / E1 - cs1, -cs2)
    Eb = np.where(z1, E1 / (1 + chi * phi1), E2 / (1 + chi * phi2))
    A = np.array([[np.sum(Eb) * dA, np.sum(Eb * (ys - 400)) * dA], [np.sum(Eb * (ys - 400)) * dA, np.sum(Eb * (ys - 400) ** 2) * dA]])
    rhs = np.array([np.sum(Eb * free) * dA, np.sum(Eb * free * (ys - 400)) * dA])
    a, b = np.linalg.solve(A, rhs)
    ds = Eb * (a + b * (ys - 400) - free)
    g = lambda y: float(ds[np.argmin(abs(ys - y))])
    return dict(a=a, b=b, precast_bottom=g(0.05), precast_top=g(599.95), topping_bottom=g(600.05), topping_top=g(799.95))
if __name__ == "__main__":
    import q22_interval_composite as Q
    d, tl, res, ddb = Q.resolve(); tr = res.losses_trace[2][0]
    print("gensec phi:", tr.phi, "| eps_cs zone2 (= -eps_imp):", -tr.eps_imp_zone[1][0])
    for lab, h in (("zone alone (200, 120)", (200.0, 120.0)), ("composite 2Ac/u = 218 for both", (218.18, 218.18)), ("precast alone 200 / topping exposed 3 sides 60000*2/700 = 171", (200.0, 171.43))):
        p = annexb(*h); print(f"Annex B with h0 = {lab}: phi1' {p[0]*bcc(60.0)**0.3:.4f} phi2' {p[1]*bcc(7.0)**0.3:.4f} eps_cs1 {p[2]*1e6:.1f}e-6 eps_cs2 {p[3]*1e6:.1f}e-6")
    # AAEM with GenSec's own phi and shrinkage (isolates the mechanics from the choice of h0)
    cs1 = -tr.eps_imp_zone[0][0] - tr.phi[0] * abs(tr.sigma_zone0[0][0]) / E1; cs2 = -tr.eps_imp_zone[1][0]
    s0 = lambda y: tr.sigma_zone0[0][0] + tr.sigma_zone0[0][1] * (y - 400.0)
    h = aaem(tr.phi[0], tr.phi[1], cs1, cs2, s0=s0)
    u = tr.u; dz = tr.d_sigma_zone
    gz = lambda i, y: dz[i][0] + dz[i][1] * (y - 400.0)
    print(f"plane increment      hand a = {h['a']:.5e}, b = {h['b']:.5e} | gensec u = {u[0]:.5e}, {u[1]:.5e}")
    print(f"d_sigma precast  y=0   hand {h['precast_bottom']:+.3f}  gensec {gz(0, 0.0):+.3f} MPa ; y=600 hand {h['precast_top']:+.3f} gensec {gz(0, 600.0):+.3f}")
    print(f"d_sigma topping  y=600 hand {h['topping_bottom']:+.3f}  gensec {gz(1, 600.0):+.3f} MPa ; y=800 hand {h['topping_top']:+.3f} gensec {gz(1, 800.0):+.3f}")
    hs = aaem(tr.phi[0], tr.phi[1], cs1, cs2)
    print(f"same with the statical sigma0: precast y=0 {hs['precast_bottom']:+.3f}, y=600 {hs['precast_top']:+.3f}; topping y=600 {hs['topping_bottom']:+.3f}, y=800 {hs['topping_top']:+.3f}")
