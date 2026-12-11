"""Moment-curvature at fixed N against the reviewer's own integration.

rect 300x500, 4 phi 20 (1256.64 mm2) at y = 50 (d = 450); fcd = 0.85*30/1.5 = 17.0 MPa, parabola-rectangle
(eps_c2 = 2, eps_cu2 = 3.5 permil), no tension; steel fyd = 391.30 MPa, Es = 200000, no hardening, eps_su = 10 permil.
Hand, N = 0, sagging:
  ultimate: T = 491.7 kN -> x = T/(0.8095*17*300) = 119.1 mm; eps_s = 3.5*(450-119.1)/119.1 = 9.72 permil < 10
            chi_u = 3.5e-3/119.1 = 2.939e-5 1/mm ; M_u = 491.7e3*(450 - 0.416*119.1) = 196.9 kNm
  yield:    eps_s = 1.9565 permil; neutral axis from equilibrium (reviewer's solver below)
Reference curve: for each curvature, eps0 solved for N by bisection on 5000 strips; steel displaces concrete."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.optimize import brentq
b, h, As, Es, fyd, fcd = 300.0, 500.0, 4 * np.pi * 100, 200000.0, 450 / 1.15, 17.0
ys = (np.arange(5000) + 0.5) * h / 5000; dA = b * h / 5000
def conc(e):
    e = np.asarray(e, float); s = np.zeros_like(e); c = e < 0
    x = np.minimum(-e[c] / 0.002, 1.0); s[c] = -fcd * (1 - (1 - x) ** 2); return s
def NM(e0, chi):                      # eps = e0 + chi*(y - 250); sagging = bottom tension = chi < 0
    e = e0 + chi * (ys - 250.0); s = conc(e)
    es = e0 + chi * (50.0 - 250.0); F = (np.clip(Es * es, -fyd, fyd) - float(conc(np.array([es]))[0])) * As
    return np.sum(s) * dA + F, np.sum(s * (ys - 250.0)) * dA + F * (50.0 - 250.0), es, e0 + chi * 250.0
def ref_M(chi, N=0.0):
    e0 = brentq(lambda e: NM(e, chi)[0] - N, -3e-2, 1e-1, xtol=1e-15)
    return NM(e0, chi) + (e0,)
Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  steel: {type: steel, fyk: 450.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
section:
  B: 300
  H: 500
  bulk_material: conc
  n_fibers_y: 250
  rebars:
    - {name: A1, x: 50,  y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}
    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}
demands:
  - {name: D, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}
"""
if __name__ == "__main__":
    res0, ctx = gs.verify(Y, n_points=60)
    nmg = ctx["nm_gen"]
    for N in (0.0, -600e3):
        mc = nmg.generate_moment_curvature(N)
        if N == 0.0:
            print("keys:", {k: (np.asarray(v).shape if hasattr(v, "__len__") and not isinstance(v, (str, dict)) else v) for k, v in mc.items()})
        chi = np.asarray(mc["chi"], float); M = np.asarray(mc["M"], float)
        print(f"N = {N/1e3:.0f} kN: {len(chi)} points, chi range [{chi.min():.3e}, {chi.max():.3e}], M range [{M.min()/1e6:.1f}, {M.max()/1e6:.1f}] kNm")
        worst = 0.0
        for i in np.linspace(1, len(chi) - 1, 12).astype(int):
            if abs(chi[i]) < 1e-9: continue
            r = ref_M(-abs(chi[i]), N) if M[i] < 0 else ref_M(-abs(chi[i]), N)
            worst = max(worst, abs(abs(M[i]) - abs(r[1])) / max(abs(r[1]), 1.0))
        print(f"   largest relative difference to the reference curve at 12 sampled curvatures: {worst:.2e}")
        for k in ("chi_y", "M_y", "chi_u", "M_u", "ductility", "mu", "yield", "ultimate", "first_yield", "failure"):
            if k in mc: print("   ", k, "=", mc[k])
    # reference yield and ultimate at N = 0
    cy = brentq(lambda c: ref_M(c)[2] - fyd / Es, -1e-5, -1e-7); ry = ref_M(cy)
    cu = brentq(lambda c: ref_M(c)[3] + 0.0035, -6e-5, -1e-6); ru = ref_M(cu)
    print(f"reference N=0: yield chi = {abs(cy):.4e}, M = {abs(ry[1])/1e6:.2f} kNm | ultimate chi = {abs(cu):.4e}, M = {abs(ru[1])/1e6:.2f} kNm, eps_s = {ru[2]*1e3:.2f} permil | ductility chi_u/chi_y = {cu/cy:.3f}")
