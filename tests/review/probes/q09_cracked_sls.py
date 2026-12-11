"""Cracked service state, singly reinforced rectangle, against the reviewer's own
integration of the declared law.

b = 300, h = 500, As = 4 phi 20 = 1256.6 mm2 at 50 mm from the bottom (d = 450),
C30/37: fcm = 38, Ecm = 22000*(3.8)^0.3 = 32837 MPa, eps_c1 = 0.7*fcm^0.31 = 2.162 permil,
fctm = 0.3*30^(2/3) = 2.896 MPa.  Es = 200000.  N = 0, M = 100 kNm sagging (Mcr = fctm*bh^2/6 = 36 kNm).
Law: EN 1992-1-1 (3.14) in compression, sigma/fcm = (k*eta - eta^2)/(1 + (k-2)*eta),
k = 1.05*Ecm*eps_c1/fcm; tension linear Ecm*eps up to fctm, zero beyond (cracked).
Reference: bisection on the neutral axis with 20000 strips (reviewer's code below).
Classical linear cracked section (n = Es/Ecm = 6.09): x = 128.2 mm, sigma_c = 12.8 MPa,
sigma_s = 195.4 MPa -- quoted as an order-of-magnitude cross-check of the reference."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.optimize import fsolve
b, h, d, As, Es = 300.0, 500.0, 450.0, 4 * np.pi * 100.0, 200000.0
fcm = 38.0; Ecm = 22000 * (fcm / 10) ** 0.3; ec1 = 0.7 * fcm ** 0.31 * 1e-3; fctm = 0.3 * 30 ** (2 / 3)
k = 1.05 * Ecm * ec1 / fcm
def sig_c(e, tension=True):
    e = np.asarray(e, float); out = np.zeros_like(e)
    c = e < 0; eta = -e[c] / ec1
    out[c] = -fcm * (k * eta - eta ** 2) / (1 + (k - 2) * eta)
    if tension:
        t = (e >= 0) & (Ecm * e <= fctm); out[t] = Ecm * e[t]
    return out
ys = (np.arange(20000) + 0.5) * h / 20000; dA = b * h / 20000
def resid(p, M, tension):
    e_top, chi = p                       # strain at top (y = h), curvature
    e = e_top + chi * (h - ys)           # tension grows downwards
    s = sig_c(e, tension); es = e_top + chi * (h - 50.0); Fs = Es * es * As
    # steel displaces concrete
    Fs -= float(sig_c(np.array([es]), tension)[0]) * As
    N = np.sum(s) * dA + Fs
    Mm = np.sum(s * (ys - h / 2)) * dA + Fs * (50.0 - h / 2)   # GenSec sign: sagging negative
    return [N / 1e3, (Mm + M) / 1e6]
def reference(M=100e6, tension=True):
    e_top, chi = fsolve(resid, [-4e-4, 3e-6], args=(M, tension), xtol=1e-13)
    es = e_top + chi * (h - 50.0)
    return dict(sigma_c=float(sig_c(np.array([e_top]))[0]), sigma_s=Es * es, x=-e_top / chi, e_top=e_top, chi=chi)
Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 30, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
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
  - {name: G, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}
combinations:
  - name: S
    components: [{ref: G, factor: 1.0}]
    sls:
      %(moduli)s
      limits: {kind: characteristic, fyk: 500.0, decompression: false}
"""
if __name__ == "__main__":
    from gensec.solver.timeline_run import run_sls
    ref = reference()
    print(f"reference (own integration): x = {ref['x']:.1f} mm, sigma_c = {ref['sigma_c']:.3f} MPa, sigma_s = {ref['sigma_s']:.2f} MPa")
    for lab, mod in (("no moduli declared", "moduli: {}"), ("no 'moduli' key", "")):
        try:
            out = run_sls(gs.load(Y % {"moduli": mod}), n_points=30, biaxial=False)
            r = next(iter(out["combinations"][0]["points"].values())); st = r["stages"][-1]; c = st["concrete"]
            print(f"gensec [{lab}]: concrete [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa, rebars {sorted(set(round(e['sigma_MPa'], 2) for e in st['elements']))}, plane {st['plane']}, verified {r['verified']}")
        except Exception as e:
            print(f"gensec [{lab}]: refused: {type(e).__name__}: {str(e)[:400]}")
