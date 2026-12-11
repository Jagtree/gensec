"""Unbonded tendon in the ULS domain, by statics.
Plain square 300x300 (no rebars), concrete fcd = 0.85*30/1.5 = 17.0 MPa, no tension.
One centred tendon Ap = 1000 mm2, eps_pe = 0.005 (Ep = 195000 -> 975 MPa, P = 975 kN), bonded: false.
An unbonded tendon does not follow the section strain: its force is a constant
self-equilibrated action (conventional d_sigma_p = 0).  Statics at Mx = 0:
    largest external compression  N = -(fcd*(A - Ap) - P) = -(17*89000 - 975e3) = -538 kN  (duct deducted)
                                  N = -(17*90000 - 975e3) = -555 kN  (gross)
    largest external tension      N = +P = +975 kN (decompression of a no-tension section)
Same section with the tendon bonded: compression -(fcd*89000) + sigma_p(eps_pe-0.002..)*Ap ..., tension f_pd*Ap."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 60
  tendons:
    - {name: U1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.005, bonded: %(bonded)s, embedded: true}
demands:
  - {name: D, N_kN: -100.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""
for bonded in ("false", "true"):
    try:
        res, ctx = gs.verify(Y % {"bonded": bonded}, n_points=60)
        nm = ctx["nm_gen"]
        N = np.asarray(nm["N"], float); M = np.asarray(nm["M"], float)
        print(f"bonded: {bonded:5s}  domain N range [{N.min()/1e3:9.1f}, {N.max()/1e3:9.1f}] kN ; max |M| {np.abs(M).max()/1e6:.1f} kNm at N = {N[np.argmax(np.abs(M))]/1e3:.1f} kN ; keys {sorted(k for k in nm.keys())[:8]}")
    except Exception as e:
        print(f"bonded: {bonded}: {type(e).__name__}: {str(e)[:400]}")
