"""Routines that no command of the package calls, checked directly.
(1) NMDiagram.measure_concavity on the strand-only slab of R-12 (hull 127.30 kNm against 126.66 attained at N = +400 kN:
    excess 0.64 kNm) and on an RC section with a convex domain (expected ~0).
(2) prestress_properties.delta_sigma_p_uls: EN 1992-1-1 5.10.8(2): 100 MPa.
(3) PrestressAction.from_force_uls: P_eff = 1.0e6 N on Ap = 1000 mm2 (1000 MPa) + 100 MPa -> 1100 MPa -> N = -1.1e6 N,
    Mx = -1.1e6*(y - y_ref) with y = 50, y_ref = 250 -> +2.2e8 N mm ; cap at f_pd = 1050 -> -1.05e6 N.
(4) solve_pretension_transfer, concentric strand in a 300x300 section (design law fcd = 17 MPa, parabola), eps_pe = 6e-3,
    Ap = 1000, Ep = 195000: reviewer's root of  Ap*Ep*(6e-3 + e) + (Ac - Ap)*sigma_c(e) = 0  on the common strain e."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
from scipy.optimize import brentq
from gensec.solver import FiberSolver, NMDiagram
from gensec.io_yaml import load_yaml
from gensec.materials.prestress_properties import delta_sigma_p_uls
from gensec.solver.section_state import PrestressAction
from gensec.solver.prestress_transfer import solve_pretension_transfer
YT = """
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
    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.006, bonded: true, embedded: true}
demands:
  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}
"""
def transfer():
    sec = gs.load(YT)["section"]; r = solve_pretension_transfer(sec)
    emb = bool(getattr(sec.tendons[0], "embedded", True)); Ac = 90000.0 - (1000.0 if emb else 0.0)
    sc = lambda e: -17.0 * (1 - (1 - e / -2e-3) ** 2) if e > -2e-3 else -17.0
    e = brentq(lambda e: 1000.0 * 195000.0 * (6e-3 + e) + Ac * sc(e), -2e-3, 0.0)
    return r, e, 195000.0 * (6e-3 + e), emb
if __name__ == "__main__":
    import v16_exports as V
    for lab, sec in (("strand-only slab (R-12)", load_yaml("examples/example_strand_only_slab.yaml")["section"]), ("RC 300x500", gs.load(V.Y)["section"])):
        rep = NMDiagram(FiberSolver(sec)).measure_concavity("x")
        print(f"(1) {lab}: max excess {rep.max_excess_M/1e6:.3f} kNm = {rep.max_excess_frac*100:.3f} % of M_ref {rep.M_ref/1e6:.1f} kNm at N = {None if rep.N_at is None else round(rep.N_at/1e3, 1)} kN side {rep.side} flagged {rep.flagged}")
    print("(2) delta_sigma_p_uls():", delta_sigma_p_uls(), "| NA='IT':", end=" ")
    try: print(delta_sigma_p_uls("IT"))
    except ValueError as e: print("refused")
    a = PrestressAction.from_force_uls(1.0e6, 150.0, 50.0, Ap=1000.0, delta_sigma_p=100.0, x_ref=150.0, y_ref=250.0)
    b = PrestressAction.from_force_uls(1.0e6, 150.0, 50.0, Ap=1000.0, delta_sigma_p=100.0, x_ref=150.0, y_ref=250.0, sigma_pd_cap=1050.0)
    print("(3) from_force_uls:", {k: getattr(a, k) for k in ("N", "Mx", "My") if hasattr(a, k)} or vars(a), "| capped:", {k: getattr(b, k) for k in ("N", "Mx", "My") if hasattr(b, k)})
    r, e, sp, emb = transfer()
    print(f"(4) transfer: gensec eps0 {r.eps0:.6e}, sigma_p {np.ravel(r.sigma_p)[0]:.3f} MPa, converged {r.converged} | reviewer eps {e:.6e}, sigma_p {sp:.3f} (tendon embedded: {emb})")
