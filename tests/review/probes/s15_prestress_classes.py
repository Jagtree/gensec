"""Design diagram of every tabulated prestressing-steel class, EN 1992-1-1 3.3.6 (Fig. 3.10), gamma_s = 1.15:
  f_pd = f_p0.1k/gamma_s ; inclined branch through (f_pd/E_p, f_pd) and (eps_uk, f_pk/gamma_s), limited at eps_ud = 0.9 eps_uk ;
  horizontal branch: f_pd without strain limit (3.3.6(7)).
Tabulated class values against prEN 10138-3 (strand, as quoted by producers' data sheets: Y1860S7 15.2 mm,
139 mm2: Fm = 259 kN, Fp0.1 = 228 kN -> 1640 MPa; Y1770S7: 216 kN -> 1554 MPa; Y1960S7: 242 kN -> 1741 MPa)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.materials.prestress_properties import PrestressClassData
PREN = {"Y1770S7": 216e3 / 139, "Y1860S7": 228e3 / 139, "Y1960S7": 242e3 / 139}
for cls, d in PrestressClassData.items():
    y = f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}}
  strand: {{type: prestressing_steel_ec2, class: {cls}, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 30
  tendons:
    - {{name: S1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.005, bonded: true, embedded: true}}
demands:
  - {{name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}}
"""
    m = gs.load(y)["section"].tendons[0].material
    fpd = d.f_p01k / 1.15; eel = fpd / d.Ep; eud = 0.9 * d.eps_uk
    hand_ud = fpd + (d.f_pk / 1.15 - fpd) * (eud - eel) / (d.eps_uk - eel)
    got = [float(m.stress(e)) for e in (0.5 * eel, eel, eud)]
    extra = f" | prEN 10138-3 f_p0.1k = {PREN[cls]:.0f} MPa (tabulated/prEN = {d.f_p01k/PREN[cls]:.3f})" if cls in PREN else ""
    print(f"{cls:8s} table f_p0.1k {d.f_p01k:.0f} f_pk {d.f_pk:.0f} ratio {d.f_p01k/d.f_pk:.3f} Ep {d.Ep:.0f} | sigma(0.5 eel, eel, eps_ud) gensec {got[0]:.2f} {got[1]:.2f} {got[2]:.2f} | hand {0.5*fpd:.2f} {fpd:.2f} {hand_ud:.2f} | eps_max {m.eps_max:.5f} (hand {eud:.5f}){extra}")
