"""Ideal (transformed) section properties with a reinforcement declared `embedded: false` (it displaces no concrete:
external plate, strand outside the outline, bar in a duct).
300x500, E_c = 30000 (declared), one element As = 2000 mm2, E = 200000 at y = 50, x = 150.  n = 6.667.
  embedded     : A_id = 150000 + (n-1)*2000 = 161333.3 mm2 ; y_G = (150000*250 + 11333.3*50)/161333.3 = 235.95 mm
  not embedded : A_id = 150000 + n*2000     = 163333.3 mm2 ; y_G = (150000*250 + 13333.3*50)/163333.3 = 233.67 mm"""
import sys, os, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
def Y(emb):
    return f"""
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 30000.0}}
  steel: {{type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}}
section:
  B: 300
  H: 500
  bulk_material: conc
  n_fibers_y: 100
  rebars:
    - {{name: A1, x: 150, y: 50, As: 2000.0, material: steel, embedded: {emb}}}
demands:
  - {{name: D, N_kN: -100.0, Mx_kNm: 0.0, My_kNm: 0.0}}
"""
def get(p, *names):
    for n in names:
        if isinstance(p, dict) and n in p: return p[n]
        if hasattr(p, n): return getattr(p, n)
    return None
for emb in ("true", "false"):
    sec = gs.load(Y(emb))["section"]
    p = sec.ideal_gross_properties
    keys = list(p.keys()) if isinstance(p, dict) else [k for k in dir(p) if not k.startswith("_")]
    A = get(p, "area", "A", "A_id"); yg = get(p, "yg", "y_g", "y_G", "cy", "centroid_y")
    if A is None: print(keys)
    print(f"embedded: {emb:5s}: ideal area = {A} | centroid y = {yg if yg is not None else get(p, 'centroid')}")
    if emb == "true": print("    available:", keys[:40])
print("hand: embedded 161333.3 / 235.95 ; not embedded 163333.3 / 233.67")

# --- bonded tendon instead of the bar: Ap = 2000 mm2, Ep = 195000 at y = 50 (n = 6.5):
#     A_id = 150000 + 5.5*2000 = 161000 mm2 ; y_G = (150000*250 + 11000*50)/161000 = 236.34 mm
import q02_interval as Q, re
strand = next(l for l in Q.Y.splitlines() if l.strip().startswith("strand:")).replace("%(wic)s", "false")
YT = Y("true").replace("  steel:", strand + "\n  steel:")
YT = re.sub(r"  rebars:\n.*\n", "  tendons:\n    - {name: P1, y: 50, x: 150, Ap: 2000, material: strand, eps_pe: 0.005, bonded: true, embedded: true}\n", YT)
try:
    sec = gs.load(YT)["section"]; p = sec.ideal_gross_properties
    print(f"bonded tendon only : ideal area = {get(p, 'area')} | centroid y = {get(p, 'yg', 'y_g', 'cy', 'centroid_y', 'centroid')}   (hand 161000 / 236.34)")
except Exception as e:
    print("tendon case:", type(e).__name__, str(e)[:300])
