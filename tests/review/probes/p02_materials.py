"""EC2 Table 3.1 values (independent table typed from EN 1992-1-1:2004
Table 3.1) vs gensec.materials.fben2; NTC route for class concrete."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.materials import fben2
# fck: (fcm, fctm, Ecm[GPa], eps_c1, eps_cu1, eps_c2, eps_cu2, n, eps_c3, eps_cu3)  [permille]
T31 = {
 12:(20,1.6,27,1.8,3.5,2.0,3.5,2.0,1.75,3.5), 16:(24,1.9,29,1.9,3.5,2.0,3.5,2.0,1.75,3.5),
 20:(28,2.2,30,2.0,3.5,2.0,3.5,2.0,1.75,3.5), 25:(33,2.6,31,2.1,3.5,2.0,3.5,2.0,1.75,3.5),
 30:(38,2.9,33,2.2,3.5,2.0,3.5,2.0,1.75,3.5), 35:(43,3.2,34,2.25,3.5,2.0,3.5,2.0,1.75,3.5),
 40:(48,3.5,35,2.3,3.5,2.0,3.5,2.0,1.75,3.5), 45:(53,3.8,36,2.4,3.5,2.0,3.5,2.0,1.75,3.5),
 50:(58,4.1,37,2.45,3.5,2.0,3.5,2.0,1.75,3.5), 55:(63,4.2,38,2.5,3.2,2.2,3.1,1.75,1.8,3.1),
 60:(68,4.4,39,2.6,3.0,2.3,2.9,1.6,1.9,2.9), 70:(78,4.6,41,2.7,2.8,2.4,2.7,1.45,2.0,2.7),
 80:(88,4.8,42,2.8,2.8,2.5,2.6,1.4,2.2,2.6), 90:(98,5.0,44,2.8,2.8,2.6,2.6,1.4,2.3,2.6)}
worst=0
for fck,row in T31.items():
    p=fben2(fck,ls='F',loadtype='slow',TypeConc='N',NA='EC2',time=28,fck_age=28)
    got=(p.fcm,p.fctm,p.ecm/1e3,p.eps_c1*1e3,p.eps_cu1*1e3,p.eps_c2*1e3,p.eps_cu2*1e3,p.n_exp,p.eps_c3*1e3,p.eps_cu3*1e3)
    tol=(0.5,0.05,0.5,0.05,0.05,0.05,0.05,0.03,0.05,0.05)   # table rounding
    bad=[(i,g,r) for i,(g,r,t) in enumerate(zip(got,row,tol)) if abs(g-r)>t]
    print(fck, "OK" if not bad else f"MISMATCH {bad}", f"fcd={p.fcd:.3f} gamma_c={p.gamma_c} acc={p.alpha_cc}")
# NTC route
for code,NA in (("ntc18","EC2"),("ntc18","French"),("ec2","EC2"),("ntc18","NTC"),("ntc18","Italian")):
    y=f"""
code: {code}
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c: {{type: concrete_ec2_gen1, class: C25/30, ls: F, loadtype: slow, TypeConc: N, NA: {NA}, time: 28, fck_age: 28, enable_tension: false{', thin_cast_in_place: false' if code == 'ntc18' else ''}}}
  s: {{type: steel, fyk: 450, gamma_s: 1.15, Es: 200000, k_hardening: 1.0, eps_su: 0.0675, eps_uk: 0.0675, works_in_compression: true}}
section:
  B: 300
  H: 500
  bulk_material: c
  n_fibers_y: 50
  rebars:
    - {{y: 40, x: 150, As: 600, material: s, embedded: true}}
demands:
  - {{name: D, N_kN: 0, Mx_kNm: 10, My_kNm: 0}}
"""
    try:
        d=gs.load(y); c=d["section"].bulk_material
        print(f"code={code} NA={NA}: accepted, fcd={c.fcd:.3f} MPa, klt={c.long_term_reduction_factor}, gamma_c={c.gamma_c}")
    except Exception as e:
        print(f"code={code} NA={NA}: refused: {str(e)[:160]}")
