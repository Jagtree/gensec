"""(1) Plastic modulus of a homogenised section with bars (api.inspect path): 300x500, E_c = 30000, bars 1000 mm2 at
    y = 50 and y = 450 (x = 150), E_s = 200000, embedded: weight (n - 1) = 5.6667.
      Z_x = 300*500^2/4 + 2*5.6667*1000*200 = 1.8750e7 + 2.2667e6 = 2.10167e7 mm3
      Z_y = 500*300^2/4 + 0 (bars on the axis)                   = 1.1250e7 mm3
    Unsymmetric: bottom bar only -> A_id = 150000 + 5666.7; PNA: 300*y + 5666.7 = 155666.7/2 -> y = 240.556 mm
      Z_x = 300*240.556^2/2 + 5666.7*(240.556-50) + 300*259.444^2/2 = 8.6800e6 + 1.0798e6 + 1.00967e7 = 1.98565e7 mm3
(2) Uncalled EN laws in ec2_properties: en2pr (parabola-rectangle) and en2sargin (3.14) on C30 at hand values:
      en2sargin: fcm = 38, eps_c1 = 2.2e-3 (table: 0.7*38^0.31 = 2.162e-3), Ecm = 32837 -> k = 1.05*Ecm*eps_c1/fcm ;
      at eta = 1 the stress is fcm by construction."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v19_ideal_props_external as V19
from gensec import api
from gensec.materials import ec2_properties as P
def props(y): return api.inspect(yaml_text=y).properties
if __name__ == "__main__":
    two = V19.Y("true").replace("    - {name: A1, x: 150, y: 50, As: 2000.0, material: steel, embedded: true}", "    - {name: A1, x: 150, y: 50, As: 1000.0, material: steel, embedded: true}\n    - {name: A2, x: 150, y: 450, As: 1000.0, material: steel, embedded: true}")
    one = V19.Y("true").replace("As: 2000.0", "As: 1000.0")
    for lab, y, hand in (("two bars", two, (2.10167e7, 1.1250e7)), ("bottom bar only", one, (1.98565e7, None))):
        p = props(y); print(f"(1) {lab}: Z_x = {p.Z_x:.5e} (hand {hand[0]:.5e}) | Z_y = {p.Z_y:.5e} (hand {hand[1]})")
    c = P.fben2(fck=30, ls="F", loadtype="slow", TypeConc="R", NA="French", time=28, fck_age=28)
    print("(2) constants: fcm", c.fcm, "eps_c1", c.eps_c1, "ecm", round(c.ecm, 1), "eps_cu1", c.eps_cu1, "fcd", round(c.fcd, 3), "eps_c2", c.eps_c2, "eps_cu2", c.eps_cu2)
    for fn, arg in ((P.en2sargin, c.eps_c1), (P.en2sargin, 0.5 * c.eps_c1), (P.en2pr, c.eps_c2), (P.en2pr, 0.5 * c.eps_c2), (P.en2pr, np.float64(0.5 * c.eps_c2)), (P.en2pr, np.array([0.5 * c.eps_c2]))):
        try: print(f"    {fn.__name__}({arg!r}) = {fn(arg, c)}")
        except Exception as ex: print(f"    {fn.__name__}({arg!r}): {type(ex).__name__}: {str(ex)[:120]}")
    k = 1.05 * c.ecm * abs(c.eps_c1) / c.fcm; print(f"    hand: sargin at eta = 0.5: fcm*(k*0.5 - 0.25)/(1 + (k-2)*0.5) = {c.fcm*(k*0.5-0.25)/(1+(k-2)*0.5):.4f} ; parabola at half eps_c2: 0.75*fcd = {0.75*c.fcd:.4f}")
