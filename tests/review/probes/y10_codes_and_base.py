"""(1) The casting datum of the two-stage composite (p30) under each code key: which modulus the datum is computed with
    when the material declares none, per code:  EN 1992-1-1 Table 3.1  E_cm = 22000*(f_cm/10)^0.3 ;
    ACI 318-19 19.2.2.1(b)  E_c = 4700*sqrt(f'c) MPa ; NTC 2018 11.2.10.3 = EN formula ; `custom`: must be declared.
    Printed: the datum and the SLS end stresses (precast +9.153 / -7.532, topping -1.688 / -3.174 by hand with the
    declared SLS moduli; R-16 already documents the difference caused by the datum modulus under ec2).
(2) Extension points of materials.base.Material: a subclass that defines only stress() -> stress_array, tangent and
    tangent_array are derived numerically: checked on sigma = 1000*eps + 2e5*eps^2 (tangent 1000 + 4e5*eps)."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import p30_two_stage_composite as P30, y09_timeline_rest as Y9
from gensec.materials.base import Material
def per_code(code):
    y = P30.Y.replace("code: ec2", f"code: {code}", 1)
    if code == "ntc18":
        y = y.replace("{type: concrete, ", "{type: concrete, thin_cast_in_place: false, ")
    tl, res = Y9.resolve(gs.load(y)); dat = res.datums
    key = next(k for k in (dat if isinstance(dat, dict) else range(len(dat))) if dat[k] is not None and np.any(np.asarray(dat[k]) != 0))
    return tuple(float(v) for v in np.ravel(dat[key])), Y9.sls_end(y)
if __name__ == "__main__":
    print("code line of the case:", [l for l in P30.Y.splitlines() if l.startswith("code:")], "| concrete lines:", [l.strip()[:150] for l in P30.Y.splitlines() if "type: concrete" in l])
    for code in ("ec2", "ntc18", "aci318-19", "custom"):
        try:
            dat, s = per_code(code); print(f"(1) code {code:10s}: datum eps0 {dat[0]:.6e} chi_x {dat[1]:.6e} | stresses at y = 5, 595, 605, 795: {s}")
        except Exception as ex: print(f"(1) code {code:10s}: refused: {str(ex)[:260]}")
    class Quad(Material):
        eps_min, eps_max = -0.01, 0.01
        def stress(self, eps): return 1000.0 * eps + 2e5 * eps * eps
    try:
        m = Quad(); e = np.array([-0.004, 0.0, 0.003])
        print("(2) stress_array", np.asarray(m.stress_array(e)).tolist(), "hand", (1000 * e + 2e5 * e * e).tolist())
        print("    tangent(0.003)", float(m.tangent(0.003)), "hand", 1000 + 4e5 * 0.003, "| tangent_array", np.round(np.asarray(m.tangent_array(e)), 3).tolist(), "hand", (1000 + 4e5 * e).tolist())
    except Exception as ex: print("(2)", type(ex).__name__, str(ex)[:300])
    # (3) ACI-admissible concretes in the same two-stage case: precast f'c = 45, topping f'c = 30
    #     E_c = 4700*sqrt(f'c): 31528 and 25743 MPa ; EN: 36283 and 32837.  The datum is the precast plane at casting under
    #     Mx = -90 kNm: curvature = M/(E*I) with I = 300*600^3/12 = 5.4e9 -> chi = 90e6/(E*5.4e9): EN 4.5935e-7 ; ACI 5.2863e-7
    #     (GenSec's datum is the negated plane: positive numbers.)
    y = P30.Y[:P30.Y.index("    sls:")].replace("code: ec2", "code: aci318-19", 1).replace("gamma_c: 1.5", "gamma_c: 1.0").replace("eps_cu2: -0.0035", "eps_cu2: -0.003")
    try:
        tl, res = Y9.resolve(gs.load(y)); dat = res.datums
        key = next(k for k in (dat if isinstance(dat, dict) else range(len(dat))) if dat[k] is not None and np.any(np.asarray(dat[k]) != 0))
        d = [float(v) for v in np.ravel(dat[key])]
        print(f"(3) aci318-19 with admissible concretes: datum chi_x = {d[1]:.6e} | by hand: with 4700*sqrt(45) -> {90e6/(4700*45**0.5*5.4e9):.6e} ; with the EN E_cm -> {90e6/(22000*5.3**0.3*5.4e9):.6e}")
    except Exception as ex: print(f"(3) refused: {str(ex)[:400]}")
