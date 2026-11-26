"""Direct checks of two internal helpers.
(1) sls._snap_to_isostrain(region, e0, ex, ey, e_b, interpolated): the point of the line e0 + ex*x + ey*y = e_b,
    inside `region`, nearest to `interpolated`.  Hand cases on the rectangle [0,300]x[0,500]:
    a) e = -1e-3 + 4e-6*y, e_b = 0     -> line y = 250 ; nearest to (120, 260) -> (120, 250)
    b) same, target outside (400, 100)  -> clipped to the region: (300, 250)
    c) e = 1e-6*x + 1e-6*y - 4e-4, e_b = 0 -> line x + y = 400 ; nearest to (0, 0) -> (200, 200)
    d) e_b not reached inside the region (line y = 900) -> None ;  e) zero gradient -> None
(2) posttension._solve_bonded_admissible(solver, demand, seed): a converged AND admissible equilibrium, or a refusal.
    Section 300x500, 8 phi 20, fcd 17: demand inside (-800 kN, -150 kNm) -> the returned plane integrates to the demand;
    demand outside (-800 kN, -600 kNm; M_Rd ~ 314 kNm) -> ValueError."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
from shapely.geometry import box
from gensec.solver.sls import _snap_to_isostrain
from gensec.solver.posttension import _solve_bonded_admissible
from gensec.solver import FiberSolver
R = box(0, 0, 300, 500)
def snap_cases():
    return [("a", _snap_to_isostrain(R, -1e-3, 0.0, 4e-6, 0.0, (120, 260)), (120, 250)),
            ("b", _snap_to_isostrain(R, -1e-3, 0.0, 4e-6, 0.0, (400, 100)), (300, 250)),
            ("c", _snap_to_isostrain(R, -4e-4, 1e-6, 1e-6, 0.0, (0, 0)), (200, 200)),
            ("d", _snap_to_isostrain(R, -1e-3, 0.0, 4e-6, 2.6e-3, (120, 260)), None),
            ("e", _snap_to_isostrain(R, -1e-3, 0.0, 0.0, 0.0, (120, 260)), None)]
def solver():
    import v12_custom_pivot as V
    return FiberSolver(gs.load(V.Y("ec2", ""))["section"])
if __name__ == "__main__":
    for lab, got, exp in snap_cases():
        print(f"snap {lab}: got {None if got is None else tuple(round(float(v), 6) for v in got)} | hand {exp}")
    sv = solver()
    for dem in ((-800e3, -150e6, 0.0), (-800e3, -600e6, 0.0)):
        for seed in ((0.0, 0.0, 0.0), (-5e-4, -3e-6, 0.0), (5e-3, 1e-4, 0.0)):
            try:
                s = _solve_bonded_admissible(sv, dem, seed)
                r = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])
                print(f"demand ({dem[0]/1e3:.0f}, {dem[1]/1e6:.0f}) seed {seed}: plane ({s['eps0']:.5e}, {s['chi_x']:.5e}) -> N {r[0]/1e3:.3f} kN, Mx {r[1]/1e6:.3f} kNm")
            except ValueError as e:
                print(f"demand ({dem[0]/1e3:.0f}, {dem[1]/1e6:.0f}) seed {seed}: refused: {str(e)[:80]}")
