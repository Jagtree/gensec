"""A section with one column of fibres (GenericSection(n_grid_x=1), library use: no YAML route produces it):
the solver's one-dimensional path, the 2-D verification domain and its attained-moment check.
(1) RC strip 300x500 lumped on its axis: bars 4 phi 20 at y = 50, 2 phi 20 at y = 450 (all at x = 150), fcd = 17, fyd = 434.78:
    reviewer's M_Rd at N = -800 kN (RectRC) ; demand at 0.8 M_Rd -> equilibrium must integrate to the demand ;
    1.05 M_Rd -> not verified ; a demand with My = 40 kNm: the lumped section has no lever arm about y -> must not verify.
(2) Strand-only slab (R-12) lumped the same way: 2-D domain, attained-moment check active.
    Reviewer's M_Rd at N = +763.8 kN: 99.766 kNm.  Demands at 0.975, 0.983, 0.996 of it are attainable -> must verify;
    1.005 -> must not."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V, yaml, dataclasses
from ref_rc import Conc, Steel, RectRC
from gensec.solver import FiberSolver, NMDiagram, VerificationEngine
from gensec.geometry.geometry import GenericSection
from gensec.io_yaml import load_yaml
def lump(sec, ny):
    reb = [dataclasses.replace(r, x=sec.B / 2) if dataclasses.is_dataclass(r) else r for r in sec.rebars]
    ten = [dataclasses.replace(t, x=sec.B / 2) if dataclasses.is_dataclass(t) else t for t in getattr(sec, "tendons", [])]
    return GenericSection(polygon=sec.polygon, bulk_material=sec.bulk_material, rebars=reb, mesh_size=sec.H / ny, mesh_method="grid", n_grid_x=1, n_grid_y=ny, tendons=ten)
def engine(sec, n_points=200):
    sv = FiberSolver(sec); nmg = NMDiagram(sv); nm = nmg.generate(n_points=n_points)
    return sv, nmg, nm, VerificationEngine(nm, nmg, {}, n_points=n_points)
def case_rc():
    sec = lump(gs.load(V.Y)["section"], 100); sv, nmg, nm, eng = engine(sec, 120)
    st = Steel(500 / 1.15, eps_ud=0.01); ref = RectRC(300.0, 500.0, Conc(17.0), [(50.0, 4 * 314.159, st, 0.0), (450.0, 2 * 314.159, st, 0.0)])
    mr = max(ref.m_rd(-800e3, n_scan=n)[0] for n in (2500, 8000))
    return sec, sv, eng, mr
def case_slab():
    sec = lump(load_yaml("examples/example_strand_only_slab.yaml")["section"], 40); sv, nmg, nm, eng = engine(sec, 200)
    return sec, sv, eng, nmg
if __name__ == "__main__":
    sec, sv, eng, mr = case_rc()
    print(f"(1) n_fibers_x {sec.n_fibers_x}, domain ndim {eng.domain.ndim}, uniaxial {sv._is_uniaxial()} | reference M_Rd(-800 kN) = {mr/1e6:.3f} kNm")
    s = sv.solve_equilibrium(-800e3, -0.8 * mr, 0.0); r = sv.integrate(s["eps0"], s["chi_x"], s["chi_y"])
    print(f"    1-D solve: converged {s['converged']}; integrates to N {r[0]/1e3:.4f} kN, Mx {r[1]/1e6:.4f} kNm (demand -800, {-0.8*mr/1e6:.4f})")
    for dm in ((-800e3, -0.8 * mr, 40e6), (-5000e3, 0.0, 0.0)):
        s = sv.solve_equilibrium(*dm); print(f"    solve (N {dm[0]/1e3:.0f}, Mx {dm[1]/1e6:.1f}, My {dm[2]/1e6:.0f}): converged {s['converged']} reason {s.get('reason')}")
    res = eng.check_demands([{"name": "in", "N": -800e3, "Mx": -0.8 * mr, "My": 0.0}, {"name": "out", "N": -800e3, "Mx": -1.05 * mr, "My": 0.0}, {"name": "My40", "N": -800e3, "Mx": -0.8 * mr, "My": 40e6}])
    for x in res: print("    ", x["name"], {k: x[k] for k in x if k in ("inside", "verified", "eta_norm", "eta_norm_beta", "convexity_verdict")})
    sec, sv, eng, nmg = case_slab(); mref = 99.766e6
    print(f"(2) slab: n_fibers_x {sec.n_fibers_x}, domain ndim {eng.domain.ndim} | attained_moment(+763.8 kN, sagging) = {nmg.attained_moment(763.8e3, 'x', -1)/1e6:.3f} kNm | reference 99.766")
    res = eng.check_demands([{"name": f"{f:.3f}", "N": 763.8e3, "Mx": -f * mref, "My": 0.0} for f in (0.975, 0.983, 0.996, 1.005)])
    for x in res: print("    demand at", x["name"], "of M_Rd:", {k: (x[k] if k != "convexity_verdict" else x[k][:200]) for k in x if k in ("inside", "verified", "eta_norm_beta", "convexity_verdict")})
