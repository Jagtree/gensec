"""The 'domain not convex' verdict of the verification engine (never executed before) on the strand-only slab of R-12.
For each N the reviewer compares the convex hull of GenSec's own N-M cloud with NMDiagram.attained_moment (the engine's
own lower bound; R-12 checked it against the reviewer's integration at N = +400 kN: 126.66 kNm).  Where the hull exceeds
the attained moment, a demand placed between the two is not carried by any admissible state: it must not be verified."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, yaml
from gensec.solver import FiberSolver, NMDiagram
from gensec.io_yaml import load_yaml
SRC = "examples/example_strand_only_slab.yaml"
def gaps(n_points=200):
    sec = load_yaml(SRC)["section"]; nmg = NMDiagram(FiberSolver(sec)); nm = nmg.generate(n_points=n_points)
    N = np.asarray(nm["N"], float); M = np.asarray(nm.get("M", nm.get("Mx")), float); ok = np.isfinite(N) & np.isfinite(M); N, M = N[ok], M[ok]
    rows = []
    for Nq in np.linspace(N.min() * 0.9, N.max() * 0.95, 25):
        for side in (1, -1):
            lo, hi = gs.hull_m_at_n(N, M, Nq); hm = hi if side > 0 else -lo
            att = nmg.attained_moment(Nq, 'x', side)
            if att is not None: rows.append((Nq, side, hm, att, hm - att))
    return rows, float(np.abs(M).max())
def verdict(Nq, Mq):
    d = yaml.safe_load(open(SRC)); d["demands"] = [{"name": "T", "N_kN": float(Nq / 1e3), "Mx_kNm": float(Mq / 1e6), "My_kNm": 0.0}]
    for k in ("combinations", "envelopes", "construction_history"): d.pop(k, None)
    d.setdefault("output", {}).update({"generate_mx_my": False, "generate_3d_surface": False, "generate_moment_curvature": False})
    out, js, names, dd = gs.run_cli(yaml.safe_dump(d), extra=("--n-points", "200"))
    ds = js.get("demand_summary.json"); L = ds if isinstance(ds, list) else (ds or {}).get("demands", [])
    return (L[0] if L else None), out
if __name__ == "__main__":
    rows, Mref = gaps(); rows.sort(key=lambda r: -r[4])
    print(f"M_ref = {Mref/1e6:.2f} kNm | five largest (hull - attained):")
    for Nq, side, hm, att, g in rows[:5]: print(f"   N = {Nq/1e3:8.1f} kN side {side:+d}: hull {hm/1e6:.3f}, attained {att/1e6:.3f}, gap {g/1e6:.3f} kNm = {100*g/Mref:.2f} % of M_ref")
    Nq, side, hm, att, g = rows[0]
    for f in (0.25, 0.5, 0.9):
        Mq = side * (att + f * g); r, out = verdict(Nq, Mq)
        print(f"demand at N = {Nq/1e3:.1f} kN, M = {Mq/1e6:.3f} kNm ({f:.0%} of the gap above the attained moment):", {k: r[k] for k in r if k in ("inside", "verified", "eta_norm", "eta_norm_beta", "convexity_verdict")} if r else out[-300:])
    # independent reference at the same N (reviewer's integration, as in the R-12 test)
    from ref_rc import Conc, Steel, RectRC
    tend = Steel(1600 / 1.15, Es=195000.0, eps_ud=0.9 * 0.035, k=1860 / 1600, eps_uk=0.035, compression=False)
    ref = RectRC(1200.0, 200.0, Conc(30.0), [(40.0, 700.0, tend, 0.006)])
    mr = max(ref.m_rd(Nq, n_scan=n)[0] for n in (2500, 12000)) / 1e6
    print(f"reviewer's largest sagging moment at N = {Nq/1e3:.1f} kN: {mr:.3f} kNm (GenSec attained {att/1e6:.3f}, hull {hm/1e6:.3f})")
    r, out = verdict(Nq, side * (att + 0.9 * g))
    print("domain used by the run:", [l.strip()[:110] for l in out.splitlines() if "biaxial" in l.lower() or "3-D" in l or "3D" in l or "uniaxial" in l.lower()][:4])
