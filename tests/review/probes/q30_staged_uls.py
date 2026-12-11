"""Per-stage ULS domain of a staged composite section against the reviewer's own
brute-force domain.

Section 300 x 800, plain concrete (no steel), two zones of the same concrete
(fck = 30: fcd = 0.85*30/1.5 = 17.0 MPa, parabola-rectangle n = 2, eps_c2 = -2.0, eps_cu2 = -3.5 permil,
no tension): precast y 0..600, topping y 600..800 cast later.
Stage 1 (precast alone): N1 = -1477.7 kN at the precast centroid (Mx = +147.77 kNm about y = 400).
Cast of the topping with `datum: auto`: GenSec stores the datum plane; the topping's own strain is
plane + datum (read from the resolution, not assumed).
Reference domain at the point after the cast: all planes eps(y) = e0 + chi*(y - 400) such that the own
strain of every zone is >= eps_cu2 everywhere; resultants integrated with the reviewer's law on 4000
strips; convex hull.  Compared on M_Rd at fixed N in the bending-governed range, where the
pure-compression pivot plays no role."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from scipy.spatial import ConvexHull
from gensec.solver.timeline import ConstructionTimeline, _state_solver
from gensec.solver.section_state import StagedDomainManager
CONC = "{type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}"
Y = f"""
code: ec2
schema_version: 1
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c1: {CONC}
  c2: {CONC}
section:
  shape: rect
  params: {{B: 300, H: 800}}
  bulk_material: c1
  mesh_size: 10
  material_zones:
    - shape: custom
      name: topping
      material: c2
      params:
        exterior: [[0, 600], [300, 600], [300, 800], [0, 800]]
  mesh_method: grid
demands:
  - {{name: G1, N_kN: -1477.7, Mx_kNm: 147.77, My_kNm: 0.0}}
construction_history:
  - load:  {{demand: G1}}
  - cast:  {{zone: topping, datum: auto}}
  - point: after_cast
combinations:
  - name: C
    at: after_cast
    history_factors: {{G1: 1.0}}
    components: []
"""
fcd = 17.0
def law(e):
    e = np.asarray(e, float); s = np.zeros_like(e)
    c = e < 0; x = np.minimum(-e[c] / 0.002, 1.0); s[c] = -fcd * (1 - (1 - x) ** 2); return s
ys = (np.arange(4000) + 0.5) * 0.2; dA = 300 * 0.2; top = ys > 600
def reference(datum):
    d0, d1 = datum                                   # topping own strain = plane + d0 + d1*(y-400)
    pts = []
    for chi in np.linspace(-4e-5, 4e-5, 801):
        for e0 in np.linspace(-6e-3, 6e-3, 601):
            e = e0 + chi * (ys - 400.0)
            em = np.where(top, e + d0 + d1 * (ys - 400.0), e)
            if em.min() < -0.0035 - 1e-12: continue
            s = law(em); pts.append((np.sum(s) * dA, np.sum(s * (ys - 400.0)) * dA))
    return np.array(pts)
def m_at(pts, N):
    h = ConvexHull(pts); v = pts[h.vertices]; out = []
    for i in range(len(v)):
        a, b = v[i], v[(i + 1) % len(v)]
        if (a[0] - N) * (b[0] - N) <= 0 and a[0] != b[0]:
            out.append(a[1] + (b[1] - a[1]) * (N - a[0]) / (b[0] - a[0]))
    return min(out), max(out)
if __name__ == "__main__":
    d = gs.load(Y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history']); res = tl.resolve(sec, ddb)
    print("datum stored:", res.datums, "| hand (linear Ecm = 32837): precast strain -1477.7e3/(32837*180000) = -2.5000e-4, uniform")
    mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 200})
    (point, stages, inactive), = tl.compile_combination(d["combinations"][0], res, sec, ddb)
    states, hashes, bundles, deact = mgr.resolve_stages(stages)
    b = bundles[-1]
    print("bundle:", type(b).__name__, [a for a in dir(b) if not a.startswith("_")][:30] if not isinstance(b, dict) else list(b.keys()))
    nm = b.nm_gen
    print("nm_gen keys:", list(nm.keys()) if isinstance(nm, dict) else type(nm))
    cl = b.cloud
    print("cloud:", type(cl).__name__, (list(cl.keys()) if isinstance(cl, dict) else [a for a in dir(cl) if not a.startswith("_")][:20]))
    N = np.asarray(cl["N"], float); M = np.asarray(cl["M"] if "M" in cl else cl["Mx"], float)
    g = np.column_stack([N, M])
    ref = reference(res.datums[1][:2])
    ref0 = reference((0.0, 0.0))
    print(f"N range: gensec [{N.min()/1e3:.1f}, {N.max()/1e3:.1f}] kN ; reference [{ref[:,0].min()/1e3:.1f}, {ref[:,0].max()/1e3:.1f}] ; monolithic (no datum) [{ref0[:,0].min()/1e3:.1f}, {ref0[:,0].max()/1e3:.1f}]")
    print("   N [kN] | M_Rd min/max [kNm]: gensec staged | reference staged | reference monolithic")
    for Nq in (-500e3, -1000e3, -2000e3, -3000e3):
        a, r_, m0 = m_at(g, Nq), m_at(ref, Nq), m_at(ref0, Nq)
        print(f"   {Nq/1e3:7.0f} | {a[0]/1e6:8.1f} {a[1]/1e6:8.1f} | {r_[0]/1e6:8.1f} {r_[1]/1e6:8.1f} | {m0[0]/1e6:8.1f} {m0[1]/1e6:8.1f}")
