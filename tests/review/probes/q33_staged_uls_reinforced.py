"""Staged ULS domain with reinforcement, against the reviewer's brute-force domain.

Section of q30 (300x800, precast 0..600, topping 600..800, fcd = 17, no tension) plus 4 phi 20
(1256.6 mm2) at y = 50 in the precast: fyd = 450/1.15 = 391.3 MPa, Es = 200000, no hardening,
eps_su = 10 permil.  Stage 1: N = -1477.7 kN on the precast alone (uniform -0.25 permil, linear Ecm);
topping cast stress-free (own strain = plane + 0.25 permil).  Hand check of the order of magnitude at
N = 0, sagging: T = 1256.6*391.3 = 491.7 kN, x = 491.7e3/(0.8095*300*17) = 119 mm,
M = 491.7e3*(750 - 0.416*119) = 344 kNm (steel strain limit not considered)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs, q30_staged_uls as Q
from gensec.solver.timeline import ConstructionTimeline
from gensec.solver.section_state import StagedDomainManager
As, fyd, Es, esu = 4 * np.pi * 100.0, 450 / 1.15, 200000.0, 0.01
Y = Q.Y.replace("  c2: ", "  steel: {type: steel, fyk: 450.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}\n  c2: ", 1)
Y = Y.replace("  material_zones:", "  rebars:\n    - {name: A1, x: 50, y: 50, diameter: 20, material: steel, embedded: true}\n    - {name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}\n    - {name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}\n    - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}\n  material_zones:", 1)
def reference(d0):
    ys, dA, top = Q.ys, Q.dA, Q.top; pts = []
    for chi in np.linspace(-6e-5, 6e-5, 1201):
        for e0 in np.linspace(-8e-3, 12e-3, 801):
            e = e0 + chi * (ys - 400.0); em = np.where(top, e + d0, e)
            es = e0 + chi * (50.0 - 400.0)
            if em.min() < -0.0035 - 1e-12 or abs(es) > esu + 1e-12: continue
            s = Q.law(em); ss = np.clip(Es * es, -fyd, fyd)
            sc_at_bar = float(Q.law(np.array([es]))[0])
            F = (ss - sc_at_bar) * As
            pts.append((np.sum(s) * dA + F, np.sum(s * (ys - 400.0)) * dA + F * (50.0 - 400.0)))
    return np.array(pts)
if __name__ == "__main__":
    d = gs.load(Y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history']); res = tl.resolve(sec, ddb)
    print("datum:", res.datums)
    mgr = StagedDomainManager(sec, biaxial=False, gen_kwargs={"n_points": 200})
    (point, stages, inactive), = tl.compile_combination(d["combinations"][0], res, sec, ddb)
    states, hashes, bundles, deact = mgr.resolve_stages(stages)
    cl = bundles[-1].cloud; g = np.column_stack([np.asarray(cl["N"], float), np.asarray(cl["M"], float)])
    nmg = bundles[-1].nm_gen
    ref = reference(res.datums[1][0]); ref0 = reference(0.0)
    print("   N [kN] | hull M min/max | attained side -1/+1 | reference staged min/max | reference, no datum")
    for Nq in (0.0, -1000e3, -2500e3, -3600e3):
        h = Q.m_at(g, Nq); r_ = Q.m_at(ref, Nq); m0 = Q.m_at(ref0, Nq)
        a = [nmg.attained_moment(Nq, direction='x', side=sd) for sd in (-1, 1)]; a = [x[0] if isinstance(x, (tuple, list)) else x for x in a]
        print(f"   {Nq/1e3:6.0f} | {h[0]/1e6:7.1f} {h[1]/1e6:7.1f} | {a[0]/1e6:7.1f} {a[1]/1e6:7.1f} | {r_[0]/1e6:7.1f} {r_[1]/1e6:7.1f} | {m0[0]/1e6:7.1f} {m0[1]/1e6:7.1f}")
