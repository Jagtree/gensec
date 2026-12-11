"""Removal of a loaded element in a staged combination, by statics.
Square 300x300, E_c = 30000 (declared), 4 phi 20 (As = 1256.64 mm2, Es = 200000) at the corners, embedded.
Stage 1: N = -900 kN on concrete + bars:  eps = -900e3/(30000*(90000-1256.64) + 200000*1256.64) = -3.0889e-4
         concrete -9.267 MPa, bars -61.78 MPa.
Stage 2: the four bars are deactivated, no new load: their force (77.6 kN) goes to the concrete:
         concrete = -900e3/(90000 - 1256.64) = -10.142 MPa (holes remain) or -900e3/90000 = -10.000 MPa (holes filled).
Stage 3: N = -300 kN more on the concrete alone: -13.52 MPa (holes) / -13.33 MPa."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline_run import run_sls
Y = """
code: ec2
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete, fck: 40.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 60
  rebars:
    - {name: A1, x: 50,  y: 50,  diameter: 20, material: steel, embedded: true}
    - {name: A2, x: 250, y: 50,  diameter: 20, material: steel, embedded: true}
    - {name: A3, x: 50,  y: 250, diameter: 20, material: steel, embedded: true}
    - {name: A4, x: 250, y: 250, diameter: 20, material: steel, embedded: true}
demands:
  - {name: G, N_kN: -900.0, Mx_kNm: 0.0, My_kNm: 0.0}
  - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, My_kNm: 0.0}
combinations:
  - name: S
    stages:
      - name: loaded
        components: [{ref: G, factor: 1.0}]
      - name: bars_removed
        components: []
        section_ops: {deactivate: [A1, A2, A3, A4]}
      - name: more_load
        components: [{ref: Q, factor: 1.0}]
    sls:
      moduli: {base: 30000.0}
      limits: {kind: characteristic, fyk: 500.0, decompression: false}
"""
if __name__ == "__main__":
    rec = run_sls(gs.load(Y), n_points=30, biaxial=False)["combinations"][0]
    r = rec.get("result", rec); r = r if "stages" in r else next(iter(r["points"].values()))
    for st in r["stages"]:
        c = st["concrete"]; b = st["fiber_field"]["bulk"]; s = np.asarray(b["sigma"]); dA = np.asarray(b["dA"])
        el = sorted(set(round(e["sigma_MPa"], 2) for e in st["elements"]))
        print(f"{st['name']:13s} ext N {st['cumulative']['N_kN']:8.1f} kN | concrete [{c['sigma_min_MPa']:.3f}, {c['sigma_max_MPa']:.3f}] MPa | bars {el} | active elements {len(st['elements'])} | sum sigma dA {np.sum(s*dA)/1e3:.1f} kN")
    print("hand: loaded -9.267 / -61.78 ; bars removed -10.142 (holes) or -10.000 ; more load -13.523 or -13.333")
