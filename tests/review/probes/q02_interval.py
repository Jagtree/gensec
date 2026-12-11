"""Interval losses on the simplest history: 300x300, C40, one centred tendon
1000 mm2 jacked to 1300 MPa, grouted, then one interval of 10000 days.
This script only runs GenSec and dumps what the resolution exposes."""
import sys, os, warnings, pprint
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver.timeline import ConstructionTimeline
Y = """
code: ec2
schema_version: 1
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 40, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
  strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: %(wic)s}
section:
  B: 300
  H: 300
  bulk_material: conc
  n_fibers_y: 60
  tendons:
    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}
losses_models:
  rheo:
    provider: ec2
    fck: 40.0
    cement_class: N
    RH: 70.0
    chi: lump
    relaxation_reduction: 0.8
    relaxation_class: 2
zone_rheology:
  base: {model: rheo, age: 28, curing: 3}
demands:
  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}
construction_history:
  - load:   {demand: G}
  - stress: {tendons: [P1], sigma_p0: 1300.0}
  - grout:  {tendons: [P1]}
  - point:  t0
  - interval:
      days: 10000
      losses:
        base: {model: rheo, age: 28, curing: 3}
  - point:  t1
combinations:
  - name: C
    at: [t0, t1]
    history_factors: {G: 1.0}
    gamma_P: 1.0
    components: []
"""
def resolve(wic="false"):
    d = gs.load(Y % {"wic": wic}); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    return d, tl, tl.resolve(sec, ddb), ddb
if __name__ == "__main__":
    d, tl, res, ddb = resolve()
    print([a for a in dir(res) if not a.startswith("_")])
    for a in ("grout_eps_init", "interval_losses", "interval_details", "losses", "intervals", "pre_post"):
        if hasattr(res, a):
            print("==", a); pprint.pprint(getattr(res, a), width=170, depth=6)
    led = res.ledger
    print([a for a in dir(led) if not a.startswith("_")])
    print("== losses_ops"); pprint.pprint(res.losses_ops, width=170, depth=6)
    print("== losses_trace"); pprint.pprint(res.losses_trace, width=170, depth=7)
    print("== skipped"); pprint.pprint(res.skipped_losses)
