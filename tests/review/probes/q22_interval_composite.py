"""Interval on a two-zone composite section (precast + topping cast later), no tendon.
Run GenSec and dump the loss trace; the hand model is in q23."""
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
  c1: {type: concrete_ec2_gen1, enable_tension: false, fck: 45, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
  c2: {type: concrete_ec2_gen1, enable_tension: false, fck: 30, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
section:
  shape: rect
  params: {B: 300, H: 800}
  bulk_material: c1
  mesh_size: 10
  material_zones:
    - shape: custom
      name: topping
      material: c2
      params:
        exterior: [[0, 600], [300, 600], [300, 800], [0, 800]]
  mesh_method: grid
losses_models:
  r1: {provider: ec2, fck: 45.0, cement_class: N, RH: 70.0, chi: lump, relaxation_reduction: 0.8, relaxation_class: 2}
  r2: {provider: ec2, fck: 30.0, cement_class: N, RH: 70.0, chi: lump, relaxation_reduction: 0.8, relaxation_class: 2}
zone_rheology:
  base:    {model: r1, age: 60, curing: 3}
  topping: {model: r2, age: 7, curing: 3}
demands:
  - {name: G1, N_kN: -900.0, Mx_kNm: -60.0, My_kNm: 0.0}
construction_history:
  - load:  {demand: G1}
  - cast:  {zone: topping, datum: auto}
  - point: t0
  - interval:
      days: 10000
      losses:
        base:    {model: r1, age: 60, curing: 3}
        topping: {model: r2, age: 7, curing: 3}
  - point: t1
combinations:
  - name: C
    at: [t0, t1]
    history_factors: {G1: 1.0}
    components: []
"""
def resolve():
    d = gs.load(Y); sec = d["section"]
    ddb = {x['name']: {'N': x.get('N', 0.0), 'Mx': x.get('Mx', 0.0), 'My': x.get('My', 0.0)} for x in d['demands']}
    tl = ConstructionTimeline.from_block(d['construction_history'], losses_models=d.get('losses_models'), zone_rheology=d.get('zone_rheology'))
    return d, tl, tl.resolve(sec, ddb), ddb
if __name__ == "__main__":
    d, tl, res, ddb = resolve()
    for ev, trs in res.losses_trace.items():
        for tr in trs:
            print("event", ev)
            for a in [x for x in dir(tr) if not x.startswith("_")]:
                v = getattr(tr, a)
                if not callable(v): print("   ", a, "=", v)
    print("datums:", res.datums)
    print("losses_ops:", res.losses_ops)
