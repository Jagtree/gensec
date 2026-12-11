"""Two-stage composite, linear materials, by hand (see docstring of
review/tests/test_O06_two_stage_composite.py)."""
import sys, os, warnings, json
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import numpy as np, gs
from gensec.solver import FiberSolver
from gensec.solver.analysis import AnalysisEngine
from gensec.solver.section_state import StagedDomainManager
warnings.simplefilter("ignore")
E1,E2=30000.,20000.
def yaml(datum):
    return f"""
code: custom
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c1: {{type: tabulated, strains: [-0.01, 0.01], stresses: [{-0.01*E1}, {0.01*E1}], gamma_m: 1.0}}
  c2: {{type: tabulated, strains: [-0.01, 0.01], stresses: [{-0.01*E2}, {0.01*E2}], gamma_m: 1.0}}
section:
  shape: rect
  params: {{B: 600, H: 1400}}
  bulk_material: c1
  mesh_size: 10
  mesh_method: grid
  material_zones:
    - shape: custom
      params:
        exterior: [[0, 1200], [600, 1200], [600, 1400], [0, 1400]]
      material: c2
      name: topping
demands:
  - {{name: G1, N_kN: 0.0, Mx_kNm: -220.0, My_kNm: 0.0}}
  - {{name: Q,  N_kN: 0.0, Mx_kNm: -260.0, My_kNm: 0.0}}
combinations:
  - name: staged
    stages:
      - name: precast-alone
        components: [{{ref: G1, factor: 1.0}}]
        section_ops: {{deactivate_bulk: [topping]}}
      - name: service
        components: [{{ref: Q, factor: 1.0}}]
        section_ops:
          activate_bulk:
            topping: {{eps0: {datum[0]!r}, chi_x: {datum[1]!r}, chi_y: 0.0}}
"""
try:
    d=gs.load(yaml((0.0,0.0)))
    print("loaded; combination:",json.dumps(d["combinations"][0],default=str)[:400])
except Exception as e:
    print("LOAD FAILED:",str(e)[:900])
