"""R-10: a `type: tabulated` material (README: "user-defined
piecewise-linear sigma-eps curves") must load from YAML."""
import gs

Y = """
code: custom
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  m: {type: tabulated, strains: [-0.01, 0.01], stresses: [-300.0, 300.0], gamma_m: 1.0, compression_pivot: none}
section:
  B: 300
  H: 500
  bulk_material: m
  n_fibers_y: 20
demands:
  - {name: D, N_kN: 0.0, Mx_kNm: -20.0, My_kNm: 0.0}
"""


def test_tabulated_material_loads():
    d = gs.load(Y)
    assert d["section"].bulk_material is not None
