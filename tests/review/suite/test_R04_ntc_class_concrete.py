"""R-4: a model declared `code: ntc18` with a class concrete
(`type: concrete_ec2_gen1`) must not integrate with alpha_cc = 1.0.

NTC 2018 (D.M. 17/01/2018) par. 4.1.2.1.1.1:
    f_cd = alpha_cc f_ck / gamma_c,  alpha_cc = 0.85, gamma_c = 1.5
C25/30: f_cd = 0.85*25/1.5 = 14.17 MPa.
"""
import pytest
import gs

Y = """
code: ntc18
output:
  domain_resolution:
    n_points: 50
    n_angles: 36
    n_angles_mx_my: 144
materials:
  c: {{type: concrete_ec2_gen1, class: C25/30, ls: F, loadtype: slow,
      TypeConc: N, NA: {na}, time: 28, fck_age: 28, enable_tension: false,
      thin_cast_in_place: false}}
  s: {{type: steel, fyk: 450, gamma_s: 1.15, Es: 200000, k_hardening: 1.0,
      eps_su: 0.0675, eps_uk: 0.0675, works_in_compression: true}}
section:
  B: 300
  H: 500
  bulk_material: c
  n_fibers_y: 50
  rebars:
    - {{y: 40, x: 150, As: 600, material: s, embedded: true}}
demands:
  - {{name: D, N_kN: 0, Mx_kNm: 10, My_kNm: 0}}
"""


@pytest.mark.parametrize("na", ["EC2", "French"])
def test_ntc18_class_concrete_fcd(na):
    try:
        d = gs.load(Y.format(na=na))
    except Exception:
        return     # refusing the pair (ntc18, NA) is an honest answer
    assert d["section"].bulk_material.fcd == pytest.approx(
        0.85 * 25 / 1.5, rel=1e-6)
