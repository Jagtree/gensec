"""R-6: eta_2D must be available at ordinary compressive axial forces
when the steel is declared with eps_su = 0.0675 (= 0.9 * 7.5 %, class C
of EN 1992-1-1 Annex C / B450C of NTC 2018 Tab. 11.3.Ib).

Reference: Mx capacity at N = -1500 kN of the 400x600 column, 8 phi20,
fcd = 17 MPa: 463.5 kNm (independent biaxial fibre reference
ref_rc.RectRCBiax, probes/p05_biaxial.py).  Demand Mx = 100 kNm ->
eta_2D = 100/463.5 = 0.216."""
import warnings
import numpy as np
import pytest
import gs

A1 = np.pi / 4 * 20 ** 2
XY = [(50, 50), (200, 50), (350, 50), (50, 300), (350, 300),
      (50, 550), (200, 550), (350, 550)]


def test_eta_2d_at_n_minus_1500():
    rb = "\n".join(f"    - {{y: {y}, x: {x}, As: {A1!r}, material: s, embedded: true}}"
                   for x, y in XY)
    y = gs.rect_yaml(400.0, 600.0, [], fck=30.0, nfy=30, nfx=20, esu=0.0675,
                     demands=[("D", -1500.0, 100.0, 0.0)])
    y = y.replace("  rebars:\n", "  rebars:\n" + rb + "\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res, _ = gs.verify(y, n_points=50, flags={"eta_2D": True})
    assert res["D"].get("eta_2D") is not None
    assert res["D"]["eta_2D"] == pytest.approx(0.216, abs=0.02)
