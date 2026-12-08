# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-2 (REVIEW_02 R-11): the hardening line ends at eps_uk.

EN 1992-1-1 §3.2.7(2)a, Fig. 3.8 (as quoted by the finding; the EN text
is not in norms/): the inclined branch runs from
(f_yd/E_s, f_yd) to (eps_uk, k f_yk/gamma_s) and is cut at eps_ud.  Until
Phase 44 GenSec drew it to (eps_su, k f_yd): +1.4 % at eps_ud for class C.

Reference (hand, written beside each expectation), B450C class C:
f_yd = 450/1.15 = 391.304 MPa, eps_yd = f_yd/200000 = 0.0019565,
k = 1.15, eps_uk = 0.075, eps_ud = 0.9 eps_uk = 0.0675:
sigma(eps_ud) = 391.304 [1 + 0.15 (0.0675 - 0.0019565)/(0.075 - 0.0019565)]
              = 443.97 MPa.
"""
import numpy as np
import pytest

from gensec.io_yaml import load_yaml
from gensec.materials.steel import Steel

FYD = 450.0 / 1.15
EYD = FYD / 200000.0


def _class_c(**over):
    kw = dict(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.15,
              eps_su=0.0675, works_in_compression=True, eps_uk=0.075)
    kw.update(over)
    return Steel(**kw)


def test_stress_at_eps_ud_follows_fig_3_8():
    ref = FYD * (1 + 0.15 * (0.0675 - EYD) / (0.075 - EYD))
    assert ref == pytest.approx(443.97, abs=0.01)          # hand value
    s = _class_c()
    assert s.stress(0.0675) == pytest.approx(ref, rel=1e-12)
    assert s.stress(-0.0675) == pytest.approx(-ref, rel=1e-12)
    arr = s.stress_array(np.array([0.0675, -0.0675, 0.03]))
    assert arr[0] == pytest.approx(ref, rel=1e-12)
    assert arr[1] == pytest.approx(-ref, rel=1e-12)
    # mid-branch: same line
    assert arr[2] == pytest.approx(
        FYD * (1 + 0.15 * (0.03 - EYD) / (0.075 - EYD)), rel=1e-12)


def test_eps_uk_equal_to_eps_su_is_the_former_law():
    # The line then ends where it is cut: k f_yd at eps_su (Phases 39-43).
    s = _class_c(eps_uk=0.0675)
    assert s.stress(0.0675) == pytest.approx(1.15 * FYD, rel=1e-12)


def test_eps_uk_below_eps_su_is_refused():
    with pytest.raises(ValueError, match="eps_uk"):
        _class_c(eps_uk=0.05)


def test_library_steel_requires_eps_uk():
    with pytest.raises(TypeError, match="eps_uk"):
        Steel(fyk=450.0, gamma_s=1.15, Es=200000.0, k_hardening=1.0,
              eps_su=0.01, works_in_compression=True)


def test_yaml_steel_requires_eps_uk(tmp_path):
    text = open("examples/example_input.yaml", encoding="utf-8").read()
    lines = [ln for ln in text.splitlines()
             if not ln.strip().startswith("eps_uk:")]
    assert len(lines) < len(text.splitlines())
    p = tmp_path / "doc.yaml"
    p.write_text("\n".join(lines), encoding="utf-8")
    with pytest.raises(ValueError, match="eps_uk"):
        load_yaml(str(p))
