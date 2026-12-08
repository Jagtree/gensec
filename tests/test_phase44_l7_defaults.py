# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-7 (REVIEW_02 R-30, part not tied to the missing source):
the EN 10025-2 steel and the linear-elastic law state their modulus.

EN 10025-2 Table 7 is not in norms/: its cells (S235 16-40 mm, the 3 mm
edge) are unchanged and R-30 stays open.  What does not depend on the
text is the modulus default (200 000 MPa) and the thickness default (0),
both removed: the caller states them.
"""
import pytest

from gensec.materials.elastic import LinearElastic
from gensec.materials.en10025_properties import Steel_EN10025_2


@pytest.mark.parametrize("kwargs, missing", [
    ({"t": 20}, "young"), ({"young": 210000.0}, "t")])
def test_en10025_steel_requires_thickness_and_modulus(kwargs, missing):
    with pytest.raises(TypeError, match=missing):
        Steel_EN10025_2("S355", **kwargs)


def test_en10025_steel_with_both_declared():
    s = Steel_EN10025_2("S355", t=20, young=210000.0)
    assert (s.f_yk, s.young) == (345, 210000.0)


def test_linear_elastic_requires_its_modulus():
    with pytest.raises(TypeError, match="E"):
        LinearElastic()
