r"""Phase 46 E-5 (REVIEW_02 R-35): the API rows carry the engine's ratios.

Every ratio of ``_ROW_ETAS`` is on the row, numeric or ``None``; a
``None`` always has its reason in ``eta_not_computable``.  Section of the
review probe ``u01`` (300x500, 3 phi 20 top and bottom): hand values from
statics for the exterior axial demands, N_Rd = -2836 kN in compression and
737.6 kN in tension, so along the N axis eta_norm_beta = |N| / |N_Rd|.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent / "review" / "oracles"))
import gs  # noqa: E402
from gensec import api  # noqa: E402
from gensec.api import _ROW_ETAS  # noqa: E402

AS = 314.16
DEM = [("inside", -500.0, 80.0, 10.0), ("squash_x3", -8500.0, 0.0, 0.0),
       ("tension_x2", 1475.0, 0.0, 0.0)]


@pytest.fixture(scope="module")
def rows():
    layers = [(40, 3 * AS, [40, 150, 260]), (460, 3 * AS, [40, 150, 260])]
    y = gs.rect_yaml(300.0, 500.0, layers, nfy=50, nfx=30, esu=0.01,
                     demands=DEM)
    y += "\nenvelopes:\n  - name: ENV\n    members:\n      - {ref: inside}\n"
    res, _ = gs.verify(y, n_points=50)
    out = {r.name: r for r in api.analyze(yaml_text=y).verification}
    return out, res


def test_rows_carry_the_engine_ratios(rows):
    out, res = rows
    for name, *_ in DEM:
        for k in ("eta_norm", "eta_norm_beta"):
            assert getattr(out[name], k) == res[name][k]
    assert out["inside"].eta_norm == pytest.approx(0.5019, abs=1e-4)


@pytest.mark.parametrize("name, ref", [("squash_x3", 8500 / 2836),
                                       ("tension_x2", 1475 / 737.6)])
def test_exterior_axial_ratio_matches_statics(rows, name, ref):
    assert rows[0][name].eta_norm_beta == pytest.approx(ref, rel=2e-3)


def test_no_silent_none(rows):
    for r in rows[0].values():
        for k in _ROW_ETAS:
            if getattr(r, k) is None:
                assert r.eta_not_computable.get(k), (r.name, k)
    assert rows[0]["inside"].eta_not_computable["eta_norm_ray"] == \
        "not enabled in the output block"
    assert rows[0]["ENV"].eta_max is not None
