"""Phase 42, S-2 (REVIEW_02 R-17): anchored combinations are exported.

A combination anchored to the construction timeline (``at:``) was printed
and then dropped, so a failed one reached no file and left
``all_verified`` true.  The end-to-end case is the reviewer's reproducer
(tests/review/suite/test_R17_anchored_verdict_exported.py); this file pins
the row, the exports and the statistics.
"""
import json

from gensec.output.export import (export_combination_results_json,
                                  export_verification_json)
from gensec.output.summary import anchored_rows, build_verification_summary
from gensec.solver.timeline import governing_point


def _point(N, eta, verified, inside):
    return {"resultant": {"N_kN": N, "Mx_kNm": 0.0, "My_kNm": 0.0},
            "eta_governing": eta, "verified": verified, "inside": inside}


def _anchored():
    ok = governing_point({"transfer": _point(-500.0, 0.4, True, True),
                          "service": _point(-900.0, 0.7, True, True)})
    bad = governing_point({"transfer": _point(-500.0, 0.4, True, True),
                           "service": _point(-17000.0, 1.04, False, False)})
    return {"ULS_ok": ok, "ULS_bad": bad}


def test_rows_carry_the_verdict_and_every_point():
    rows = {r["name"]: r for r in anchored_rows(_anchored())}
    assert rows["ULS_ok"]["verified"] is True
    bad = rows["ULS_bad"]
    assert bad["type"] == "anchored" and bad["verified"] is False
    assert bad["governing_point"] == "service"
    assert bad["not_verified_points"] == ["service"]
    assert bad["inside"] is False
    assert bad["per_point"]["service"]["resultant"]["N_kN"] == -17000.0
    assert "resultant" not in bad          # no single resultant exists


def test_exports_hold_the_rows_without_a_fictitious_resultant(tmp_path):
    rows = anchored_rows(_anchored())
    export_combination_results_json(rows, tmp_path / "c.json")
    export_verification_json([], rows, [], tmp_path / "v.json")
    for f, key in (("c.json", "combinations"), ("v.json", "combinations")):
        got = {r["name"]: r for r in json.load(open(tmp_path / f))[key]}
        assert got["ULS_bad"]["verified"] is False
        assert "resultant" not in got["ULS_bad"]
        assert got["ULS_bad"]["per_point"]["service"]["verified"] is False


def test_a_failed_anchored_combination_fails_the_statistics():
    demands = [{"name": "D", "eta_norm": 0.3, "verified": True}]
    st = build_verification_summary(demands, anchored_rows(_anchored()),
                                    [])["statistics"]
    assert st["combinations"]["n_fail"] == 1
    assert st["all_verified"] is False
