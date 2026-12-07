# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 43, I-8 (R-51): the construction history says what it does.

An unknown key in an event, a history factor on a name that is no load,
a jacking stress the declared law cannot carry, an unknown key in a
shape's ``params``: refused by name.  Disjoint outlines are refused, not
cut to the largest piece.
"""
import pytest

from gensec.io_yaml import load_yaml
from gensec.solver.timeline import ConstructionTimeline

DOC = open("examples/example_composite_losses.yaml", encoding="utf-8").read()


def _load(tmp_path, text):
    p = tmp_path / "doc.yaml"
    p.write_text(text, encoding="utf-8")
    return load_yaml(str(p))


def _resolve(tmp_path, text):
    d = _load(tmp_path, text)
    ddb = {x["name"]: {"N": x["N"], "Mx": x["Mx"], "My": x["My"]}
           for x in d["demands"]}
    ConstructionTimeline.from_document(d).resolve(d["section"], ddb)


def test_base_document_resolves(tmp_path):
    _resolve(tmp_path, DOC)


@pytest.mark.parametrize("old, new, key", [
    ("- load:     {demand: G1}", "- load:     {demand: G1, factor: 3.0}",
     "factor"),
    ("{tendons: [P1], sigma_p0: 1300.0}",
     "{tendons: [P1], sigma_p0: 1300.0, losses_pct: 20}", "losses_pct"),
    ("      days: 62\n", "      days: 62\n      temperature: 40\n",
     "temperature"),
    ("{zone: topping, datum: auto}", "{zone: topping, datum: auto, t: 1}",
     "'t'"),
])
def test_unknown_key_in_an_event_is_refused(tmp_path, old, new, key):
    assert old in DOC
    with pytest.raises(ValueError, match=key):
        _resolve(tmp_path, DOC.replace(old, new, 1))


def test_history_factor_on_a_name_that_is_no_load(tmp_path):
    old = "history_factors: {G1: 1.0, G2: 1.0}"
    assert old in DOC
    with pytest.raises(ValueError, match="Gg"):
        _load(tmp_path, DOC.replace(old, "history_factors: {G1: 1.0, "
                                         "G2: 1.0, Gg: 8.0}", 1))


@pytest.mark.parametrize("sigma", ["-1300.0", "0.0", "9000.0"])
def test_jacking_stress_outside_the_law(tmp_path, sigma):
    with pytest.raises(ValueError, match="sigma_p0"):
        _resolve(tmp_path, DOC.replace("sigma_p0: 1300.0",
                                       f"sigma_p0: {sigma}", 1))
