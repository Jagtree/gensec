# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 46 E-8 (W-3): the API verifies anchored combinations on the domain
of the section, as the CLI does.

Until Phase 46 ``api`` called ``run_timeline(..., biaxial=False)``: on a
biaxial section every anchored combination was checked on the flat N-Mx
diagram and its My dropped.  Parity: ``api.analyze`` and
``run_timeline(biaxial=None)`` on the same file give the same verdict and
the same eta for every anchored combination.
"""
import contextlib
import io
import os

import pytest

from gensec import api
from gensec.io_yaml import load_yaml
from gensec.solver.timeline_run import run_timeline

EX = os.path.join(os.path.dirname(__file__), "..", "examples",
                  "example_composite_timeline.yaml")


def test_api_and_library_timeline_agree_on_a_biaxial_section():
    with contextlib.redirect_stdout(io.StringIO()):
        data = load_yaml(EX)
        assert data["section"].is_biaxial
        n = data["output_options"]["domain_resolution"]["n_points"]
        lib = run_timeline(data, n_points=n, biaxial=None)["anchored"]
        api.clear_cache()
        session, _ = api._session_for(None, EX)
    via_api = session.verification["timeline"]
    assert lib and set(via_api) == set(lib)
    for name, gov in lib.items():
        assert via_api[name]["verified"] is gov["verified"], name
        assert via_api[name]["governing_point"] == gov["governing_point"]
        assert via_api[name]["eta_governing"] == pytest.approx(
            gov["eta_governing"], rel=1e-12)
