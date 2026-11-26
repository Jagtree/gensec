"""R-18: prestress carried by the walk between jacking and grouting.
Hand (tests/review/probes/q05_R18_verdict.py): after stress P1, P2, P3 the tendons are
at 1191.95 / 1251.33 / 1300.00 MPa -> external N at 'jacked' = -420 - 5614.9 = -6034.9 kN."""
import os, sys, runpy, warnings, io, contextlib
import pytest


def test_external_force_at_jacked_point():
    buf = io.StringIO()
    with warnings.catch_warnings(), contextlib.redirect_stdout(buf):
        warnings.simplefilter("ignore")
        runpy.run_path("tests/review/probes/q05_R18_verdict.py")
    line = [l for l in buf.getvalue().splitlines() if l.startswith("GenSec at 'jacked'")][0]
    N = float(line.split("external N =")[1].split("kN")[0])
    assert N == pytest.approx(-6034.9, rel=0.005)
