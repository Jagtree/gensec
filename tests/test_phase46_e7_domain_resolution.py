# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 46 E-7 (ex C-2, R-49.4): the domain resolution is declared.

output.domain_resolution: {n_points, n_angles, n_angles_mx_my}, no
default; the angle counts only on a biaxial section and refused by name
on a uniaxial one.  CLI and API read the same values; --n-points is an
override and says so; the resolution is printed and written.
"""
import contextlib
import importlib.util
import io
import json
import os
import re

import pytest

from gensec.io_yaml import load_yaml
from gensec.materials import codes

HERE = os.path.dirname(__file__)

# One column of fibres (square cells of H / n_fibers_y = 50 mm on a 50 mm
# width) with its bars on it: a uniaxial section (G-1).
UNI = """\
code: ec2
output:
  domain_resolution:
    n_points: 24
materials:
  c: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85,
      n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
  s: {type: steel, fyk: 450.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0,
      eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
section:
  B: 50
  H: 500
  bulk_material: c
  n_fibers_y: 10
  rebars:
    - {y: 40, x: 25, As: 314.0, material: s, embedded: true}
    - {y: 460, x: 25, As: 314.0, material: s, embedded: true}
demands:
  - {name: D, N_kN: -100.0, Mx_kNm: 20.0, My_kNm: 0.0}
"""
# The same section with its bars spread across the width: biaxial.
BI = (UNI.replace("    n_points: 24\n",
                  "    n_points: 24\n    n_angles: 8\n    n_angles_mx_my: 16\n")
      .replace("{y: 40, x: 25,", "{y: 40, x: 10,")
      .replace("{y: 460, x: 25,", "{y: 460, x: 40,"))


def _load(text, tmp_path):
    p = tmp_path / "doc.yaml"
    p.write_text(text, encoding="utf-8")
    with contextlib.redirect_stdout(io.StringIO()):
        return load_yaml(str(p))


def test_declared_values_are_read(tmp_path):
    assert _load(UNI, tmp_path)["output_options"]["domain_resolution"] == \
        {"n_points": 24}
    d = _load(BI, tmp_path)
    assert d["section"].is_biaxial
    assert d["output_options"]["domain_resolution"] == \
        {"n_points": 24, "n_angles": 8, "n_angles_mx_my": 16}
    assert d["output_options"]["n_angles_mx_my"] == 16


@pytest.mark.parametrize("doc,needle", [
    (UNI.replace("output:\n  domain_resolution:\n    n_points: 24\n", ""),
     "'domain_resolution' is not declared"),
    (UNI.replace("    n_points: 24\n", "    n_points: 24\n    n_angles: 8\n"),
     "'n_angles' = 8 is declared on a uniaxial section"),
    (BI.replace("    n_angles: 8\n", ""), "'n_angles' not declared"),
    (UNI.replace("n_points: 24", "n_points: 24.5"), "'n_points' = 24.5"),
    (UNI.replace("n_points: 24", "n_points: true"), "'n_points' = True"),
    (UNI.replace("n_points: 24", "n_points: 1"), "'n_points' = 1"),
    (UNI.replace("    n_points: 24\n", "    n_points: 24\n  n_angles_mx_my: 72\n"),
     "inside output.domain_resolution"),
    (UNI.replace("    n_points: 24\n", "    n_points: 24\n    n_pts: 3\n"),
     "n_pts"),
])
def test_refusals(doc, needle, tmp_path):
    with pytest.raises(ValueError, match=re.escape(needle)):
        _load(doc, tmp_path)


def test_fictitious_code_reads_and_refuses_alike(monkeypatch, tmp_path):
    spec = importlib.util.spec_from_file_location(
        "p44", os.path.join(HERE, "test_phase44_norm_interface.py"))
    p44 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(p44)
    monkeypatch.setitem(codes._REGISTRY, p44.Fictitious.key,
                        p44.Fictitious())
    doc = (UNI.replace("code: ec2", f"code: {p44.Fictitious.key}")
           .replace("gamma_c: 1.5", "gamma_c: 1.0")
           .replace("gamma_s: 1.15", "gamma_s: 1.0"))
    assert _load(doc, tmp_path)["output_options"]["domain_resolution"] == \
        {"n_points": 24}
    with pytest.raises(ValueError, match="'domain_resolution' is not"):
        _load(doc.replace("    n_points: 24\n", "").replace(
            "  domain_resolution:\n", "  eta_norm: true\n"), tmp_path)


def _cli(tmp_path, text, *extra):
    from gensec import cli
    p = tmp_path / "doc.yaml"
    p.write_text(text, encoding="utf-8")
    out = tmp_path / ("out" + "_".join(extra))
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        cli.main(["run", str(p), "--output-dir", str(out), *extra])
    with open(out / "domain_resolution.json", encoding="utf-8") as f:
        res = json.load(f)
    with open(out / "n_mx_domain.json", encoding="utf-8") as f:
        dom = json.load(f)
    return buf.getvalue(), res, dom


def test_cli_and_api_build_the_same_domain(tmp_path):
    from gensec import api
    text = UNI
    stdout, res, dom = _cli(tmp_path, text)
    assert res == {"n_points": 24, "n_points_source": "declared"}
    assert "Domain resolution: n_points = 24, n_points_source = declared" \
        in stdout
    api.clear_cache()
    r = api.analyze(yaml_text=text)
    assert r.meta.domain_resolution == {"n_points": 24}
    assert [n for n, _ in r.domain.nm] == pytest.approx(dom["N_kN"], abs=1e-3)
    assert [m for _, m in r.domain.nm] == pytest.approx(dom["Mx_kNm"],
                                                        abs=1e-5)


def test_cli_override_is_printed_as_such(tmp_path):
    stdout, res, dom = _cli(tmp_path, UNI, "--n-points", "12")
    assert res == {"n_points": 12, "n_points_source": "override --n-points"}
    assert "n_points = 12, n_points_source = override --n-points" in stdout
