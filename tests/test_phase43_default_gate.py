# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 43, I-13: the material-assumption gate sees defaults.

A non-None default on a material / normative parameter (function
signature or dataclass field) is a ``default`` site, and the baseline
does not cover it: without a written reason the gate is red.
"""
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = "material_assumption_inventory"


def _gate(tmp_path, module_text, rebaseline=False):
    tools = tmp_path / "tools"
    tools.mkdir()
    for name in (f"{TOOL}.py", "material_assumption_reasons.py",
                 "material_assumption_baseline.txt"):
        shutil.copy(os.path.join(ROOT, "tools", name), tools / name)
    pkg = tmp_path / "src" / "gensec"
    pkg.mkdir(parents=True)
    (pkg / "fake.py").write_text(module_text, encoding="utf-8")
    run = lambda *a: subprocess.run(                         # noqa: E731
        [sys.executable, str(tools / f"{TOOL}.py"), *a],
        capture_output=True, text=True, encoding="utf-8")
    if rebaseline:
        assert run("--baseline").returncode == 0
    return run("--gate")


DEFAULT = ("from dataclasses import dataclass\n"
           "def law(fck, cement_class='N'):\n    return fck\n"
           "@dataclass\nclass Zone:\n    RH: float = 70.0\n")


def test_an_injected_default_turns_the_gate_red(tmp_path):
    p = _gate(tmp_path, DEFAULT)
    assert p.returncode == 1, p.stdout
    assert "law.cement_class" in p.stdout and "Zone.RH" in p.stdout


def test_the_baseline_does_not_cover_a_default(tmp_path):
    # Even a baseline rewritten on the tree that contains it does not
    # admit it: a default needs a written reason.
    p = _gate(tmp_path, DEFAULT, rebaseline=True)
    assert p.returncode == 1 and "law.cement_class" in p.stdout


def test_none_is_not_a_default(tmp_path):
    p = _gate(tmp_path, "def law(fck, cement_class=None):\n    return fck\n",
              rebaseline=True)
    assert "law.cement_class" not in p.stdout
