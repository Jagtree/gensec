"""Phase 42, S-3 (REVIEW_02 R-3): no verdict under a code that reduces at
the capacity, asked through the code's design_reduction slot, never its name
(roadmap 02 D8): the fictitious codes below prove it.
"""
import os
import subprocess
import sys
import textwrap

import pytest

from gensec.materials.codes import (DesignReduction, NormativeCode,
                                    resolve_code)
from gensec.solver.verdict import (capacity_format_defects,
                                   refuse_unapplied_capacity_format)

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


class _Fictitious(NormativeCode):
    key = "fictitious"
    title = "Fictitious Code 2099"

    def __init__(self, where, annexes=None):
        self._where = where
        self.national_annexes = annexes

    def reference_modulus(self, material):
        raise NotImplementedError

    def design_reduction(self, material):
        return DesignReduction(where=self._where, source="FC 2099 §1")


class _Material:
    def __init__(self, code, annex=None):
        self.code = code
        if annex is not None:
            self.national_annex = annex


# ------------------------------------------------------------------
#  S-3: capacity format
# ------------------------------------------------------------------

def test_a_code_reducing_at_the_capacity_is_stopped_whatever_its_name():
    code = _Fictitious("capacity")
    defects = capacity_format_defects([_Material(code), _Material(code)])
    assert len(defects) == 1 and "Fictitious Code 2099" in defects[0]
    with pytest.raises(NotImplementedError, match="no verdict"):
        refuse_unapplied_capacity_format([_Material(code)])


def test_a_code_reducing_at_the_material_is_not_stopped():
    assert capacity_format_defects([_Material(_Fictitious("material"))]) == []


@pytest.mark.parametrize("key, stopped", [("ec2", False), ("ntc18", False),
                                          ("aci318-19", True),
                                          ("custom", False)])
def test_shipped_codes(key, stopped):
    code = resolve_code(material_spec={}, model_code=key)
    assert bool(capacity_format_defects([_Material(code)])) is stopped


def test_the_shipped_aci_example_is_refused_before_any_domain(tmp_path):
    env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "src"),
               MPLBACKEND="Agg", PYTHONIOENCODING="utf-8")
    p = subprocess.run(
        [sys.executable, "-m", "gensec", "run",
         os.path.join(ROOT, "examples", "example_aci318.yaml"),
         "--output-dir", str(tmp_path)],
        env=env, capture_output=True, text=True, timeout=600,
        encoding="utf-8")
    assert p.returncode == 1
    assert "no verdict is issued under ACI 318-19" in p.stdout
    assert "VERIFIED" not in p.stdout
    assert not (tmp_path / "verification_statistics.json").exists()
