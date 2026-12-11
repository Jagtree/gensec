"""Phase 42, S-4 (REVIEW_02 R-4): a class concrete reads alpha_cc from a
national annex of EN 1992-1-1; each code states the annexes it adopts
(national_annexes) and NTC 2018 adopts none in this build.  Asked through
the code object, never its name (roadmap 02 D8).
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
#  S-4: national annexes
# ------------------------------------------------------------------

def test_annex_admission_is_the_codes_own_set():
    m = _Material(None, annex="EC2")
    assert _Fictitious("material", annexes=frozenset({"EC2"})) \
        .admission_defects("steel", m) == []
    bad = _Fictitious("material", annexes=frozenset({"XX"})) \
        .admission_defects("steel", m)
    assert len(bad) == 1 and "'EC2'" in bad[0] and "XX" in bad[0]
    assert _Fictitious("material", annexes=None) \
        .admission_defects("steel", m) == []      # code states nothing


def _class_concrete_doc(code, na):
    # Phase 45 N-2: under ntc18 the member is declared (not thin)
    thin = ", thin_cast_in_place: false" if code == "ntc18" else ""
    return textwrap.dedent(f"""\
        code: {code}
        output:
          domain_resolution:
            n_points: 50
            n_angles: 36
            n_angles_mx_my: 144
        materials:
          c: {{type: concrete_ec2_gen1, enable_tension: false,
               class: 'C25/30', ls: F, loadtype: slow, TypeConc: R,
               NA: {na}, time: 28, fck_age: 28{thin}}}
        """)


@pytest.mark.parametrize("code, na, refused", [
    ("ntc18", "EC2", True), ("ntc18", "French", True),
    ("ec2", "EC2", False), ("ec2", "French", False)])
def test_class_concrete_under_each_code(code, na, refused):
    from gensec.io_yaml import _build_material
    import yaml
    spec = yaml.safe_load(_class_concrete_doc(code, na))
    if refused:
        # Phase 44 L-4: under ntc18 the annex key is refused before
        # the admission check (the code states the factors itself).
        with pytest.raises(ValueError, match="does not adopt it|is not a document of this code"):
            _build_material("c", spec["materials"]["c"], model_code=code)
    else:
        m = _build_material("c", spec["materials"]["c"], model_code=code)
        assert m.national_annex == na
