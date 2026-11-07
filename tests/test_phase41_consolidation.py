"""Phase 41 -- consolidation before main advances.

One class per item of the brief (M-5 ... M-10).  Each test is the probe
that showed the item's state before the phase, run on the corrected
tree.  Cases are the audit copies in ``tests/data/audit02`` and the
distributed examples.
"""
import copy
import glob
import os

import pytest
import yaml

from gensec.io_yaml import load_yaml

_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(_ROOT, "tests", "data", "audit02")
EXAMPLES = sorted(glob.glob(os.path.join(_ROOT, "examples", "*.yaml")))


def _case(name):
    with open(os.path.join(DATA, name), encoding="utf-8") as f:
        return yaml.safe_load(f)


def _load(doc, tmp_path, name="case.yaml"):
    p = tmp_path / name
    p.write_text(yaml.safe_dump(doc, sort_keys=False), encoding="utf-8")
    return load_yaml(str(p))


# ----------------------------------------------------------------------
#  M-5 -- material keys go through _refuse_unknown_keys
# ----------------------------------------------------------------------

class TestM5UnknownMaterialKeys:
    """Until Phase 41 a misspelt material key loaded in silence:
    ``compression_pivt`` beside ``compression_pivot`` under ``code:
    custom``, ``eps_su_`` on a steel (probe ``m5_probe.py``, PRE:
    LOADED, LOADED)."""

    @staticmethod
    def _custom(extra_c=None, extra_s=None):
        doc = _case("D1_plastic_rho4.yaml")
        doc["code"] = "custom"
        c = doc["section"]["bulk_material"]
        doc["materials"][c]["compression_pivot"] = "none"
        doc["materials"][c].update(extra_c or {})
        s = [k for k, v in doc["materials"].items()
             if v["type"] == "steel"][0]
        doc["materials"][s].update(extra_s or {})
        return doc

    def test_the_declared_document_loads(self, tmp_path):
        _load(self._custom(), tmp_path)

    def test_a_misspelt_pivot_beside_the_right_one_is_refused(
            self, tmp_path):
        doc = self._custom(extra_c={"compression_pivt": "none"})
        with pytest.raises(ValueError) as ei:
            _load(doc, tmp_path)
        msg = str(ei.value)
        assert "unknown key(s) ['compression_pivt']" in msg
        assert "of type 'concrete_ec2_gen1_custom'" in msg
        assert "'compression_pivot'" in msg          # the valid set

    def test_a_misspelt_pivot_alone_names_the_misspelling(self, tmp_path):
        doc = self._custom()
        c = doc["section"]["bulk_material"]
        del doc["materials"][c]["compression_pivot"]
        doc["materials"][c]["compression_pivt"] = "none"
        with pytest.raises(ValueError,
                           match=r"unknown key\(s\) \['compression_pivt'\]"):
            _load(doc, tmp_path)

    def test_a_steel_typo_is_refused(self, tmp_path):
        doc = self._custom(extra_s={"eps_su_": 0.05})
        with pytest.raises(ValueError,
                           match=r"material 's' of type 'steel': unknown "
                                 r"key\(s\) \['eps_su_'\]"):
            _load(doc, tmp_path)

    def test_a_clause_named_key_keeps_its_own_refusal(self, tmp_path):
        doc = self._custom(extra_c={"alpha_cc": 0.85})
        with pytest.raises(ValueError) as ei:
            _load(doc, tmp_path)
        assert "names a clause" in str(ei.value)
        assert "unknown key" not in str(ei.value)

    @pytest.mark.parametrize("mtype, key", [
        ("concrete_ec2_gen1", "fck_agee"),
        ("prestressing_steel_ec2", "diagramm"),
    ])
    def test_the_module_routes_refuse_too(self, tmp_path, mtype, key):
        for path in EXAMPLES:
            with open(path, encoding="utf-8") as f:
                doc = yaml.safe_load(f)
            if any(v.get("type") == mtype
                   for v in doc.get("materials", {}).values()):
                break
        name = [k for k, v in doc["materials"].items()
                if v["type"] == mtype][0]
        doc["materials"][name][key] = 1
        with pytest.raises(ValueError,
                           match=rf"unknown key\(s\) \['{key}'\]"):
            _load(doc, tmp_path)

    def test_every_distributed_example_still_loads(self):
        assert len(EXAMPLES) == 26
        for p in EXAMPLES:
            load_yaml(p)
