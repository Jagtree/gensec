r"""Phase 46 E-3 (REVIEW_02 R-41): eta_norm documented as a depth index.

The console states it next to every table that shows ``eta_norm``; the
docstring and the user guide say it; no number moves.
"""
from pathlib import Path

from gensec.output.summary import (ETA_NORM_NOTE, print_combination_summary,
                                   print_demand_summary)
from gensec.solver.check import DomainChecker

ROOT = Path(__file__).resolve().parents[1]


def _row(**etas):
    return {"name": "D", "N_kN": 0.0, "Mx_kNm": 10.0, "My_kNm": 0.0,
            "inside": True, "verified": True, **etas}


def test_demand_table_with_eta_norm_carries_the_note(capsys):
    print_demand_summary([_row(eta_norm=0.5, eta_norm_beta=0.2)])
    assert ETA_NORM_NOTE in capsys.readouterr().out
    assert "depth index" in ETA_NORM_NOTE
    assert "not the utilisation from an unloaded state" in ETA_NORM_NOTE


def test_demand_table_without_eta_norm_has_no_note(capsys):
    print_demand_summary([_row(eta_norm_beta=0.2)])
    assert ETA_NORM_NOTE not in capsys.readouterr().out


def test_combination_table_with_eta_norm_carries_the_note(capsys):
    cr = {"name": "C", "type": "simple", "resultant": {}, "eta_norm": 0.5,
          "eta_governing": 0.5, "inside": True, "verified": True}
    print_combination_summary([cr])
    assert ETA_NORM_NOTE in capsys.readouterr().out


def test_docstring_and_user_guide_say_it():
    assert "depth index, not a utilisation" in DomainChecker.eta_norm.__doc__
    for doc in ("docs/user_guide/yaml_reference.rst",
                "docs/theory/demand_verification.rst"):
        assert "A depth index, not a utilisation" in \
            (ROOT / doc).read_text(encoding="utf-8")
