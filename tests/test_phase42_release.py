"""Phase 42, S-8 (REVIEW_02 R-39, decision D5c): force release is declared.

``deactivate`` with the default ``release: true`` added the action -F of the
removed element to the cumulative demand: for a compressed bar the external
load of the following stages fell by the force it carried (a 300x300 column
at -2100 kN, above its plain-concrete capacity, verified with eta 0.98).  A
stage that deactivates elements now declares ``release``, and a passive bar
is refused with ``release: true``; tendons keep both readings (cut / kept
anchored).
"""
import textwrap

import pytest

from gensec.io_yaml import load_yaml

_BASE = textwrap.dedent("""\
    code: ec2
    materials:
      conc: {type: concrete_ec2_gen1_custom, fck: 30.0, gamma_c: 1.5,
             long_term_reduction_factor: 0.85, n_parabola: 2.0,
             eps_c2: -0.002, eps_cu2: -0.0035, fct: 0.0, Ec: 0.0}
      steel: {type: steel, fyk: 450, gamma_s: 1.15, Es: 200000,
              k_hardening: 1.0, eps_su: 0.01, works_in_compression: true}
    section:
      B: 300
      H: 300
      bulk_material: conc
      n_fibers_y: 30
      n_fibers_x: 10
      rebars:
        - {name: B1, x: 50, y: 50, As: 314, material: steel}
        - {name: B2, x: 250, y: 250, As: 314, material: steel}
    demands:
      - {name: G, N_kN: -900.0, Mx_kNm: 0.0}
      - {name: Q, N_kN: -300.0, Mx_kNm: 0.0}
    combinations:
      - name: S
        stages:
          - name: g
            components: [{ref: G, factor: 1.0}]
          - name: cut
            components: []
            section_ops: %s
          - name: q
            components: [{ref: Q, factor: 1.0}]
    """)


def _load(tmp_path, ops):
    p = tmp_path / "m.yaml"
    p.write_text(_BASE % ops, encoding="utf-8")
    return load_yaml(str(p))


def test_undeclared_release_is_refused(tmp_path):
    with pytest.raises(ValueError, match="without 'release'"):
        _load(tmp_path, "{deactivate: [B1, B2]}")


def test_release_of_a_passive_bar_is_refused(tmp_path):
    with pytest.raises(ValueError, match="passive bar"):
        _load(tmp_path, "{deactivate: [B1], release: true}")


def test_clean_removal_of_a_passive_bar_is_accepted(tmp_path):
    d = _load(tmp_path, "{deactivate: [B1, B2], release: false}")
    ops = d["combinations"][0]["stages"][1]["section_ops"]
    assert ops["release"] is False and sorted(ops["deactivate"]) == [0, 1]
