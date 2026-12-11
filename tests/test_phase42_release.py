"""Phase 42, S-8 (REVIEW_02 R-39, decision D5c): force release is declared.

``deactivate`` with the default ``release: true`` added the action -F of the
removed element to the cumulative demand: for a compressed bar the external
load of the following stages fell by the force it carried (a 300x300 column
at -2100 kN, above its plain-concrete capacity, verified with eta 0.98).  A
stage that deactivates elements now declares ``release``, and a passive bar
is refused with ``release: true``; tendons keep both readings (cut / kept
anchored).  The stop sits at the verdict boundary (``gensec run``, the API):
the library's release mechanism is itself right (review oracle O-59).
"""
import os
import subprocess
import sys
import textwrap

import pytest

from gensec.io_yaml import _refuse_implicit_or_passive_release, load_yaml

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

_BASE = textwrap.dedent("""\
    code: ec2
    output:
      domain_resolution:
        n_points: 50
        n_angles: 36
        n_angles_mx_my: 144
    materials:
      conc: {type: concrete_ec2_gen1_custom, fck: 30.0, gamma_c: 1.5,
             long_term_reduction_factor: 0.85, n_parabola: 2.0,
             eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}
      steel: {type: steel, fyk: 450, gamma_s: 1.15, Es: 200000,
              k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
    section:
      B: 300
      H: 300
      bulk_material: conc
      n_fibers_y: 30
      n_fibers_x: 10
      rebars:
        - {name: B1, x: 50, y: 50, As: 314, material: steel, embedded: true}
        - {name: B2, x: 250, y: 250, As: 314, material: steel, embedded: true}
    demands:
      - {name: G, N_kN: -900.0, Mx_kNm: 0.0, My_kNm: 0.0}
      - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, My_kNm: 0.0}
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
    d = load_yaml(str(p))                 # the library accepts all three
    return d, str(p)


def _stop(d):
    _refuse_implicit_or_passive_release(d["combinations"], d["section"])


def test_undeclared_release_is_refused(tmp_path):
    d, _ = _load(tmp_path, "{deactivate: [B1, B2]}")
    with pytest.raises(ValueError, match="without 'release'"):
        _stop(d)


def test_release_of_a_passive_bar_is_refused(tmp_path):
    d, _ = _load(tmp_path, "{deactivate: [B1], release: true}")
    with pytest.raises(ValueError, match="passive bar"):
        _stop(d)


def test_clean_removal_of_a_passive_bar_is_accepted(tmp_path):
    d, _ = _load(tmp_path, "{deactivate: [B1, B2], release: false}")
    _stop(d)
    ops = d["combinations"][0]["stages"][1]["section_ops"]
    assert ops["release"] is False and sorted(ops["deactivate"]) == [0, 1]


def test_gensec_run_refuses_before_any_result(tmp_path):
    _, path = _load(tmp_path, "{deactivate: [B1, B2]}")
    env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "src"),
               MPLBACKEND="Agg", PYTHONIOENCODING="utf-8")
    p = subprocess.run([sys.executable, "-m", "gensec", "run", path,
                        "--output-dir", str(tmp_path / "o")],
                       env=env, capture_output=True, text=True,
                       encoding="utf-8", timeout=600)
    assert p.returncode == 1 and "without 'release'" in p.stdout
