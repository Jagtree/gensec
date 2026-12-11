"""Phase 42, S-10 (REVIEW_02 R-22): the SLS service model is stated.

From YAML every SLS check is a linear uncracked analysis with unlimited
concrete tension (the document can only declare moduli).  The R-22 beam
(300 x 500, 4 phi 20 at d = 450, C30, M = 100 kNm, M_cr = 36 kNm) reports
+7.17 MPa of concrete tension and 34.7 MPa in the bars where the cracked
state gives 193.6 MPa.  Until a tension law is declarable (roadmap 02 D4,
F47 T-13) every result states the model and its largest concrete tension;
no threshold is applied (f_ct,eff would be a normative default).
"""
import textwrap
import warnings

import pytest

from gensec.io_yaml import load_yaml
from gensec.output.report import print_sls_results
from gensec.solver.timeline_run import run_sls

_DOC = textwrap.dedent("""\
    code: ec2
    output:
      domain_resolution:
        n_points: 50
        n_angles: 36
        n_angles_mx_my: 144
    materials:
      conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 30, ls: F,
             loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
      steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0,
              k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}
    section:
      B: 300
      H: 500
      bulk_material: conc
      n_fibers_y: 250
      rebars:
        - {name: A1, x: 50,  y: 50, diameter: 20, material: steel, embedded: true}
        - {name: A2, x: 117, y: 50, diameter: 20, material: steel, embedded: true}
        - {name: A3, x: 183, y: 50, diameter: 20, material: steel, embedded: true}
        - {name: A4, x: 250, y: 50, diameter: 20, material: steel, embedded: true}
    demands:
      - {name: G, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}
    combinations:
      - name: S
        components: [{ref: G, factor: 1.0}]
        sls:
          moduli: {base: 32837.0}
          limits: {kind: characteristic, fyk: 500.0, decompression: false}
    """)


@pytest.fixture(scope="module")
def point(tmp_path_factory):
    p = tmp_path_factory.mktemp("sls") / "m.yaml"
    p.write_text(_DOC, encoding="utf-8")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        out = run_sls(load_yaml(str(p)), n_points=30, biaxial=False)
    return next(iter(out["combinations"][0]["points"].values()))


def test_the_model_and_its_concrete_tension_are_stated(point):
    sm = point["service_model"]
    assert "uncracked" in sm["analysis"] and "unlimited" in sm["analysis"]
    # Reviewer's figure for this beam: +7.17 MPa (probe q10).
    assert sm["max_concrete_tension_MPa"] == pytest.approx(7.17, abs=0.1)
    assert sm["at_stage"] is not None


def test_the_console_report_states_them(point, capsys):
    print_sls_results(point)
    out = capsys.readouterr().out
    assert "linear, uncracked" in out
    assert "largest concrete tension: 7.1" in out
