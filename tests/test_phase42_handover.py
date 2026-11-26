"""Phase 42, S-9 (REVIEW_02 R-14, R-21): states handed over out of equilibrium.

R-14: after a ``grout`` event the SLS walk drops the tendon force from the
concrete (a centred tendon: -11.12 MPa before grouting, -0.65 MPa after).
SLS points after a grout are now *not computable* (not verified, with the
reason); the points before it are computed as before.
R-21: a ``retrofit`` tendon declared at sigma_pe > 0 with ``eps_pe: 0`` on
its section entry is absent from every state; the model is refused.
Repairs: roadmap 02 F47 T-4, T-5.
"""
import textwrap
import warnings

import pytest

from gensec.io_yaml import load_yaml
from gensec.solver.timeline_run import run_sls, run_timeline

_HEAD = textwrap.dedent("""\
    code: ec2
    schema_version: 1
    materials:
      conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 40, ls: F,
             loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28}
      strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F,
               diagram: inclined, NA: EC2, eps_ud_factor: 0.9,
               works_in_compression: false}
    section:
      B: 300
      H: 300
      bulk_material: conc
      n_fibers_y: 40
      tendons:
        - {name: P1, y: 150, x: 150, Ap: 1000, material: strand,
           eps_pe: %(eps_pe)s, bonded: true}
    demands:
      - {name: G, N_kN: -1.0, Mx_kNm: 0.0}
    """)

_GROUT = textwrap.dedent("""\
    construction_history:
      - load:   {demand: G}
      - stress: {tendons: [P1], sigma_p0: 1000.0}
      - point:  jacked
      - grout:  {tendons: [P1]}
      - point:  grouted
    combinations:
      - name: S
        at: [jacked, grouted]
        history_factors: {G: 1.0}
        gamma_P: 1.0
        components: []
        sls:
          moduli: {base: 30000.0}
          limits: {kind: characteristic, fyk: 450.0, decompression: false}
    """)

_RETROFIT = textwrap.dedent("""\
    construction_history:
      - retrofit:
          concrete: {eps0: -3.1902e-4, chi_x: 0.0, chi_y: 0.0,
                     x_ref: 150.0, y_ref: 150.0, age_days: 10000}
          tendons:
            P1: {sigma_pe: 1000.0, age_days: 9970}
      - point:  existing
      - load:   {demand: G}
    combinations:
      - name: S
        at: existing
        history_factors: {G: 1.0}
        gamma_P: 1.0
        components: []
    """)


def _load(tmp_path, body, eps_pe="0.0"):
    p = tmp_path / "m.yaml"
    p.write_text(_HEAD % {"eps_pe": eps_pe} + body, encoding="utf-8")
    return load_yaml(str(p))


def test_sls_point_after_grout_is_not_computable_and_before_is_computed(
        tmp_path):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        rec = run_sls(_load(tmp_path, _GROUT), n_points=30,
                      biaxial=False)["combinations"][0]
    jacked, grouted = rec["points"]["jacked"], rec["points"]["grouted"]
    c = jacked["stages"][-1]["concrete"]
    assert c["sigma_min_MPa"] == pytest.approx(-11.122, rel=0.02)   # statics
    assert grouted["verified"] is False
    assert "R-14" in grouted["not_computable"]
    assert rec["verified"] is False


def test_retrofit_prestress_absent_from_the_states_is_refused(tmp_path):
    data = _load(tmp_path, _RETROFIT)
    for run in (run_timeline, run_sls):
        with pytest.raises(NotImplementedError, match="R-21"):
            run(data, n_points=30, biaxial=False)
