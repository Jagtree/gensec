# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
r"""
Written reasons for material-assumption sites added after the baseline.

The baseline in ``material_assumption_baseline.txt`` is the debt as it
stood when Phase 29 first measured it.  It is not a target and not a
failure; it is a number.  This file exists so that the number cannot
grow in silence: every site added after the baseline must arrive with a
sentence saying why the engine is entitled to assume a material property
there, keyed by ``"<path>:<line>"``.

A reason is a claim about code.  When the code moves, the reason goes
stale, and the gate refuses a stale reason for the same purpose it
refuses an unexplained site: a register that disagrees with the tree
measures nothing.
"""

#: ``"category|module|name"`` -> why the assumption is admissible.
REASONS = {
    "clause|src/gensec/io_yaml.py|ec2":
        "Phase 37 removed the loader's normative defaults: 'ls', "
        "'loadtype', 'TypeConc', 'NA', 'time', 'Ep', 'eps_ud_factor' "
        "and 'diagram' are now read and never supplied.  The count "
        "rose from four to ten because each refusal names the EN 1992 "
        "clause the parameter belongs to, so the reader learns what "
        "the missing declaration governs instead of only that it is "
        "missing.  These sites assume nothing: they are the places "
        "where GenSec states that it will not assume, and the clause "
        "is named in the refusal rather than acted upon.",
    'concrete_type|src/gensec/materials/codes.py|Concrete':
        "Phase 40 (D0-2): EC2Code.compression_pivot states EN 1992-1-1 6.1(5) for the parabola-rectangle law of 3.1.7, i.e. the Concrete container, and None for any other bulk law.  A registry statement of which law the clause is written on; it reads the law's own declared eps_c2 / eps_cu2 and derives nothing.",
    'symbol|src/gensec/materials/codes.py|eps_c2':
        'Phase 40 (D0-2): the same site reads the declared eps_c2 and eps_cu2 of the material to state the pivot C of 6.1(5), (1 - eps_c2/eps_cu2) h.  Declared values, read; no value is assumed.',
    'clause|src/gensec/materials/codes.py|aci':
        'Phase 39 (AUD-I-1): ACI318Code._constant_defects names ACI 318-19 22.2.2.1 in the refusal of an eps_cu2 that is not 0.003.  The site refuses a constant; it assumes none.',
    'clause|src/gensec/materials/codes.py|ec2':
        'Phase 39 (AUD-I-1): EC2Code.laws documents which EN 1992-1-1 families (3.1.7, 3.3) the code admits.  A registry statement, read by the admission check; no value is derived from it.',
    'clause|src/gensec/materials/prestress_properties.py|ec2':
        'Phase 39 (AUD-B-2): gamma_s_prestress refuses an unrecognised limit state and names EN 1992-1-1 Table 2.1N / 2.4.2.4(2) in the refusal, where it used to fall back to 1.0 in silence.',
    'symbol|src/gensec/materials/codes.py|eps_cu2':
        'Phase 39 (AUD-I-1): ACI318Code._constant_defects reads the declared eps_cu2 to refuse it under ACI 318-19 when it is not -0.003.  It reads a declaration and supplies nothing.',
    'symbol|src/gensec/materials/concrete.py|eps_c2':
        'Phase 39 (AUD-B-4): Concrete.__post_init__ checks eps_c2 < 0 and eps_cu2 <= eps_c2 and names both in the refusal.  Consistency of declared values; nothing is assumed.',
    'symbol|src/gensec/materials/concrete.py|eps_cu2':
        'Phase 39 (AUD-B-4): the same check, eps_cu2 <= eps_c2, read and named in the refusal.',
    'symbol|src/gensec/materials/concrete.py|fck':
        'Phase 39 (AUD-B-4): Concrete.__post_init__ refuses fct >= fck (f_cm is a code derivation, not a container field, and no f_cm is below f_ck).  The declared fck is read; none is derived.',
    'symbol|src/gensec/materials/steel.py|f_p01d':
        'Phase 39 follow-up: PrestressingSteel.__post_init__ reads the '
        'declared f_p01d to refuse a non-positive value, eps_ud <= '
        'f_p01d/Ep and sigma_ud < f_p01d, and names it in the refusal.  '
        'It replaced the dataclass default 1391.3; nothing is assumed.',
    'symbol|src/gensec/materials/ec2_bridge.py|alpha_cc':
        'Phase 41 (M-10): concrete_from_class stores factor_sources = '
        '{"alpha_cc": (value, source), ...} so the report prints the '
        'annex value with its declared source.  It reads the value the '
        'annex resolution already gave and copies its source string; '
        'it derives and assumes nothing.',
    'symbol|src/gensec/materials/ec2_bridge.py|alpha_ct':
        'Phase 41 (M-10): the same factor_sources entry for alpha_ct, '
        'value and source read from the annex resolution, printed by '
        'the report.  Nothing is assumed.',

    # ---- Phase 43: code moved into rheology.py (R-9, R-48) -------------
    'clause|src/gensec/materials/rheology.py|ec2':
        'Phase 43 (R-9): ec2_5106_closed_form and the LUMP_CHI slot moved '
        'here from solver/losses.py, carrying their EN 1992-1-1 (5.46) '
        'citations; the EC2 provider is their home.  Nothing new assumed.',
    'symbol|src/gensec/materials/rheology.py|fck':
        'Phase 43: the EC2 provider\'s own fck, read in the moved closed '
        'form\'s neighbourhood and in the f_ck <= 0 refusal of '
        'EC2ReferenceModulus (R-58 #2).  A refusal, not an assumption.',
    'symbol|src/gensec/materials/rheology.py|phi':
        'Phase 43: phi is the argument of the moved (5.46) closed form '
        'and the declared-rule name routed through _stated in J (R-48). '
        'Read, never supplied.',

    # ---- Phase 43 (I-13): every default needs a written reason ---------
    # Result containers: an empty field of a result object, not a value
    # chosen for a caller.
    'default|src/gensec/solver/losses.py|IntervalLosses.chi':
        'Result container: default_factory=dict, filled by the AAEM walk.',
    'default|src/gensec/solver/losses.py|IntervalLosses.phi':
        'Result container: default_factory=dict, filled by the AAEM walk.',
    'default|src/gensec/solver/prestress_transfer.py|PretensionTransferResult.Ap':
        'Result container: an empty array, filled by the transfer solve.',
    'default|src/gensec/solver/posttension.py|_stressing_view.bonded':
        'An empty tuple of tendon names (no tendon bonded yet), not a '
        'bonded flag chosen for one.',
    # Numerical resolutions.
    'default|src/gensec/materials/base.py|aging_coefficient.n_steps':
        'Numerical resolution of the Volterra inversion (100: chi '
        'converged to 1.4e-4), not a physical or normative parameter.',
    'default|src/gensec/materials/base.py|relaxation_function.n_steps':
        'Numerical resolution of the integration grid, not a physical or '
        'normative parameter.',
    'default|src/gensec/solver/losses.py|LossModel.n_steps':
        'Numerical resolution (read only with chi from_J).  Kept: the '
        'review oracle O-24 uses chi from_J without it (Phase 43, '
        'measured).',
    # The (5.46) closed form: an independent check, never the engine.
    'default|src/gensec/materials/rheology.py|ec2_5106_closed_form.chi':
        'The closed form of EN 1992-1-1 (5.46) with that expression\'s own '
        'lumped chi; a check against the engine, never on a verdict path. '
        'The review imports it with this default.',
    'default|src/gensec/materials/rheology.py|ec2_5106_closed_form.k_r':
        'As ec2_5106_closed_form.chi: the second 0.8 of (5.46).',
    # Library defaults the YAML contract refuses, kept for library
    # callers: the review's oracles construct these objects without them
    # (Phase 43, measured) and are not edited.  DEBT, to close when the
    # oracles are revised (roadmap 02 Phase 49).
    'default|src/gensec/materials/rheology.py|__init__.RH':
        'DEBT: EC2RheologicalModel default.  YAML losses_models requires '
        'RH (DECLARATIONS_REQUIRED, R-9); review probes and oracle O-03 '
        'construct the provider without it.',
    'default|src/gensec/materials/rheology.py|__init__.cement_class':
        'DEBT: as __init__.RH (cement_class is in DECLARATIONS_REQUIRED).',
    'default|src/gensec/materials/rheology.py|__init__.relaxation_class':
        'DEBT: no document of the review suite declares it, so it is '
        'neither required in YAML nor removable here (Phase 43, '
        'measured; for ratification).',
    'default|src/gensec/materials/prestress_properties.py|__init__.NA':
        'DEBT: fbpren default.  The YAML prestressing_steel_ec2 material '
        'requires NA; oracle O-21 (test_O14_O23) calls fbpren without it.',
    'default|src/gensec/materials/prestress_properties.py|__init__.ls':
        'DEBT: as __init__.NA (fbpren; YAML requires ls).',
    'default|src/gensec/materials/prestress_properties.py|__init__.Ep':
        'DEBT: as __init__.NA (fbpren; YAML requires Ep or a class).',
    'default|src/gensec/materials/prestress_properties.py|__init__.eps_ud_factor':
        'DEBT: as __init__.NA (fbpren; YAML requires eps_ud_factor).',
    'default|src/gensec/geometry/fiber.py|RebarLayer.As':
        'Placeholder resolved in __post_init__ from diameter and refused '
        'if still <= 0; the YAML loader requires a positive As or '
        'diameter (R-8, Phase 43).',
    'default|src/gensec/geometry/fiber.py|Tendon.Ap':
        'Placeholder resolved in __post_init__ from area_strand and '
        'refused if still <= 0; the YAML loader requires a positive Ap or '
        'area_strand (R-8, Phase 43).',
    'default|src/gensec/geometry/fiber.py|RebarLayer.embedded':
        'DEBT: the review oracles write bars without embedded; the YAML '
        'loader keeps it optional (Phase 43, for ratification) and types '
        'it.',
    'default|src/gensec/geometry/fiber.py|Tendon.embedded':
        'DEBT: as RebarLayer.embedded.',
    'default|src/gensec/geometry/fiber.py|Tendon.eps_pe':
        'Library default only: the YAML loader requires eps_pe (R-8, '
        'Phase 43).  DEBT for library callers.',
    'default|src/gensec/geometry/fiber.py|Tendon.bonded':
        'Library default only: the YAML loader requires bonded (R-8, '
        'Phase 43).  DEBT for library callers.',
    'default|src/gensec/geometry/geometry.py|GenericSection.mesh_size':
        'Library default only: the YAML loader requires mesh_size for a '
        'shape section (R-33, Phase 43).  DEBT for library callers.',
    'default|src/gensec/geometry/geometry.py|GenericSection.mesh_method':
        'DEBT: review probes used by oracles build shape sections without '
        'mesh_method; kept optional in YAML (Phase 43, for ratification).',
}
# GENSEC-COMPLETE phase=43 utc=2026-12-07T19:22:11Z sha256=897adf09e5c4edc2be4e9ad3ed35cb75eaa388c6775417a7ae50bbf292af7920 body_lines=160
