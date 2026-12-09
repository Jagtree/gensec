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
    'symbol|src/gensec/solver/capacity.py|phi':
        'Phase 45 N-3: NMDiagram._phi / _solve_N_design read the capacity factor of the governing code through its capacity_factor slot on each solved state, and divide the target force by it; the name is the slot\'s value, no value is assumed or supplied here (a code whose slot gives none is refused).',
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
    # The (5.46) closed form: an independent check, never the engine.
    'default|src/gensec/materials/rheology.py|ec2_5106_closed_form.chi':
        'The closed form of EN 1992-1-1 (5.46) with that expression\'s own '
        'lumped chi; a check against the engine, never on a verdict path. '
        'The review imports it with this default.',
    'default|src/gensec/materials/rheology.py|ec2_5106_closed_form.k_r':
        'As ec2_5106_closed_form.chi: the second 0.8 of (5.46).',
    # ---- Phase 44 -------------------------------------------------------
    'clause|src/gensec/materials/codes.py|ntc':
        'Phase 44 L-4 / L-5 (R-4, R-42): NTC18Code serves the values its '
        'own text states (alpha_cc 0,85, gamma_c 1,5 of 4.1.2.1.1.1; '
        'gamma_P 1,0 of 2.6.1), each with the PDF page read.  The module '
        'is the code registry: naming the code whose slot this is, is '
        'the slot.',
    'clause|src/gensec/materials/steel.py|ec2':
        'Phase 44 L-2 (R-11): the Steel docstring cites EN 1992-1-1 '
        '3.2.7(2)a / Fig. 3.8 as quoted by REVIEW_02 R-11, to say where '
        'the shape of the hardening line comes from.  Prose in a '
        'docstring; the law reads only its declared constants (eps_uk, '
        'eps_su, k) and names no code in code.',
    'symbol|src/gensec/materials/ec2_bridge.py|fctm':
        'Phase 44 L-3 (D8): the bridge (the module that owns EN 1992-1-1) '
        'attaches f_ctm / E_cm under the code-neutral name '
        'mean_cracking_strain, so that solver/ reads no property of the '
        'code.  Read off the property object; nothing is assumed.',
    'symbol|src/gensec/materials/ec2_bridge.py|gamma_c':
        'Phase 44 L-4: factor_sources carries gamma_c with its source, '
        'beside alpha_cc / alpha_ct / k_t, so the report can print the '
        'partial factor and the document it came from -- the code\'s '
        '(law_factors) or the EN table.  Read off the property object; '
        'nothing is assumed.',
    # Phase 44 (A-6): the library defaults registered DEBT in Phase 43
    # (EC2RheologicalModel RH / cement_class / relaxation_class, fbpren
    # NA / ls / Ep / eps_ud_factor, RebarLayer.embedded, Tendon eps_pe /
    # embedded / bonded, GenericSection mesh_size / mesh_method,
    # LossModel.n_steps) are removed: the constructors require them.
    # What remains are placeholders resolved in __post_init__.
    'default|src/gensec/geometry/fiber.py|RebarLayer.As':
        'Placeholder resolved in __post_init__ from diameter and refused '
        'if still <= 0; the YAML loader requires a positive As or '
        'diameter (R-8, Phase 43).',
    'default|src/gensec/geometry/fiber.py|Tendon.Ap':
        'Placeholder resolved in __post_init__ from area_strand and '
        'refused if still <= 0; the YAML loader requires a positive Ap or '
        'area_strand (R-8, Phase 43).',
}
# GENSEC-COMPLETE phase=45 utc=2026-12-09T22:23:58Z sha256=502c6a9124d57f8d3bfcb15516370b2b2a4505b9a4565d39d96f0854c51ec6c7 body_lines=147
