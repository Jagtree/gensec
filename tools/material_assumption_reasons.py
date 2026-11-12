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
}
# GENSEC-COMPLETE phase=41 utc=2026-11-12T20:58:21Z sha256=570880e830c6da6fdf1fd07bc0e19f8876d87e42ec84f77026158cc8f699ef87 body_lines=66
