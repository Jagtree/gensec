"""R-8: "no silent fallbacks" -- misspelt keys in rebar / tendon entries
and omitted mandatory data must be refused, not defaulted.
Reference: the project's own stated contract (README / io_yaml: unknown
keys are refused at top level, in materials, demands, output)."""
import pytest
import gs

SLAB = open("examples/example_strand_only_slab.yaml").read()


def _refused(text):
    try:
        gs.load(text)
    except Exception:
        return True
    return False


def test_tendon_misspelt_bonded_is_refused():
    assert _refused(SLAB.replace("bonded: true", "bounded: false"))


def test_tendon_misspelt_prestrain_is_refused():
    assert "eps_pe: 0.0060" in SLAB
    assert _refused(SLAB.replace("eps_pe: 0.0060", "eps_p: 0.0060"))


def test_tendon_without_prestrain_is_refused():
    lines = [l for l in SLAB.splitlines() if "eps_pe" not in l]
    assert _refused("\n".join(lines))


def test_rebar_misspelt_key_is_refused():
    y = gs.rect_yaml(300.0, 500.0, [(40, 600.0, [150])])
    assert "material: s, embedded: true}" in y
    assert _refused(y.replace("material: s, embedded: true}", "material: s, embedded: true, embeded: false}"))


def test_demand_without_axial_force_is_refused():
    y = gs.rect_yaml(300.0, 500.0, [(40, 600.0, [150])])
    assert "N_kN: 0.0, " in y
    assert _refused(y.replace("N_kN: 0.0, ", ""))
