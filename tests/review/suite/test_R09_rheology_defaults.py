"""R-9: "no normative defaults" -- a loss model that does not declare
its ambient humidity, cement class, relaxation class, ageing coefficient
or relaxation reduction must be refused.  Reference: project contract;
the values injected are those of EN 1992-1-1 (RH is an exposure datum of
Annex B, cement class 3.1.2(6), relaxation class 3.3.2(4), chi = 0.8 and
the 0.8 on relaxation are the two constants of (5.46))."""
import re
import warnings
import pytest
import gs

SRC = open("examples/example_composite_losses.yaml").read()


def _strip(text, key):
    out = re.sub(r"\n[ \t]*%s:[^\n]*" % re.escape(key), "", text)
    assert out != text
    return out


@pytest.mark.parametrize("key", ["RH", "cement_class", "chi",
                                 "relaxation_reduction"])
def test_loss_model_key_is_mandatory(key):
    text = _strip(SRC, key)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            gs.load(text)
        except Exception:
            return
    pytest.fail(f"losses_models accepted without {key!r}")
