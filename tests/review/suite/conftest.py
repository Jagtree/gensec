"""Review suite of REVIEW_02 (audit/20271117/review_GenSec.zip), Phase 42 H-1.

Every test here carries the ``review`` marker (run alone with ``-m review``).
Reproducers listed in ``_xfail_registry.REPRODUCERS`` are marked
``xfail(strict=True)``: they assert the correct behaviour and fail until their
finding is fixed.  The oracles (all other tests) must stay green and are never
edited to follow the code; environment adaptations are listed in
``tests/review/README.md``.
"""
import os
import sys

import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "oracles"))
os.environ.setdefault("MPLBACKEND", "Agg")

from _xfail_registry import REPRODUCERS  # noqa: E402


def _local_id(item):
    return f"{os.path.basename(str(item.fspath))}::{item.name}"


def pytest_collection_modifyitems(config, items):
    for item in items:
        if not str(item.fspath).startswith(HERE):
            continue
        item.add_marker(pytest.mark.review)
        # The review measured its suite with --timeout=900 (dense reference
        # integrations); the project default is 60 s.  Environment adaptation.
        item.add_marker(pytest.mark.timeout(900))
        finding = REPRODUCERS.get(_local_id(item))
        if finding is not None:
            item.add_marker(pytest.mark.xfail(strict=True, reason=finding))


# The probes patch library modules in place (e.g. q21_interval_state.py,
# run by test_R23 through runpy, replaces posttension.grout_selfconsistent
# and never restores it).  In the reviewer's run the suite was alone; inside
# the project suite the patch leaked into later tests (Phase 42 POST:
# test_phase12_p3_closure x2 and test_phase40_physics F-2 failed with
# KeyError 'modmap' raised from the probe's wrapper).  Environment
# adaptation: every review test runs on a snapshot of the namespaces the
# probes patch, restored afterwards.  The probes themselves are unchanged.
_PATCHED_ROOTS = ("gensec", "scipy", "shapely")


def _import_gensec_modules():
    # A module first imported by a probe would not be in the snapshot, and
    # its patch could not be undone: every gensec module is imported once,
    # before any review test runs.
    import importlib
    import pkgutil
    import gensec
    for info in pkgutil.walk_packages(gensec.__path__, "gensec."):
        # gensec.__main__ runs the CLI on import (and exits): not a library
        # module, never patched by a probe.
        if info.name.rsplit(".", 1)[-1] == "__main__":
            continue
        try:
            importlib.import_module(info.name)
        except Exception:
            pass


def _namespaces():
    for name, mod in list(sys.modules.items()):
        if mod is None or not name.split(".")[0] in _PATCHED_ROOTS:
            continue
        yield mod
        for v in list(vars(mod).values()):
            if isinstance(v, type) and getattr(v, "__module__", "") == name:
                yield v


@pytest.fixture(autouse=True)
def _restore_patched_namespaces(request):
    if not str(request.node.fspath).startswith(HERE):
        yield
        return
    if not _IMPORTED:
        _import_gensec_modules()
        _IMPORTED.append(True)
    saved = [(ns, dict(vars(ns))) for ns in _namespaces()]
    yield
    for ns, before in saved:
        # Only replaced or removed names are put back: names added during
        # the test (lazily imported submodules, caches) are left alone.
        now = vars(ns)
        for k, v in before.items():
            if now.get(k, _MISSING) is not v:
                try:
                    setattr(ns, k, v)
                except (AttributeError, TypeError):
                    pass


_MISSING = object()
_IMPORTED = []
