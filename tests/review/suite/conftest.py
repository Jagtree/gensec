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
