"""Every entry of the reproducer registry names a test that exists.

A renamed or removed reproducer would otherwise leave a dead registry entry
and its finding would look open forever.  Parametrised ids are checked on the
function name; the parameter is checked by collection itself (an xfail on a
missing id is never applied).
"""
import ast
import os
import re

from _xfail_registry import REPRODUCERS

HERE = os.path.dirname(os.path.abspath(__file__))


def _functions(path):
    tree = ast.parse(open(path, encoding="utf-8").read())
    return {n.name for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}


def test_every_registry_entry_names_an_existing_test():
    missing = []
    for nodeid, finding in REPRODUCERS.items():
        fname, func = nodeid.split("::", 1)
        func = func.split("[", 1)[0]
        path = os.path.join(HERE, fname)
        if not os.path.exists(path) or func not in _functions(path):
            missing.append(nodeid)
    assert missing == []


def test_every_registry_entry_names_a_finding():
    bad = [k for k, v in REPRODUCERS.items() if not re.fullmatch(r"R-\d+", v)]
    assert bad == []
