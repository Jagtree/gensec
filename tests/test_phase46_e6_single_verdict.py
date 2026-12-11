r"""Phase 46 E-6 (REVIEW_02 R-1, R-17, R-40): one verdict, issued once.

1. Every value written under the key ``verified`` in ``src/gensec`` is
   issued by :func:`~gensec.solver.verdict.issue_verdict` or aggregated by
   :func:`~gensec.solver.verdict.all_verified`, or is a copy of a verdict
   already issued (``r["verified"]``, ``r.get("verified") is True``, ...).
   The one exception is the SLS stress verdict (``solver/sls.py``): a
   pass/fail of stress checks against declared limits, not the domain
   verdict of D1(i).
2. CLI, API and server give the same verdict on the same input.
"""
import ast
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src" / "gensec"
sys.path.insert(0, str(ROOT / "tests" / "review" / "oracles"))

#: Not the D1(i) domain verdict: the SLS stress checks of a stage.
EXEMPT = {"solver/sls.py"}

_ISSUERS = {"issue_verdict", "all_verified"}


def _is_copy(node):
    r"""An expression that reads a verdict already issued."""
    for sub in ast.walk(node):
        if isinstance(sub, ast.Constant) and sub.value == "verified":
            return True
        if isinstance(sub, ast.Attribute) and sub.attr == "verified":
            return True
    return False


def _is_issued(node):
    for sub in ast.walk(node):
        if isinstance(sub, ast.Call):
            f = sub.func
            name = f.id if isinstance(f, ast.Name) else getattr(f, "attr", "")
            if name in _ISSUERS:
                return True
    return False


def _verdict_writes(tree):
    r"""``(line, value)`` of every value stored under ``verified``."""
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            for k, v in zip(node.keys, node.values):
                if isinstance(k, ast.Constant) and k.value == "verified":
                    yield node.lineno, v
        elif isinstance(node, ast.Assign):
            for t in node.targets:
                if (isinstance(t, ast.Subscript)
                        and isinstance(t.slice, ast.Constant)
                        and t.slice.value == "verified"):
                    yield node.lineno, node.value
        elif isinstance(node, ast.keyword) and node.arg == "verified":
            yield node.value.lineno, node.value


def test_every_verdict_is_issued_or_copied():
    bad = []
    for path in sorted(SRC.rglob("*.py")):
        rel = path.relative_to(SRC).as_posix()
        if rel in EXEMPT:
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for line, value in _verdict_writes(tree):
            if not (_is_issued(value) or _is_copy(value)):
                bad.append(f"{rel}:{line}: {ast.unparse(value)}")
    assert not bad, "verdicts written outside issue_verdict:\n" + \
        "\n".join(bad)


def test_not_computable_is_not_verified():
    from gensec.solver.verdict import issue_verdict
    assert issue_verdict(inside=True, etas=[0.5]) is True
    assert issue_verdict(inside=True, etas=[0.5],
                         not_computable="unknown force") is False


# ------------------------------------------------------------------
#  Parity: CLI, API, server
# ------------------------------------------------------------------

AS = 314.16
DEM = [("inside", -500.0, 80.0, 10.0), ("bend_out", -500.0, 400.0, 0.0),
       ("tension_x2", 1475.0, 0.0, 0.0), ("origin", 0.0, 0.0, 0.0)]


@pytest.fixture(scope="module")
def doc():
    import gs
    layers = [(40, 3 * AS, [40, 150, 260]), (460, 3 * AS, [40, 150, 260])]
    y = gs.rect_yaml(300.0, 500.0, layers, nfy=50, nfx=30, esu=0.01,
                     demands=DEM)
    # No figures: the verdict is what is compared.
    y = y.replace("output:\n", "output:\n  generate_mx_my: false\n"
                  "  generate_3d_surface: false\n"
                  "  generate_moment_curvature: false\n", 1)
    y += ("\ncombinations:\n  - name: C_in\n    components:\n"
          "      - {ref: inside, factor: 1.0}\n"
          "  - name: C_out\n    components:\n"
          "      - {ref: bend_out, factor: 1.0}\n"
          "envelopes:\n  - name: ENV\n    members:\n"
          "      - {ref: inside}\n      - {ref: bend_out}\n")
    return y


def _cli(y):
    import gs
    out, js, names, _ = gs.run_cli(y)
    assert "verification_summary.json" in js, (out, names)
    v = js["verification_summary.json"]
    got = {r["name"]: r["verified"] for r in v["demands"]}
    got.update({r["name"]: r["verified"] for r in v["combinations"]})
    got.update({r["name"]: r["verified"] for r in v["envelopes"]})
    return got


def _rows(result):
    return {r["name"]: r["status"] != "fail" for r in result}


def test_cli_api_server_give_the_same_verdict(doc):
    from fastapi.testclient import TestClient
    from gensec import api
    from gensec.server import create_app
    cli = _cli(doc)
    a = _rows([r.model_dump() for r in api.analyze(yaml_text=doc).verification])
    resp = TestClient(create_app()).post("/api/analyze",
                                         json={"yaml_text": doc})
    assert resp.status_code == 200, resp.text
    srv = _rows(resp.json()["verification"])
    assert cli == a == srv, json.dumps({"cli": cli, "api": a, "server": srv})
    # the hand facts: inside / origin verified, the rest not
    assert cli["inside"] and cli["C_in"] and cli["origin"]
    assert not (cli["bend_out"] or cli["tension_x2"] or cli["C_out"]
                or cli["ENV"])


def test_verify_point_agrees(doc):
    from gensec import api
    for name, N, Mx, My in DEM:
        p = api.verify_point(N, Mx, My, yaml_text=doc)
        assert (p.status != "fail") == (name in ("inside", "origin")), name
