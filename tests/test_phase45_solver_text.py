"""Phase 45 N-1 (D8, user decision 2026-12-09): ``solver/`` names no code
and cites no norm clause, in its docstrings and comments too.  The
citations live in the norm modules that provide the slots
(``materials/``).  The code side is ``test_phase44_norm_interface::
test_solver_code_names_no_code``.

The one exception is the re-export of the (5.46) closed form the review
imports from ``solver.losses``, with its own comment (Phase 43/44)."""
import ast
import glob
import io
import re
import tokenize

CODE = re.compile(r"ec ?2|\baci\b|aci ?318|ntc|en ?199\d|eurocode|"
                  r"(?<!mathrm\{)\bfib\b|"
                  r"model ?code|mc ?20\d\d|pren|en ?10\d\d\d|circolare|"
                  r"\bcsa\b|\bdin\b|\bbs ?8\d\d\d|aashto", re.I)
# a norm clause: three-level number, a numbered paragraph, an equation
# number; two-level section signs are the handoff documents' (12_0 §2)
CLAUSE = re.compile(r"(?<![\w.])\d+\.\d+\.\d+(?:\.\d+)*(?:\(\d+\))?(?![\w.])|"
                    r"§ ?\d+\.\d+(?:\.\d+)*\(\d+\)|"
                    r"\(\d\.\d+[a-z]?\)|\bannex [a-z]\b", re.I)

ALLOWED = {
    ("losses.py", "# review's suite imports it from here).  It lives in the "
                  "EC2 module since"),
    ("losses.py", "from ..materials.rheology import ec2_5106_closed_form  "
                  "# noqa: F401"),
}


def _text_lines(src):
    out = set()
    for n in ast.walk(ast.parse(src)):
        if isinstance(n, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef,
                          ast.ClassDef)) and n.body \
                and isinstance(n.body[0], ast.Expr) \
                and isinstance(n.body[0].value, ast.Constant) \
                and isinstance(n.body[0].value.value, str):
            e = n.body[0]
            out.update(range(e.lineno, e.end_lineno + 1))
    for t in tokenize.generate_tokens(io.StringIO(src).readline):
        if t.type == tokenize.COMMENT:
            out.add(t.start[0])
    return out


def _hits():
    hits = []
    for p in sorted(glob.glob("src/gensec/solver/*.py")):
        name = p.replace("\\", "/").split("/")[-1]
        src = open(p, encoding="utf-8").read()
        lines = src.splitlines()
        for i in sorted(_text_lines(src)):
            s = lines[i - 1].strip()
            if s.startswith("# GENSEC-COMPLETE"):
                continue        # a digest: hex can spell anything
            if (CODE.search(s) or CLAUSE.search(s)) \
                    and (name, s) not in ALLOWED:
                hits.append((name, i, s))
    return hits


def test_solver_text_names_no_code_and_no_clause():
    assert _hits() == []


def test_the_patterns_catch_what_they_are_for():
    for s in ("EN 1992-1-1 (5.46)", "EC2 §5.10.5.1", "NTC 2018",
              "ACI 318-19", "the Eurocode's", "§3.1.4(4)", "fib Model Code",
              "Annex B"):
        assert CODE.search(s) or CLAUSE.search(s), s
    for s in ("``12_0`` §2", "13_0 §8.1", r"\mathrm{fib}", "v2.1 spec",
              "0.45 f_ck", "phase 4.5"):
        assert not (CODE.search(s) or CLAUSE.search(s)), s


def test_the_exception_is_still_needed():
    # if the re-export goes, its allowance goes too
    src = open("src/gensec/solver/losses.py", encoding="utf-8").read()
    assert "import ec2_5106_closed_form" in src


def test_the_moved_citations_live_in_the_norm_modules():
    src = open("src/gensec/materials/codes.py", encoding="utf-8").read()
    assert "§5.10.5.1" in src and "§4.1.8.1.2" in src
