"""Phase 42, H-4 (W-1): the CLI writes its reports whatever the stdout encoding.

Before the fix, ``gensec analyze`` with stdout redirected to a cp1252 stream
(the Windows default for a file or a pipe) stopped at the first eta with
``UnicodeEncodeError``; ``main`` caught it as a ``ValueError`` and printed
it as a rejected input, exit 1.  Found while running the REVIEW_02 oracle
O-42 on Windows (audit/20271117/ROADMAP_POST_REVIEW_02.md, section 7).
"""
import io
import os
import subprocess
import sys

import pytest

from gensec import cli

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


@pytest.mark.parametrize("extra, symbol", [([], "ε"),          # epsilon
                                           (["--eta"], "η")])  # eta
def test_analyze_with_a_cp1252_stdout_runs(tmp_path, extra, symbol):
    env = dict(os.environ,
               PYTHONPATH=os.path.join(ROOT, "src"),
               MPLBACKEND="Agg",
               PYTHONIOENCODING="cp1252",
               PYTHONUTF8="0")
    p = subprocess.run(
        [sys.executable, "-m", "gensec", "analyze",
         os.path.join(ROOT, "examples", "example_input.yaml"),
         "--output-dir", str(tmp_path), *extra],
        cwd=str(tmp_path), env=env, capture_output=True, timeout=600)
    out = p.stdout.decode("utf-8", "replace")
    assert p.returncode == 0, out[-2000:] + p.stderr.decode("utf-8", "replace")[-2000:]
    assert "codec can't encode" not in out
    assert symbol in out            # the symbol reached the stream intact


def test_utf8_stdio_reconfigures_a_legacy_stream(monkeypatch):
    raw = io.BytesIO()
    legacy = io.TextIOWrapper(raw, encoding="cp1252")
    monkeypatch.setattr(sys, "stdout", legacy)
    cli._utf8_stdio()
    print("η ε χ", end="")
    sys.stdout.flush()
    monkeypatch.undo()
    assert raw.getvalue().decode("utf-8") == "η ε χ"
