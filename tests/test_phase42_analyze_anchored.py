"""Phase 42, S-6 (REVIEW_02 R-38, roadmap 02 D5b): analyze refuses anchored
combinations.

``gensec analyze`` resolves a combination from its components only; for a
combination anchored to the construction timeline (``at:``) the history
loads and the prestress were dropped and another load case was decomposed
(example_staged_cracking: N = 0, Mx = -390 kNm instead of -405 / -930).
Refused until the history is replayed (roadmap 02 F47 T-12).
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _analyze(example, tmp_path):
    env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "src"),
               MPLBACKEND="Agg", PYTHONIOENCODING="utf-8")
    return subprocess.run(
        [sys.executable, "-m", "gensec", "analyze",
         os.path.join(ROOT, "examples", example),
         "--output-dir", str(tmp_path)],
        cwd=str(tmp_path), env=env, capture_output=True, text=True,
        encoding="utf-8", timeout=600)


def test_anchored_combinations_are_refused_and_named(tmp_path):
    p = _analyze("example_staged_cracking.yaml", tmp_path)
    assert p.returncode == 1
    assert "outside GenSec's modelled scope" in p.stdout
    assert "'ULS_composite'" in p.stdout and "'SLS_char'" in p.stdout
    assert not (tmp_path / "analysis_results.json").exists()


def test_a_model_without_anchors_is_analysed(tmp_path):
    p = _analyze("example_input.yaml", tmp_path)
    assert p.returncode == 0, p.stdout[-1500:]
    assert (tmp_path / "analysis_results.json").exists()
