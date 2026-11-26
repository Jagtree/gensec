"""R-17: an anchored (timeline) combination that is NOT VERIFIED must appear
in the exported verdict.  Input tests/review/probes/R17_anchored_fail.yaml: the
combination carries N = -17000 kN on a section whose squash load is
180000*25.5 + 60000*17 = 5610 kN; both plain demands are inside."""
import json, os, subprocess, sys


def test_all_verified_is_false_when_an_anchored_combination_fails(tmp_path):
    env = dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "gensec", "run",
                        "tests/review/probes/R17_anchored_fail.yaml",
                        "--output-dir", str(tmp_path)],
                       env=env, capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-800:]
    assert "ULS_anchored: governing point 'service'" in p.stdout
    assert "(NOT VERIFIED)" in p.stdout
    stats = json.load(open(tmp_path / "verification_statistics.json"))
    assert stats["all_verified"] is False
