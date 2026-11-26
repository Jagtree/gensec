"""Phase 42, H-3 (REVIEW_02 R-13, part): ``_version.py`` is not tracked.

setuptools_scm rewrites ``src/gensec/_version.py`` on every install
(``version_file`` in pyproject.toml), so a tracked copy made ``uv sync``
dirty the tree -- and the tracked copy was stale (0.4.1.dev19, the commit of
``main`` at Phase 12).  The version now has one resolution, in
``gensec/__init__`` (package metadata first); ``api`` and the timeline dump
read it from there instead of importing the generated file directly.
"""
import os
import subprocess
import sys

import gensec
from gensec import api

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _git(*args):
    return subprocess.run(["git", "-C", ROOT, *args], capture_output=True,
                          text=True)


def test_version_file_is_neither_tracked_nor_reported_as_untracked():
    assert _git("ls-files", "src/gensec/_version.py").stdout.strip() == ""
    assert _git("check-ignore", "-q", "src/gensec/_version.py").returncode == 0


def test_api_reports_the_package_version():
    assert api.__version__ == gensec.__version__


def test_api_and_dump_import_without_the_generated_file():
    code = ("import sys; sys.modules['gensec._version'] = None\n"
            "import gensec, gensec.api, gensec.output.timeline_dump\n"
            "assert gensec.api.__version__ == gensec.__version__\n")
    env = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "src"),
               MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-c", code], env=env,
                       capture_output=True, text=True, timeout=300)
    assert p.returncode == 0, p.stderr[-2000:]
