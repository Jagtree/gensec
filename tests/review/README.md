# REVIEW_02 suite

Imported in Phase 42 (H-1) from `audit/20271117/review_GenSec.zip`
(`review/tests`, `review/oracles`, `review/probes`,
`review/baseline/closure/CLOSURE.md`). The report is
`audit/20271117/REVIEW_GenSec.md`; the campaign plan is
`audit/20271117/ROADMAP_POST_REVIEW_02.md`; the status of each finding is
`audit/20271117/TRACKER.csv`.

| Path | Content |
|---|---|
| `suite/test_O*`, `suite/test_pass*::test_O*`, other non-registered tests | **oracles**: independent references. They pass and must stay green. Never edit one to follow the code. |
| `suite/_xfail_registry.py` | the **reproducers** (84 on 2026-11-26), applied as `xfail(strict=True, reason="R-n")` by `suite/conftest.py` |
| `oracles/` | the reviewer's reference integrations and helpers |
| `probes/` | the evidence scripts the tests import (`.py`, `.yaml`, `.npy`, `.json`); their recorded `.stdout.txt` stay in the zip |
| `baseline/closure/CLOSURE.md` | coverage closure of the review (read by O-61) |

Run alone: `pytest -m review` from the repository root (paths are relative to
the root). Run time ≈ 35 min on the development machine.

## Closing a finding

1. The fix makes the reproducer pass, so the run fails as XPASS(strict).
2. In the same commit, remove the entry from `suite/_xfail_registry.py` and
   set the row of `audit/20271117/TRACKER.csv` to `fixed` (commit, test).

A finding stopped by a refusal (Phase 42 safety stops) stays `mitigated` and
keeps its entry unless its reproducer asserts exactly that refusal.

## Environment adaptations (the only edits to the reviewer's files)

| File | Change | Reason |
|---|---|---|
| all files | `review/probes/` → `tests/review/probes/` in path literals and docstrings | new location |
| `suite/test_R37_R45_pass6.py` | `ROOT` goes up three levels instead of two | the suite is one level deeper |
| `suite/test_pass12.py` (O-61) | `open(..., encoding="utf-8")` | on Windows the default encoding is cp1252 and `CLOSURE.md` is UTF-8 |
| `suite/conftest.py` | rewritten: `review` marker, xfail registry, `timeout(900)` per test | the review ran with `--timeout=900`; the project default is 60 s |
| `suite/_xfail_registry.py`, `suite/test_xfail_registry.py` | new | registry and its consistency check |
| `suite/conftest.py` | autouse fixture: snapshot of the `gensec`/`scipy`/`shapely` module and class namespaces, replaced names restored after each review test | the probes patch library functions in place (q21 via test_R23 never restores `posttension.grout_selfconsistent`); alone that was harmless, inside the project suite it leaked into test_phase12_p3_closure ×2 and test_phase40 F-2 (`KeyError: 'modmap'`) |
