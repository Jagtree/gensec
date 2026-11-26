"""Case runner for the coverage-closure pass (pass 12).
Each case = (label, thunk, expectation).  The coverage context is switched to the case label so that the final
report can name, for every line, the case that executed it.  Expectations:
  "raises"            : any Exception that is a deliberate refusal (ValueError, TypeError, KeyError, NotImplementedError,
                        LookupError or a gensec-defined exception); AttributeError / IndexError / ZeroDivisionError /
                        UnboundLocalError / NameError / AssertionError count as NOT deliberate (a crash).
  "raises:<Name>"     : an exception whose class name (or a base class name) is <Name>.
  callable(r)->bool   : the returned value satisfies the check (the check holds the independent reference).
  ("eq", value, tol)  : |r - value| <= tol (numbers) or r == value.
  "warns"             : returns and emits at least one warning (or prints WARNING / INFO to stdout).
  "runs"              : only reaching the line is claimed (used for no-physics lines: repr, printing, CLI plumbing)."""
import sys, os, io, json, contextlib, warnings, traceback
import coverage
RESULTS = []
CRASH = (AttributeError, IndexError, ZeroDivisionError, UnboundLocalError, NameError, AssertionError, RecursionError)
def _ctx(label):
    c = coverage.Coverage.current()
    if c is not None:
        try: c.switch_context(label)
        except Exception: pass
def case(probe, label, thunk, expect="runs", note=""):
    full = f"{probe}:{label}"; _ctx(full)
    out = io.StringIO(); r = exc = None; w = []
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        try:
            with contextlib.redirect_stdout(out): r = thunk()
        except BaseException as e:
            exc = e
        w = [str(x.message)[:200] for x in wl]
    _ctx(f"{probe}:<between>")
    printed = out.getvalue()
    names = [k.__name__ for k in type(exc).__mro__] if exc is not None else []
    if expect == "raises":
        ok = exc is not None and not isinstance(exc, CRASH) and isinstance(exc, Exception)
    elif isinstance(expect, str) and expect.startswith("raises:"):
        ok = exc is not None and expect.split(":", 1)[1] in names
    elif expect == "warns":
        ok = exc is None and (bool(w) or "WARNING" in printed or "INFO" in printed)
    elif expect == "runs":
        ok = exc is None or not isinstance(exc, CRASH)
    elif isinstance(expect, tuple) and expect[0] == "eq":
        try: ok = exc is None and (abs(float(r) - float(expect[1])) <= expect[2] if expect[2] is not None else r == expect[1])
        except Exception: ok = exc is None and r == expect[1]
    elif callable(expect):
        try: ok = exc is None and bool(expect(r))
        except Exception as e2: ok = False; exc = exc or e2
    else: ok = False
    det = (f"{type(exc).__name__}: {' '.join(str(exc).split())[:220]}" if exc is not None else (repr(r)[:160] if not isinstance(r, (type(None),)) else "")) 
    if w and not det: det = "warning: " + w[0][:160]
    elif w: det += " | warning: " + w[0][:120]
    if printed.strip() and not det: det = "printed: " + printed.strip().splitlines()[-1][:160]
    rec = {"probe": probe, "case": label, "ok": bool(ok), "expect": expect if isinstance(expect, str) else (repr(expect)[:60] if not callable(expect) else "check"), "detail": det, "note": note}
    RESULTS.append(rec)
    print(("ok   " if ok else "FAIL ") + f"{label} | {det[:230]}")
    return r
def save(probe):
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "baseline", "closure")
    os.makedirs(d, exist_ok=True)
    json.dump([r for r in RESULTS if r["probe"] == probe], open(os.path.join(d, probe + ".json"), "w"), indent=1)
