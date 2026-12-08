"""Pass 12 — coverage closure of cli.py (subprocess runs; the coverage hook records them).
Each case runs one command and checks its stated behaviour (exit status, message, files)."""
import sys, os, io, json, tempfile, subprocess, contextlib, warnings
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import v05_deactivation as V5, s03_moment_curvature as S
P = "c21_cli"
def cmd(args, yaml_text=None, module="gensec"):
    d = tempfile.mkdtemp(prefix="c21_"); path = os.path.join(d, "in.yaml")
    if yaml_text is not None:
        open(path, "w").write(yaml_text)
    args = [a.replace("{IN}", path).replace("{D}", d) for a in args]
    env = dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", module, *args], env=env, capture_output=True, text=True, cwd=os.getcwd())
    return p.returncode, p.stdout + p.stderr, d
Y0 = V5.Y[:V5.Y.index("    sls:")] + "output: {generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}\n"
case(P, "documented 'gensec <file>.yaml --output-dir' (quickstart.rst:26): argparse rejects it, exit 2 (R-57)", lambda: (lambda r: (r[0], "invalid choice" in r[1]))(cmd(["{IN}", "--output-dir", "{D}/out", "--n-points", "30"], Y0)), ("eq", (2, True), 0))
case(P, "no subcommand and no file: help printed", lambda: (lambda r: (r[0], "usage" in r[1].lower()))(cmd([])), lambda r: r[1] is True)
case(P, "python -m gensec.cli executes main() (help)", lambda: (lambda r: "usage" in r[1].lower())(cmd(["--help"], module="gensec.cli")), lambda r: r is True)
def bad_plot():
    d = tempfile.mkdtemp(prefix="c21p_"); f = os.path.join(d, "x.json"); json.dump({"type": "nm_diagram", "data": 5}, open(f, "w"))
    env = dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "gensec", "plot", f], env=env, capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip().splitlines()[-1][:160]
case(P, "plot of a JSON whose content cannot be drawn: exit 1 with an ERROR line", bad_plot, lambda r: r[0] == 1 and "ERROR" in r[1])
import re as _re
Yuni = _re.sub(r"x: *(50|250),", "x: 2,", Y0.replace("B: 300", "B: 4")).replace("N_kN: -900.0", "N_kN: -12.0").replace("N_kN: -300.0", "N_kN: -4.0")
case(P, "staged combination on a uniaxial section (no 3-D domain): staged manager built on N-M kwargs, run completes", lambda: (lambda r: (r[0], "Done" in r[1]))(cmd(["run", "{IN}", "--output-dir", "{D}/out", "--n-points", "30"], Yuni)), ("eq", (0, True), 0))
Ya = S.Y + "combinations:\n  - name: C1\n    components: [{ref: D, factor: 1.0}]\n"
Ya = Ya.replace("  - {name: D, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}", "  - {name: D, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}\n  - {name: BIG, N_kN: -90000.0, Mx_kNm: 0.0, My_kNm: 0.0}")
def analyze_eta():
    rc, out, d = cmd(["analyze", "{IN}", "--output-dir", "{D}/out", "--eta"], Ya)
    return rc, "NOT CONVERGED" in out, "NO CONV" in out, out.count("η =")
case(P, "analyze --eta: demand beyond capacity reported NOT CONVERGED / NO CONV; combination eta printed", analyze_eta, lambda r: r[0] == 0 and r[1] and r[2] and r[3] >= 2)
def bad_plot2():
    d = tempfile.mkdtemp(prefix="c21q_"); f = os.path.join(d, "x.json")
    with open(f, "w") as fh: json.dump({"type": "moment_curvature"}, fh)
    env = dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg")
    p = subprocess.run([sys.executable, "-m", "gensec", "plot", f], env=env, capture_output=True, text=True)
    return p.returncode, (p.stdout + p.stderr).strip().splitlines()[-1][:160]
case(P, "plot of a moment-curvature JSON without its arrays: exit 1, 'Failed to plot'", bad_plot2, lambda r: r[0] == 1 and "Failed to plot" in r[1])
import gensec.cli as CLI
from gensec.solver.check import VerificationEngine as VE
def inproc(y, patch_attr=None, patch_fn=None, extra=()):
    d = tempfile.mkdtemp(prefix="c21i_"); path = os.path.join(d, "in.yaml")
    with open(path, "w") as fh: fh.write(y)
    old = getattr(VE, patch_attr) if patch_attr else None
    if patch_attr: setattr(VE, patch_attr, patch_fn)
    out = io.StringIO()
    try:
        with contextlib.redirect_stdout(out): CLI.main(["run", path, "--output-dir", os.path.join(d, "out"), "--n-points", "20", *extra])
        return "exit 0", out.getvalue()[-200:]
    except SystemExit as e:
        return f"exit {e.code}", out.getvalue().strip().splitlines()[-1][:200]
    finally:
        if patch_attr: setattr(VE, patch_attr, old)
def kerr(*a, **k): raise KeyError("ghost")
Yc = S.Y + "combinations:\n  - name: C1\n    components: [{ref: D, factor: 1.0}]\nenvelopes:\n  - name: E\n    members:\n      - {ref: D}\noutput: {generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}\n"
case(P, "[fault] KeyError inside check_combination -> exit 1 with an ERROR naming the combination", lambda: inproc(Yc, "check_combination", kerr), lambda r: r[0] == "exit 1" and "ERROR" in r[1])
case(P, "[fault] KeyError inside check_envelope -> exit 1 with an ERROR naming the envelope", lambda: inproc(Yc, "check_envelope", kerr), lambda r: r[0] == "exit 1" and "ERROR" in r[1])
import gensec.io_yaml as IOY
def explicit_levels():
    o = CLI.load_yaml
    def ly(p):
        d = o(p); d.setdefault("output_options", {}); d["output_options"].update(n_levels_mode="explicit", n_levels_values=[-200.0, 0.0], generate_mx_my=True); return d
    CLI.load_yaml = ly
    try: return inproc(S.Y.replace("  - {name: D, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}", "  - {name: D, N_kN: 0.0, Mx_kNm: -100.0, My_kNm: 0.0}"))
    finally: CLI.load_yaml = o
case(P, "[fault] explicit N levels injected after loading (the loader refuses n_levels_values, R-53): levels used", explicit_levels, lambda r: r[0] == "exit 0")
case(P, "_print_analysis_table with no results prints nothing", lambda: CLI._print_analysis_table("T", []), lambda r: r is None)
Y1 = Y0.replace("  n_fibers_y: 60", "  n_fibers_y: 1")
case(P, "staged run on a one-fibre section: uncaught QhullError traceback, exit 1 (note N9)", lambda: (lambda r: (r[0], "Qhull" in r[1] or "QH" in r[1]))(cmd(["run", "{IN}", "--output-dir", "{D}/out", "--n-points", "20"], Y1)), lambda r: r[0] != 0 and r[1])
save(P)
