"""`gensec plot <file>` on every JSON the run of v16 exports: does each one re-plot, and which are refused."""
import sys, os, warnings, subprocess
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'oracles'))
import gs, v16_exports as V
out, js, names, d = gs.run_cli(V.Y, extra=("--n-points", "40"))
env = dict(os.environ, PYTHONPATH="src", MPLBACKEND="Agg")
for fn in sorted(n for n in names if n.endswith(".json")):
    o = os.path.join(d, "replot_" + fn.replace(".json", ".png"))
    p = subprocess.run([sys.executable, "-m", "gensec", "plot", os.path.join(d, "out", fn), "-o", o], env=env, capture_output=True, text=True)
    msg = (p.stdout + p.stderr).strip().splitlines()
    print(f"{fn:32s} rc={p.returncode} png={'yes' if os.path.exists(o) else 'no '} | {msg[-1][:170] if msg else ''}")
