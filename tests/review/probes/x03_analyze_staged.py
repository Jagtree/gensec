"""`gensec analyze` on staged combinations (AnalysisEngine._analyze_staged), against statics.
(a) casting case of v13 with the engine's datum sign (+5.858e-4), third stage -500 kN centred at y = 250:
    stage base_alone : base carries -1020 kN (uniform -8.5 MPa), topping absent
    stage cast       : unchanged: base -1020 kN, topping 0
    stage loaded     : total -1520 kN ; forces by part must sum to the demand.
(b) deactivation case of v06 (factor 4.0): resultant by statics -2100 kN (R-39 predicts -2000.36)."""
import sys, os, warnings, subprocess, tempfile, re
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, v13_activate_bulk as V13, v06_deactivation_uls as V06
def analyze(y):
    d = tempfile.mkdtemp(prefix="gsan_"); p = os.path.join(d, "in.yaml"); open(p, "w").write(y)
    r = subprocess.run([sys.executable, "-m", "gensec", "analyze", os.path.abspath(p)], cwd=d, env=dict(os.environ, PYTHONPATH=os.path.abspath("src"), MPLBACKEND="Agg"), capture_output=True, text=True)
    return r.stdout + ("\n[stderr]" + r.stderr[-1200:] if r.returncode else ""), d
if __name__ == "__main__":
    e = 2e-3 * (1 - np.sqrt(0.5))
    out, d = analyze(V13.Y(e, -500.0, 0.0)); i = out.find("S  (") if "S  (" in out else out.find("Staged")
    print("(a)\n" + out[max(0, out.find("COMBINATION")):][:3500])
    out, d = analyze(V06.Y0.replace("components: [{ref: Q, factor: 1.0}]", "components: [{ref: Q, factor: 4.0}]"))
    print("(b)\n" + out[max(0, out.find("COMBINATION")):][:2500])
