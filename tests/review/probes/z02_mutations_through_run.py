"""The mutations the loader accepted (z01), confirmed through `gensec run`: is each refused later, or does it reach a verdict?
Base: the interval case of O-10 (stress -> grout -> 10000 d, one anchored combination C at t0 and t1; G = -1 kN... the
history load is replaced here by G = -100 kN so that a dropped factor is visible in the resultant: with the tendon
(-1300 kN at grout) the combination resultant at t0 is N = -100 kN of external load)."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import gs
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q
B = (Q.Y % {"wic": "false"}).replace("N_kN: -1.0", "N_kN: -100.0")
if "output:" not in B: B += "\noutput: {generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}\n"
CASES = {
 "baseline": B,
 "history factor of a misspelt demand (G -> Gg)": B.replace("history_factors: {G: 1.0}", "history_factors: {Gg: 1.0}"),
 "history factor omitted (history_factors: {})": B.replace("history_factors: {G: 1.0}", "history_factors: {}"),
 "history factor 8.0 on G (control: the factor acts)": B.replace("history_factors: {G: 1.0}", "history_factors: {G: 8.0}"),
 "history factor 8.0 on the misspelt name Gg": B.replace("history_factors: {G: 1.0}", "history_factors: {Gg: 8.0}"),
 "history factor 0.0 on G (control)": B.replace("history_factors: {G: 1.0}", "history_factors: {G: 0.0}"),
 "history factor NaN": B.replace("history_factors: {G: 1.0}", "history_factors: {G: .nan}"),
 "gamma_P omitted": B.replace("    gamma_P: 1.0\n", ""),
 "gamma_P NaN": B.replace("gamma_P: 1.0", "gamma_P: .nan"),
 "gamma_P negative": B.replace("gamma_P: 1.0", "gamma_P: -1.0"),
 "unknown key in load event": B.replace("- load:   {demand: G}", "- load:   {demand: G, factor: 3.0}"),
 "unknown key in stress event": B.replace("sigma_p0: 1300.0}", "sigma_p0: 1300.0, losses_pct: 20}"),
 "unknown key in interval": B.replace("      days: 10000\n", "      days: 10000\n      temperature: 40\n"),
 "interval days NaN": B.replace("days: 10000", "days: .nan"),
 "interval days negative": B.replace("days: 10000", "days: -10000"),
 "sigma_p0 negative": B.replace("sigma_p0: 1300.0", "sigma_p0: -1300.0"),
 "sigma_p0 above f_pk (2500 MPa)": B.replace("sigma_p0: 1300.0", "sigma_p0: 2500.0"),
 "at: unknown point": B.replace("at: [t0, t1]", "at: [t0, tX]"),
 "works_in_compression: 'false' (string)": B.replace("works_in_compression: false", "works_in_compression: 'false'"),
 "tendon bonded: 'false' (string)": B.replace("bonded: true", "bonded: 'false'"),
 "tendon Ap NaN": B.replace("Ap: 1000", "Ap: .nan"),
 "losses age omitted": B.replace("age: 28, ", ""),
 "losses curing omitted": B.replace(", curing: 3", ""),
}
def run(y):
    o, js, names, d = gs.run_cli(y, extra=("--n-points", "30"))
    if "Done." not in o or "[stderr]" in o: return "refused: " + next((l.strip() for l in reversed(o.strip().splitlines()) if l.strip() and not l.strip().startswith(("^", "[stderr]", "File", "raise", "...", ")"))), "")[:170]
    L = o.splitlines(); i = next((k for k, l in enumerate(L) if "Construction timeline active" in l), None)
    txt = " | ".join(l.strip() for l in L[i + 1:i + 4]) if i is not None else "no anchored block printed"
    return "ACCEPTED: " + txt
if __name__ == "__main__":
    for lab, y in CASES.items():
        if lab != "baseline" and y == B: print(f"{lab}: PROBE ERROR (input not modified)"); continue
        print(f"{lab}: {run(y)}")
