"""Non-finite numbers in demands and combinations through `gensec run` (section of v16; D1 = (-800, -150, +40) is inside).
A NaN or infinite action is not a load case: every one of these must be refused, or at least never read 'verified'."""
import sys, os, warnings, json
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import gs, v16_exports as V
B = V.Y.replace("generate_mx_my: true", "generate_mx_my: false").replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
D2 = "  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}"
CASES = {
 "demand Mx = NaN":        B.replace(D2, "  - {name: D2, N_kN: 200.0, Mx_kNm: .nan, My_kNm: 0.0}"),
 "demand N = +inf":        B.replace(D2, "  - {name: D2, N_kN: .inf, Mx_kNm: -60.0, My_kNm: 0.0}"),
 "combination factor NaN": B.replace("output:", "combinations:\n  - name: C\n    components: [{ref: D1, factor: 1.0}, {ref: D2, factor: .nan}]\noutput:"),
 "combination factor inf": B.replace("output:", "combinations:\n  - name: C\n    components: [{ref: D1, factor: 1.0}, {ref: D2, factor: .inf}]\noutput:"),
 "staged, last stage factor NaN": B.replace("output:", "combinations:\n  - name: C\n    stages:\n      - name: s1\n        components: [{ref: D1, factor: 1.0}]\n      - name: s2\n        components: [{ref: D2, factor: .nan}]\noutput:"),
 "staged, first stage factor NaN": B.replace("output:", "combinations:\n  - name: C\n    stages:\n      - name: s1\n        components: [{ref: D2, factor: .nan}]\n      - name: s2\n        components: [{ref: D1, factor: 1.0}]\noutput:"),
 "envelope member Mx = NaN": B.replace("output:", "envelopes:\n  - name: E\n    members:\n      - {N_kN: -800, Mx_kNm: .nan, My_kNm: 0}\noutput:"),
}
def run(y):
    o, js, names, d = gs.run_cli(y, extra=("--n-points", "30"))
    if "Done." not in o: return "refused: " + [l for l in o.strip().splitlines() if l.strip()][-1][:140], None
    out = {}
    ds = js.get("demand_summary.json"); L = ds if isinstance(ds, list) else (ds or {}).get("demands", [])
    for r in L:
        if r["name"] == "D2": out["demand D2"] = {k: r.get(k) for k in ("verified", "inside", "eta_norm", "eta_norm_beta")}
    for f, key in (("combination_summary.json", "combinations"), ("envelope_summary.json", "envelopes")):
        for r in (js.get(f) or {}).get(key, []): out[r["name"]] = {k: r.get(k) for k in ("verified", "inside", "eta_governing", "eta_max", "resultant") if k in r}
    st = js.get("verification_statistics.json") or {}
    return out, {k: st.get(k) for k in ("all_verified", "n_fail", "n_total")}
if __name__ == "__main__":
    for lab, y in CASES.items():
        assert y != B, lab
        r, st = run(y); print(f"{lab:32s}: {r} | statistics {st}")
