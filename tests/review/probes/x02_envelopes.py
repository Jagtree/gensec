"""Envelopes (`envelopes:` block -> VerificationEngine.check_envelope), through `gensec run`.
Section of v16; at N = -800 kN, My = 0: ultimate Mx = -314.0 kNm.
  E_ok   : members (-800, -150), (-800, -250)            -> verified, governing the second
  E_fail : members (-800, -150), (-800, -600)            -> not verified (second is 1.9 x the capacity)
  E_fact : member ref D_in with factor 2.0 (-1600, -500) -> outside (capacity at -1600 kN ~ 349 kNm): not verified
  E_none : no member                                     -> nothing was checked: must not read 'verified'
Then: does a failed envelope reach verification_statistics.json (all_verified) and the exit code?"""
import sys, os, warnings, json, subprocess
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
def Y(envs):
    y = V.Y.replace("  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}\n  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}", "  - {name: D_in, N_kN: -800.0, Mx_kNm: -250.0, My_kNm: 0.0}")
    y = y.replace("generate_mx_my: true", "generate_mx_my: false").replace("generate_3d_surface: true", "generate_3d_surface: false").replace("generate_moment_curvature: true", "generate_moment_curvature: false")
    return y.replace("output:", "envelopes:\n" + envs + "output:")
ENV = {"E_ok": "  - name: E_ok\n    members:\n      - {N_kN: -800, Mx_kNm: -150, My_kNm: 0}\n      - {N_kN: -800, Mx_kNm: -250, My_kNm: 0}\n",
       "E_fail": "  - name: E_fail\n    members:\n      - {N_kN: -800, Mx_kNm: -150, My_kNm: 0}\n      - {N_kN: -800, Mx_kNm: -600, My_kNm: 0}\n",
       "E_fact": "  - name: E_fact\n    members:\n      - {ref: D_in, factor: 2.0}\n",
       "E_none": "  - name: E_none\n    members: []\n"}
def run(keys):
    out, js, names, d = gs.run_cli(Y("".join(ENV[k] for k in keys)), extra=("--n-points", "60"))
    return out, js, names
if __name__ == "__main__":
    for keys in (("E_ok", "E_fail", "E_fact"), ("E_none",), ("E_fail",)):
        out, js, names = run(keys)
        ej = [k for k in js if "envelope" in k.lower()]
        print(f"--- envelopes {keys}: files {ej} | exit text: {'Done.' in out} | tail: {out.strip().splitlines()[-1][:120] if out.strip() else ''}")
        for k in ej:
            v = js[k]; L = v.get("envelopes", v) if isinstance(v, dict) else v
            for e in (L if isinstance(L, list) else [L]):
                print("    ", {x: e[x] for x in e if x != "members"}, "| members:", [(m["name"], m["N_kN"], m["Mx_kNm"], m.get("eta_norm"), m.get("eta_norm_beta"), m.get("inside")) for m in e.get("members", [])])
        st = js.get("verification_statistics.json"); print("     statistics:", {k: st[k] for k in st if k in ("all_verified", "n_total", "n_fail", "n_pass", "eta_max")} if isinstance(st, dict) else st)
