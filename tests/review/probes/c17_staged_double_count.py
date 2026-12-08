"""R-56 evidence: a prestress action declared at one stage stays in the cumulative demand; when a later stage gives
the same bonded tendon its prestrain (eps_override), the force is counted twice, and the loader's guard
(_refuse_prestress_counted_twice) checks only the stage that declares the action.
300x300 C40, centric strand P1 (Ap 1000), G = -1 kN.  Variants of a two-stage combination (a: G + action, b: eps_override):
  A  action at a, eps_override 0.005 at b                         (double count at b)
  B  A + cancelling action by ref at b                            (refused by the guard)
  C  A + cancelling action located by x/y at b                    (the only accepted way to cancel)
  R  reference: no action at a, eps_override 0.005 at b           (the physical state at b)"""
import sys, os, io, contextlib, warnings
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import gs
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q
QY = Q.Y % {"wic": "false"}
base = QY[:QY.index("construction_history:")] + "output: {generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}\n"
def combo(a_act, b_act):
    return base + ("combinations:\n  - name: S\n    stages:\n      - name: a\n        components: [{ref: G, factor: 1.0}]\n" + (f"        prestress_actions: [{a_act}]\n" if a_act else "")
                   + "      - name: b\n        components: []\n" + (f"        prestress_actions: [{b_act}]\n" if b_act else "") + "        section_ops: {eps_override: {P1: 0.005}}\n")
V = {"A": combo("{ref: P1, P_kN: 1300.0}", None), "B": combo("{ref: P1, P_kN: 1300.0}", "{ref: P1, P_kN: -1300.0}"),
     "C": combo("{ref: P1, P_kN: 1300.0}", "{x: 150, y: 150, P_kN: -1300.0}"), "R": combo(None, None)}
for k, y in V.items():
    out, js, names, d = gs.run_cli(y, extra=("--n-points", "30"))
    c = js.get("combination_summary.json")
    if not c:
        print(k, "refused:", " ".join(out.strip().splitlines()[-3:])[:260]); continue
    r = c["combinations"][0]
    print(k, "| verified", r.get("verified"), "| stages (name, cumulative N kN, eta_norm, eta_norm_beta):", [(s["name"], s["cumulative"]["N_kN"], s.get("eta_norm"), s.get("eta_norm_beta")) for s in r["stages"]])
print("--- eccentric strand at y = 60 (Ap 1000), action P = 585 kN at a, eps_override 0.003 at b (585 MPa), G = (-1 kN, Mx)")
for mx in (60.0, -60.0):
    b2 = base.replace("{name: P1, y: 150, x: 150,", "{name: P1, y: 60, x: 150,").replace("  - {name: G, N_kN: -1.0, Mx_kNm: 0.0, My_kNm: 0.0}", f"  - {{name: G, N_kN: -1.0, Mx_kNm: {mx}}}")
    def cb(a_act):
        return b2 + ("combinations:\n  - name: S\n    stages:\n      - name: a\n        components: [{ref: G, factor: 1.0}]\n" + (f"        prestress_actions: [{a_act}]\n" if a_act else "")
                     + "      - name: b\n        components: []\n        section_ops: {eps_override: {P1: 0.003}}\n")
    for k, y in (("A", cb("{ref: P1, P_kN: 585.0}")), ("R", cb(None))):
        out, js, names, d = gs.run_cli(y, extra=("--n-points", "30"))
        c = js.get("combination_summary.json")
        if not c: print(f"Mx = {mx}: {k} refused:", " ".join(out.strip().splitlines()[-2:])[:200]); continue
        r = c["combinations"][0]; s = r["stages"][-1]
        print(f"Mx = {mx:+.0f} kNm: {k} | verified {r.get('verified')} | stage b cumulative {s['cumulative']} | eta_norm {s.get('eta_norm')} eta_norm_beta {s.get('eta_norm_beta')}")
