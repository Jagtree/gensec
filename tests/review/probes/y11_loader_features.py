"""Loader features never executed before, each against statics or the declared numbers.
(1) Prestressing steel declared by numbers (f_p01k 1600, f_pk 1860, eps_uk 0.035) instead of a class: the law must equal
    the class Y1860S7 (same numbers): f_pd = 1600/1.15 = 1391.30 MPa.
(2) Tendon declared by strands (n_strands 5 x area_strand 140 = 700 mm2).
(3) Staged ULS with a prestress action (external force on the hardened section):
      forms P_kN + x,y ; sigma_p0 + Ap + x,y ; P_kN + ref to a declared tendon (with eps_pe = 0: no double count).
    Statics, section 300x500 of v16, y_ref = 250: P = 500 kN at y = 100:  N = -500 kN, Mx = -500e3*(100-250) = +75 kNm
    -> cumulative of stage 2 = stage 1 (-300 kN, -60 kNm) + (-500, +75) = (-800 kN, +15 kNm).
    ref to a bonded tendon WITH prestrain must be refused (counted twice).
(4) `bulk_eps` as a staged ULS operation: accepted; the stage domain changes (reported)."""
import sys, os, warnings
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs, v16_exports as V
STR_C = "  strand: {type: prestressing_steel_ec2, class: Y1860S7, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}\n"
STR_N = "  strand: {type: prestressing_steel_ec2, f_p01k: 1600.0, f_pk: 1860.0, eps_uk: 0.035, Ep: 195000.0, ls: F, diagram: inclined, NA: EC2, eps_ud_factor: 0.9, works_in_compression: false}\n"
def Y(strand, tendon, stage2, eps_pe="0.0"):
    y = V.Y.replace("  steel:", strand + "  steel:")
    y = y.replace("demands:", f"  tendons:\n    - {{name: T1, x: 150, y: 100, {tendon}, material: strand, eps_pe: {eps_pe}, bonded: true, embedded: true}}\ndemands:")
    y = y.replace("  - {name: D1, N_kN: -800.0, Mx_kNm: -150.0, My_kNm: 40.0}\n  - {name: D2, N_kN: 200.0, Mx_kNm: -60.0, My_kNm: 0.0}", "  - {name: G, N_kN: -300.0, Mx_kNm: -60.0, My_kNm: 0.0}")
    y = y[:y.index("output:")] + f"""combinations:
  - name: S
    stages:
      - name: s1
        components: [{{ref: G, factor: 1.0}}]
      - name: s2
        components: []
{stage2}
output: {{domain_resolution: {{n_points: 50, n_angles: 36, n_angles_mx_my: 144}}, generate_mx_my: false, generate_3d_surface: false, generate_moment_curvature: false}}
"""
    return y
def run(y):
    out, js, names, d = gs.run_cli(y, extra=("--n-points", "40"))
    if "Done." not in out or "[stderr]" in out: return "refused: " + " ".join(l.strip() for l in out.strip().splitlines()[-3:])[-260:]
    c = js["combination_summary.json"]["combinations"][0]
    return {"resultant": c["resultant"], "verified": c["verified"], "eta": c.get("eta_governing"), "stage2 increment": c["stages"][1]["increment"], "eta s2": c["stages"][1].get("eta_norm_beta")}
if __name__ == "__main__":
    a = gs.load(Y(STR_C, "Ap: 700", "        prestress_actions: [{P_kN: 500.0, x: 150, y: 100}]"))
    b = gs.load(Y(STR_N, "n_strands: 5, area_strand: 140", "        prestress_actions: [{P_kN: 500.0, x: 150, y: 100}]"))
    e = np.linspace(0, 0.03, 301); ma, mb = a["materials"]["strand"], b["materials"]["strand"]
    print(f"(1) class vs numbers: max |d sigma| = {np.max(np.abs(np.asarray(ma.stress_array(e)) - np.asarray(mb.stress_array(e)))):.3e} MPa | f_pd = {float(mb.stress(0.0072)):.2f} at eps 7.2e-3 (hand 1391.30 at eps_el 7.135e-3, then hardening)")
    print(f"(2) tendon by strands: Ap = {float(np.ravel(b['section'].A_tendons)[0])} mm2 (hand 700)")
    for lab, st in (("P_kN + x,y", "        prestress_actions: [{P_kN: 500.0, x: 150, y: 100}]"), ("sigma_p0 + Ap + x,y", "        prestress_actions: [{sigma_p0: 1000.0, Ap: 500.0, x: 150, y: 100}]"),
                    ("P_kN + ref T1 (eps_pe = 0)", "        prestress_actions: [{P_kN: 500.0, ref: T1}]"), ("P [N] + ref T1, y overridden to 50", "        prestress_actions: [{P: 500000.0, ref: T1, y: 50}]")):
        print(f"(3) {lab}: {run(Y(STR_C, 'Ap: 700', st))}")
    print("    hand: resultant N = -800 kN, Mx = +15 kNm (y = 100) ; with y = 50: Mx = -60 + 100 = +40 kNm")
    print("(3) ref to a tendon with prestrain 0.005:", run(Y(STR_C, "Ap: 700", "        prestress_actions: [{P_kN: 500.0, ref: T1}]", eps_pe="0.005")))
    for be in (0.0, -0.0005, 0.0005):
        print(f"(4) bulk_eps {be}:", run(Y(STR_C, "Ap: 700", f"        section_ops: {{bulk_eps: {be}}}")))
