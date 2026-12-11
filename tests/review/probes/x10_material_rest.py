"""Material paths never executed before.
(a) Pure-NumPy array laws (the fallback used when numba is absent) against the compiled ones and against hand values:
    Steel fyk 500, gamma 1.15, Es 200000, k = 1.08, eps_su = 0.05: fyd = 434.783, eps_yd = 2.1739e-3,
        sigma(0.02) = 434.783 + (0.08*434.783)*(0.02 - 2.1739e-3)/(0.05 - 2.1739e-3) = 447.75 MPa (if hardening is to eps_su)
    Prestressing steel Y1860S7, inclined branch: sigma(5e-3) = 975.0 ; compression branch of the scalar law.
(b) Concrete tension branch options (enable_tension + tension_fct) on C40, EN 1992-1-1 Table 3.1:
        fctm = 0.30*40^(2/3) = 3.509 ; fctk,0.05 = 0.7*fctm = 2.456 ; fctd = 2.456/1.5 = 1.637 MPa
(c) SLS transfer limit with custom zone strengths on the concentric tendon of p28: concrete -11.122 MPa (GenSec state),
    limit k*f_ck(t) with EN 1992-1-1 5.10.2.2(5) k = 0.6: f_ck(t) = 25 -> 15.0 MPa, eta 0.7415 ; f_ck(t) = 15 -> 9.0, fails."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
import gensec.materials.steel as SM, gensec.materials.concrete as CM
with contextlib.redirect_stdout(io.StringIO()):
    import p28_concentric_tendon as P28, x01_uncalled_physics as X1, v16_exports as V
from gensec.solver.timeline_run import run_sls
def numpy_vs_compiled():
    out = []
    for lab, y, pick in (("v16 steel/concrete", V.Y, None), ("strand", X1.YT, None)):
        d = gs.load(y.replace("k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01", "k_hardening: 1.08, eps_su: 0.05, eps_uk: 0.05"))
        for name, m in d["materials"].items():
            e = np.linspace(getattr(m, "eps_min", -0.004) * 1.2, getattr(m, "eps_max", 0.05) * 1.2, 4001)
            mod = SM if type(m).__module__.endswith("steel") else CM
            flag = getattr(mod, "_HAS_NUMBA", None)
            a = np.asarray(m.stress_array(e)); ta = np.asarray(m.tangent_array(e))
            if flag is None: out.append((name, type(m).__name__, "no numba flag", None, None)); continue
            setattr(mod, "_HAS_NUMBA", False)
            try: b = np.asarray(m.stress_array(e)); tb = np.asarray(m.tangent_array(e))
            finally: setattr(mod, "_HAS_NUMBA", flag)
            out.append((name, type(m).__name__, flag, float(np.max(np.abs(a - b))), float(np.max(np.abs(ta - tb)))))
    return out
if __name__ == "__main__":
    for r in numpy_vs_compiled(): print("(a) %-8s %-18s numba %s | max |sigma_numpy - sigma_compiled| = %s MPa | tangent diff = %s" % r)
    d = gs.load(V.Y.replace("k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01", "k_hardening: 1.08, eps_su: 0.05, eps_uk: 0.05")); st = d["materials"]["steel"]
    print("    steel sigma(0.02) =", round(float(st.stress(0.02)), 3), "| hand 447.75 (hardening to eps_su) | eps_su, ftd:", st.eps_su, round(st.ftd, 3))
    ps = gs.load(X1.YT)["materials"]["strand"]
    print("    strand sigma(5e-3) =", float(ps.stress(5e-3)), "| compression -5e-3 (works_in_compression false):", float(ps.stress(-5e-3)), "| array:", np.asarray(ps.stress_array(np.array([-5e-3, 5e-3]))).tolist())
    base = "  conc: {type: concrete_ec2_gen1, enable_tension: %s, fck: 40, ls: F, loadtype: slow, TypeConc: R, NA: French, time: 28, fck_age: 28%s}"
    for opt in ("fctm", "fctk", "fctd", "bogus", None):
        y = V.Y.replace("  conc: {type: concrete, fck: 30.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0}", base % ("true", "" if opt is None else f", tension_fct: {opt}"))
        try:
            c = gs.load(y)["materials"]["conc"]; print(f"(b) tension_fct {opt}: fct = {c.fct:.4f} MPa, Ec = {c.Ec:.1f}, peak tensile stress of the law = {float(np.max(c.stress_array(np.linspace(0, 3e-4, 3001)))):.4f}")
        except Exception as ex: print(f"(b) tension_fct {opt}: refused: {str(ex).splitlines()[0][:150]}")
    for fckt in (25.0, 15.0, None):
        lim = "limits: {kind: transfer, decompression: false" + ("" if fckt is None else f", custom_zone_strengths: {{base: {{f_ck: {fckt}}}}}") + "}"
        y = P28.Y.replace("limits: {kind: characteristic, fyk: 450.0, decompression: false}", lim).replace("at: [jacked, grouted]", "at: jacked")
        try:
            r = run_sls(gs.load(y), n_points=30, biaxial=False)["combinations"][0]["points"]["jacked"]
            ch = [c for c in r["stages"][-1]["checks"] if "concrete" in c["name"]]
            print(f"(c) f_ck(t) = {fckt}: verified {r['verified']} | {ch}")
        except Exception as ex: print(f"(c) f_ck(t) = {fckt}: refused: {str(ex)[:230]}")
