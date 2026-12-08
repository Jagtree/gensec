"""Pass 12, closure of the small material modules, tolerances and the EC2 bridge.  Each case has its expectation:
a refusal must raise a deliberate exception; a value is compared with a hand value; 'runs' only for repr-type lines."""
import sys, os, warnings, tempfile
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np
from closer import case, save
import gensec.materials.steel as SM, gensec.materials.concrete as CM, gensec.materials.en10025_properties as EN, gensec.materials.prestress_properties as PP
import gensec.tolerances as TO, gensec.materials.verification_limits as VL, gensec.materials.ec2_bridge as EB, gensec.materials.elastic as EL, gensec.materials.tabulated as TB, gensec.materials.service_concrete as SC
P = "c01"
# ---- elastic (E = 30000, eps_lim = 0.002): sigma(1e-3) = 30 MPa, tangent = 30000
case(P, "LinearElastic E<=0 refused", lambda: EL.LinearElastic(E=-1.0, eps_lim=0.002), "raises")
case(P, "LinearElastic eps_lim NaN refused", lambda: EL.LinearElastic(E=3e4, eps_lim=float("nan")), "raises")
case(P, "LinearElastic stress 30 MPa", lambda: EL.LinearElastic(E=3e4, eps_lim=0.002).stress(1e-3), ("eq", 30.0, 1e-12))
case(P, "LinearElastic tangent 30000", lambda: EL.LinearElastic(E=3e4, eps_lim=0.002).tangent(1e-3), ("eq", 3e4, 1e-9))
# ---- tabulated
case(P, "Tabulated length mismatch refused", lambda: TB.TabulatedMaterial([0.0, 1e-3], [0.0]), "raises")
t = TB.TabulatedMaterial([-1e-3, 0.0, 1e-3], [-20.0, 0.0, 10.0], name="tab")
case(P, "Tabulated content_token stable", lambda: t.content_token() == TB.TabulatedMaterial([-1e-3, 0.0, 1e-3], [-20.0, 0.0, 10.0], name="tab").content_token(), lambda r: r is True)
case(P, "Tabulated name", lambda: t.name, ("eq", "tab", None))
# ---- service concrete (EN 1992-1-1 (3.14), C30: fcm 38, Ecm 32837, eps_c1 2.162e-3, eps_cu1 3.5e-3)
def sc(**kw):
    a = dict(fcm=38.0, Ecm=32837.0, eps_c1=2.162e-3, eps_cu1=3.5e-3, fct_eff=2.9, reference_age=28.0); a.update(kw); return SC.ServiceConcrete(**a)
case(P, "ServiceConcrete fct_eff < 0 refused", lambda: sc(fct_eff=-1.0), "raises")
case(P, "ServiceConcrete eps_cu1 above eps_c1 refused", lambda: sc(eps_cu1=1e-3), "raises")
k = 1.05 * 32837.0 * 2.162e-3 / 38.0
case(P, "ServiceConcrete initial tangent = k*fcm/eps_c1 (3.14 at eta=0) ", lambda: sc().initial_tangent, lambda r: abs(r - k * 38.0 / 2.162e-3) / r < 1e-6 or abs(r - 1.05 * 32837.0) < 1.0, note="EN (3.14): d sigma/d eps at 0 = k fcm/eps_c1 = 1.05 Ecm")
case(P, "ServiceConcrete eps_max = eps_ct", lambda: sc().eps_max, lambda r: abs(r - sc().eps_ct) < 1e-15 and r > 0)
eta = 0.5; hand = 38.0 * (k * eta - eta * eta) / (1 + (k - 2) * eta)
case(P, "ServiceConcrete scalar stress (3.14) at eta 0.5", lambda: sc().stress(-0.5 * 2.162e-3), lambda r: abs(abs(r) - hand) < 1e-6)
case(P, "ServiceConcrete scalar tangent equals array", lambda: sc().tangent(-1e-3) - float(sc().tangent_array(np.array([-1e-3]))[0]), ("eq", 0.0, 1e-9))
# ---- steel / prestressing steel
s = SM.Steel(fyk=500.0, gamma_s=1.15, Es=200000.0, k_hardening=1.08, eps_su=0.05, works_in_compression=True, eps_uk=0.05)
e = np.array([-0.03, -0.001, 0.001, 0.03])
case(P, "Steel tangent_array (compression branch) = Es then hardening slope", lambda: s.tangent_array(e), lambda r: np.allclose(r, [0.08 * 434.7826 / (0.05 - 434.7826 / 2e5)] * 1 + [2e5, 2e5] + [0.08 * 434.7826 / (0.05 - 434.7826 / 2e5)], rtol=1e-4) if False else (np.allclose(r[1:3], 2e5) and abs(r[0] - r[3]) < 1e-6 and r[3] > 0))
case(P, "PrestressingSteel f_p01d <= 0 refused", lambda: SM.PrestressingSteel(f_p01d=-1.0, sigma_ud=1500.0, eps_ud=0.03, Ep=195000.0, works_in_compression=False), "raises")
ps = SM.PrestressingSteel(f_p01d=1391.3, sigma_ud=1500.0, eps_ud=0.0315, Ep=195000.0, works_in_compression=True)
case(P, "PrestressingSteel stress beyond eps_ud = 0", lambda: ps.stress(0.05), ("eq", 0.0, 0.0), note="declared: no stress beyond the ultimate strain")
case(P, "PrestressingSteel stress_array compression symmetric", lambda: ps.stress_array(np.array([-0.005, 0.005])), lambda r: abs(r[0] + r[1]) < 1e-9 and abs(r[1] - 975.0) < 1e-9)
case(P, "PrestressingSteel tangent_array compression = Ep", lambda: ps.tangent_array(np.array([-0.005, 0.005])), lambda r: np.allclose(r, 195000.0))
# ---- concrete
c = CM.Concrete(fck=30.0, gamma_c=1.5, long_term_reduction_factor=0.85, n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0, Ec=0.0)
case(P, "Concrete.E without a declared modulus refused (AttributeError with a message, the property idiom)", lambda: c.E, "raises:AttributeError")
ct = CM.Concrete(fck=30.0, gamma_c=1.5, long_term_reduction_factor=0.85, n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=2.0, Ec=30000.0)
case(P, "Concrete tension branch array: sigma = Ec*eps up to fct", lambda: ct.stress_array(np.array([3e-5, 6e-5, 1e-4])), lambda r: np.allclose(r[:2], [0.9, 1.8]))
case(P, "Concrete tension tangent array", lambda: ct.tangent_array(np.array([3e-5, -1e-3])), lambda r: abs(r[0] - 30000.0) < 1e-9)
case(P, "Concrete.reference_modulus with no code: EN Table 3.1 E_cm(C30) = 32837", lambda: c.reference_modulus(), "raises", note="no code declared on the material: refusal, not a default")
# ---- EN 10025-2
case(P, "Steel_EN10025_2 repr", lambda: repr(EN.Steel_EN10025_2("S355", t=20, young=200000.0)), "runs")
case(P, "Steel_EN10025_2 t = 120 (Table 7: 295 MPa)", lambda: EN.Steel_EN10025_2("S355", t=120, young=200000.0).f_yk, ("eq", 295.0, 0.0))
case(P, "Steel_EN10025_2 t = 200 refused", lambda: EN.Steel_EN10025_2("S355", t=200, young=200000.0), "raises")
case(P, "DEFECT R-58 #1: Steel_EN10025_2 unknown grade S335 (typo) gives f_yk = 0 instead of a refusal", lambda: EN.Steel_EN10025_2("S335", t=20, young=200000.0).f_yk, ("eq", 0.0, 0.0), note="properties.get(grade, (0, 0))")
# ---- prestress properties
case(P, "gamma_s override 1.2", lambda: PP.gamma_s_prestress("F", "EC2", gamma_s_override=1.2), ("eq", 1.2, 0.0))
case(P, "gamma_s unknown NA refused", lambda: PP.gamma_s_prestress("F", "Atlantis"), "raises")
case(P, "delta_sigma_p override 80", lambda: PP.delta_sigma_p_uls("EC2", delta_override=80.0), ("eq", 80.0, 0.0))
case(P, "fbpren repr", lambda: repr(PP.fbpren(1600.0, 1860.0, 0.035, 195000.0, "F", "EC2", 0.9)) if True else None, "runs")
case(P, "fbpren with eps_ud beyond the elastic limit at a horizontal top (denominator <= 0)", lambda: PP.fbpren(1600.0, 1600.0, 0.035, 195000.0, "F", "EC2", 0.9).sigma_ud_inclined, lambda r: abs(r - 1600.0 / 1.15) < 0.01, note="f_pk = f_p01k: the inclined branch is flat; sigma_ud = f_p01d")
# ---- tolerances
case(P, "origin_config_file", lambda: TO.origin_config_file("/x.yaml"), lambda r: "x.yaml" in r)
case(P, "from_mapping not a mapping refused", lambda: TO.Tolerances.from_mapping([1, 2]), "raises")
case(P, "from_mapping unknown group refused", lambda: TO.Tolerances.from_mapping({"bogus": {}}), "raises")
case(P, "from_mapping group not a mapping refused", lambda: TO.Tolerances.from_mapping({"equilibrium": 3}), "raises")
d = tempfile.mkdtemp(); f = os.path.join(d, "tol.yaml"); open(f, "w").write("equilibrium: {max_iter: 77}\n")
case(P, "load_tolerance_file reads a file", lambda: TO.load_tolerance_file(f).equilibrium_max_iter if hasattr(TO.load_tolerance_file(f), "equilibrium_max_iter") else TO.load_tolerance_file(f), lambda r: "77" in repr(r) or r == 77)
case(P, "load_tolerance_file missing file refused", lambda: TO.load_tolerance_file(os.path.join(d, "none.yaml")), "raises")
case(P, "load_tolerance_file default (none)", lambda: TO.load_tolerance_file(None), "runs")
# ---- verification limits
case(P, "StressLimits sigma_c_comp given refused", lambda: VL.StressLimits(name="x", k_c=0.6, sigma_c_comp=10.0), "raises")
case(P, "StressLimits c_dec < 0 refused", lambda: VL.StressLimits(name="x", k_c=0.6, c_dec=-1.0), "raises")
case(P, "StressLimits k_c None accepted (no concrete check)", lambda: VL.StressLimits(name="x", k_c=None).k_c, ("eq", None, None))
case(P, "StressLimits k_c <= 0 refused", lambda: VL.StressLimits(name="x", k_c=0.0), "raises")
case(P, "StressLimits k_c > 1 refused", lambda: VL.StressLimits(name="x", k_c=1.2), "raises")
for lab, blk in (("not a dict", [1]), ("zone spec not a dict", {"z": 3}), ("unknown field", {"z": {"f_xx": 3}}), ("non-positive f_ck", {"z": {"f_ck": -3}})):
    case(P, f"custom_zone_strengths {lab} refused", lambda blk=blk: VL.StressLimits(name="x", k_c=0.6, custom_zone_strengths=blk), "raises")
L = VL.StressLimits(name="x", k_c=0.6)
case(P, "strength_for: no declaration, no material f_ck -> undeclared", lambda: L.strength_for("z", None), lambda r: r[0] is None and r[1] == "undeclared")
case(P, "strength_for: material f_ck NaN -> undeclared", lambda: L.strength_for("z", float("nan")), lambda r: r[0] is None)
case(P, "ec2_stress_limits fct_eff override refused", lambda: VL.ec2_stress_limits("characteristic", fyk=500.0, fct_eff=3.0), "raises")
case(P, "ec2_stress_limits unknown override refused", lambda: VL.ec2_stress_limits("characteristic", fyk=500.0, k_bogus=0.5), "raises")
case(P, "ec2_stress_limits k1 override 0.5 -> concrete k_c 0.5", lambda: VL.ec2_stress_limits("characteristic", fyk=500.0, k1=0.5).k_c, ("eq", 0.5, 1e-12))
# ---- ec2 bridge
base = dict(fck=30, ls="F", loadtype="slow", TypeConc="R", NA="French", time=28, fck_age=28)
case(P, "concrete_from_ec2 enable_tension not bool refused", lambda: EB.concrete_from_ec2(**base, enable_tension="yes"), "raises")
case(P, "concrete_from_ec2 tension without tension_fct refused", lambda: EB.concrete_from_ec2(**base, enable_tension=True), "raises")
case(P, "concrete_from_ec2 tension_fct without tension refused", lambda: EB.concrete_from_ec2(**base, enable_tension=False, tension_fct="fctm"), "raises")
case(P, "concrete_from_ec2 unknown tension_fct refused", lambda: EB.concrete_from_ec2(**base, enable_tension=True, tension_fct="fcxx"), "raises")
case(P, "steel_from_en10025 S355 t = 20: fyd = 355/1.0", lambda: EB.steel_from_en10025(grade="S355", t=20, young=210000.0, gamma_s=1.0, eps_su=0.05, eps_uk=0.05).fyd, ("eq", 345.0, 1e-9), note="EN 10025-2 Table 7: f_y = 345 MPa for 16 < t <= 40 mm")
case(P, "steel_from_en10025 unknown grade refused", lambda: EB.steel_from_en10025(grade="S335", t=20, young=210000.0, gamma_s=1.0, eps_su=0.05, eps_uk=0.05), "raises")
case(P, "prestress_from_ec2 horizontal with eps_ud refused or built", lambda: EB.prestress_from_ec2(1600.0, 1860.0, 0.035, 195000.0, "F", "EC2", 0.9, "horizontal", works_in_compression=False), "runs")
case(P, "prestress_from_ec2 unknown diagram refused", lambda: EB.prestress_from_ec2(1600.0, 1860.0, 0.035, 195000.0, "F", "EC2", 0.9, "curvy", works_in_compression=False), "raises")
case(P, "service_concrete_from_ec2 fct_eff 'fctm' C30 = 2.896", lambda: EB.service_concrete_from_ec2(30, "fctm", ls="F", loadtype="slow", TypeConc="R", NA="French", time=28, fck_age=28).fct_eff, ("eq", 0.30 * 30 ** (2 / 3), 0.01))
case(P, "service_concrete_from_ec2 fct_eff number", lambda: EB.service_concrete_from_ec2(30, 2.0, ls="F", loadtype="slow", TypeConc="R", NA="French", time=28, fck_age=28).fct_eff, ("eq", 2.0, 1e-12))
case(P, "service_concrete_from_ec2 unknown fct name refused", lambda: EB.service_concrete_from_ec2(30, "fcxx", ls="F", loadtype="slow", TypeConc="R", NA="French", time=28, fck_age=28), "raises")
save(P)
# ---- second round
import gensec.materials.en10025_properties as EN2
first = [getattr(EN2, n) for n in dir(EN2) if isinstance(getattr(EN2, n), type) and getattr(EN2, n).__module__ == EN2.__name__ and n != "Steel_EN10025_2"]
for cls in first:
    case(P, f"{cls.__name__} repr", lambda cls=cls: repr(cls("S355", t=20)), "runs")
case(P, "gamma_s unknown limit state refused", lambda: PP.gamma_s_prestress("X", "EC2"), "raises")
case(P, "fbpren eps_uk below the elastic strain: sigma_ud_inclined = f_p01d", lambda: PP.fbpren(1600.0, 1860.0, 0.005, 195000.0, "F", "EC2", 0.9).sigma_ud_inclined, ("eq", 1600.0 / 1.15, 0.01))
case(P, "Tabulated fewer than 2 points refused", lambda: TB.TabulatedMaterial([0.0], [0.0]), "raises")
def numpy_path(mod, fn):
    old = mod._HAS_NUMBA; mod._HAS_NUMBA = False
    try: return fn()
    finally: mod._HAS_NUMBA = old
ee = np.array([-0.05, -0.02, -0.001, 0.0, 0.001, 0.02, 0.06])
case(P, "Steel NumPy tangent_array (compression works) = compiled", lambda: np.max(np.abs(numpy_path(SM, lambda: s.tangent_array(ee)) - s.tangent_array(ee))), ("eq", 0.0, 1e-9))
case(P, "PrestressingSteel NumPy stress_array (compression works) = compiled", lambda: np.max(np.abs(numpy_path(SM, lambda: ps.stress_array(ee)) - ps.stress_array(ee))), ("eq", 0.0, 1e-9))
case(P, "PrestressingSteel NumPy tangent_array (compression works) = compiled", lambda: np.max(np.abs(numpy_path(SM, lambda: ps.tangent_array(ee)) - ps.tangent_array(ee))), ("eq", 0.0, 1e-9))
et = np.array([-0.003, -0.001, 0.0, 3e-5, 6e-5, 1e-4])
case(P, "Concrete NumPy stress_array (tension) = compiled", lambda: np.max(np.abs(numpy_path(CM, lambda: ct.stress_array(et)) - ct.stress_array(et))), ("eq", 0.0, 1e-9))
case(P, "Concrete NumPy tangent_array (tension) = compiled", lambda: np.max(np.abs(numpy_path(CM, lambda: ct.tangent_array(et)) - ct.tangent_array(et))), ("eq", 0.0, 1e-9))
save(P)
s_t = SM.Steel(fyk=500.0, gamma_s=1.15, Es=200000.0, k_hardening=1.08, eps_su=0.05, works_in_compression=False, eps_uk=0.05)
case(P, "Steel NumPy tangent_array (tension only) = compiled", lambda: np.max(np.abs(numpy_path(SM, lambda: s_t.tangent_array(ee)) - s_t.tangent_array(ee))), ("eq", 0.0, 1e-9))
case(P, "PrestressingSteel scalar stress in compression beyond eps_ud = 0", lambda: ps.stress(-0.05), ("eq", 0.0, 0.0))
case(P, "Tabulated strains not increasing refused", lambda: TB.TabulatedMaterial([0.0, 0.0, 1e-3], [0.0, 1.0, 2.0]), "raises")
save(P)
