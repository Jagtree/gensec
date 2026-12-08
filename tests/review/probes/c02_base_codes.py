"""Pass 12, closure of materials/base.py and materials/codes.py (extension points, refusals, fallbacks)."""
import sys, os, dataclasses
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np
from closer import case, save
import gensec.materials.base as B, gensec.materials.codes as C, gensec.materials.rheology as R, gensec.materials.concrete as CM
P = "c02"
def nanf(t): return float("nan")
class NotDC(B.Material):
    eps_min, eps_max = -1.0, 1.0
    def stress(self, eps): return 0.0
@dataclasses.dataclass
class WithExtra(B.Material):
    E: float = 1.0
    name: str = "x"
    CONTENT_EXTRA = ("E",)
    eps_min = -1.0; eps_max = 1.0
    def stress(self, eps): return self.E * eps
case(P, "encode_value of an object exposing a token() callable", lambda: B.encode_value(type("T", (), {"content_token": lambda self: b"abc"})()), "runs")
case(P, "content_token of a non-dataclass material refused", lambda: NotDC().content_token(), "raises")
case(P, "content_token skips 'name', adds CONTENT_EXTRA", lambda: WithExtra(E=2.0, name="a").content_token() == WithExtra(E=2.0, name="b").content_token() and WithExtra(E=2.0).content_token() != WithExtra(E=3.0).content_token(), lambda r: r is True, note="name excluded from identity; E included")
case(P, "Material.reference_modulus default refused", lambda: NotDC().reference_modulus(), "raises")
case(P, "DeclaredRule.at of a callable returning NaN refused", lambda: B.DeclaredRule(nanf, source="s", domain=(0.0, 10.0)).at(5.0), "raises")
case(P, "DeclaredRule == non-rule is False", lambda: B.DeclaredRule(1.0, source="s", domain=(0.0, 1.0)) == 3, lambda r: r is False)
class RM(B.ReferenceModulusRule):
    def E_c(self, material): return 30000.0
case(P, "ReferenceModulusRule empty source refused", lambda: RM(""), "raises")
case(P, "ReferenceModulusRule repr", lambda: repr(RM("EN 1992-1-1 Table 3.1", reference_age=28.0)), lambda r: "Table 3.1" in r)
m = R.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, A_c=90000.0, u=1200.0, relaxation_class=2)
m2 = R.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, A_c=90000.0, u=1200.0, relaxation_class=2); m2._domain = {"phi": (0.0, 100.0)}
case(P, "instance domain override read by domain()", lambda: m2.domain("phi"), ("eq", (0.0, 100.0), None))
case(P, "domain_source of an instance override", lambda: m2.domain_source("phi"), "runs")
case(P, "DEFECT R-48 addendum: phi outside the instance domain is NOT refused (value returned)", lambda: m2.phi(1000.0, 28.0), lambda r: np.isfinite(r))
case(P, "_check_quantity of a method name passes", lambda: m._check_quantity("phi"), "runs")
m3 = R.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, A_c=90000.0, u=1200.0, relaxation_class=2); m3._domain = {"zz_custom": (0.0, 1.0)}
case(P, "_check_quantity of an instance-declared quantity passes", lambda: m3._check_quantity("zz_custom"), "runs")
md = m.with_declared(linearity_limit=B.DeclaredRule(25.0, source="s", domain=(0.0, 1e4)))
case(P, "states() true under a covering declared rule", lambda: md.states("linearity_limit", 100.0), lambda r: r is True)
case(P, "with_declared non-rule refused", lambda: m.with_declared(linearity_limit=25.0), "raises")
class NoFields(R.TabulatedRheologicalModel):
    CONTENT_FIELDS = ()
tp = np.array([7.0, 28.0]); t = np.array([7.0, 28.0, 365.0]); J = np.array([[1 / 3e4, np.nan], [2 / 3e4, 1 / 3e4], [3 / 3e4, 2.5 / 3e4]])
case(P, "content_token with no CONTENT_FIELDS refused", lambda: NoFields(tp, t, J).content_token(), "raises")
class NameField(R.TabulatedRheologicalModel):
    CONTENT_FIELDS = R.TabulatedRheologicalModel.CONTENT_FIELDS + ("name",)
case(P, "content_token skips an excluded field name", lambda: NameField(tp, t, J).content_token(), "runs")
tm = R.TabulatedRheologicalModel(tp, t, J)
case(P, "base with_steel on a tabulated model (copy, f_pk bound, original untouched)", lambda: (tm.with_steel(1860.0, rho_1000=2.5).f_pk, getattr(tm, "f_pk", None)), lambda r: r[0] == 1860.0 and r[1] in (None,) )
flat = R.TabulatedRheologicalModel(tp, t, np.array([[1 / 3e4, np.nan], [1 / 3e4, 1 / 3e4], [1 / 3e4, 1 / 3e4]]))
case(P, "aging_coefficient with phi = 0 refused", lambda: B.aging_coefficient(flat, 365.0, 28.0), "raises", note="chi = 1/(1 - R/E) - 1/phi is undefined at phi = 0")
# ---- codes
case(P, "_pos of a non-number -> None", lambda: C._pos("abc"), lambda r: r is None)
case(P, "EC2Code repr", lambda: repr(C.EC2Code()), lambda r: "ec2" in r)
case(P, "admission_defects of an unknown law", lambda: C.EC2Code().admission_defects("weird_law", None), lambda r: isinstance(r, list) and len(r) == 1)
class MinCode(C.NormativeCode):
    key = "min_test"; laws = ()
    def reference_modulus(self, material): raise C.NormativeChoiceNotDeclared("no")
case(P, "NormativeCode.design_reduction default refused", lambda: MinCode().design_reduction(None), "raises")
case(P, "NormativeCode.capacity_factor default refused", lambda: MinCode().capacity_factor(None), "raises")
st = C.SectionalState(0.01, -0.0035, 0.002, "none", "flexure")
case(P, "capacity_envelope states / points length mismatch refused", lambda: C.EC2Code().capacity_envelope([-1e6, -2e6], [1e8, 1e8], [0.0, 0.0], [st]), "raises")
case(P, "_fck_of a material without fck -> None", lambda: C.NormativeCode._fck_of(object()), lambda r: r is None)
case(P, "_fck_of a non-numeric fck -> None", lambda: C.NormativeCode._fck_of(type("M", (), {"fck": "abc"})()), lambda r: r is None)
nofck = type("M", (), {"fck": None})()
case(P, "EC2 reference_modulus without fck refused", lambda: C.EC2Code().reference_modulus(nofck), "raises")
case(P, "EC2 rheological_model without fck refused", lambda: C.EC2Code().rheological_model(nofck, RH=70.0, A_c=9e4, u=1200.0, cement_class="N", relaxation_class=2), "raises")
case(P, "ACI reference_modulus without fck refused", lambda: C.ACI318Code().reference_modulus(nofck), "raises")
case(P, "register_code without key refused", lambda: C.register_code(type("K", (MinCode,), {"key": ""})()), "raises")
ec2 = C.EC2Code()
case(P, "resolve_code passes a NormativeCode instance through", lambda: C.resolve_code({"code": ec2}) is ec2, lambda r: r is True)
class Raises:
    fck = 30.0
    def reference_modulus(self): raise NotImplementedError("x")
case(P, "CodeReferenceModulus: material refuses, no code, no fallback -> None", lambda: C.CodeReferenceModulus(None).E_c(Raises()), lambda r: r is None)
case(P, "CodeReferenceModulus: material refuses, fallback EC2 -> Table 3.1 E_cm(C30) 32837", lambda: C.CodeReferenceModulus(ec2).E_c(Raises()), ("eq", 32836.6, 1.0), note="a library fallback: see R-50")
class Zero:
    fck = 30.0
    def reference_modulus(self): return C.ReferenceModulus(0.0, "x", None) if hasattr(C, "ReferenceModulus") else B.ReferenceModulus(0.0, "x", None)
case(P, "CodeReferenceModulus: declared zero modulus not used", lambda: C.CodeReferenceModulus(None).E_c(Zero()), lambda r: r is None)
save(P)
case(P, "linearity_limit below the provider domain (age 1 d < 3 d) refused (OutOfDeclaredDomain)", lambda: m.linearity_limit(1.0), "raises:OutOfDeclaredDomain")
case(P, "_check_quantity of a class attribute that is not a listed quantity", lambda: m._check_quantity("with_steel"), "runs")
m4 = R.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, A_c=90000.0, u=1200.0, relaxation_class=2); m4._domain_source = {"f_ck": "test report 12"}
case(P, "domain_source of an instance citation", lambda: m4.domain_source("f_ck"), ("eq", "test report 12", None))
case(P, "register_code of a key already registered refused", lambda: C.register_code(C.EC2Code()), "raises")
case(P, "compression_pivot_of a material built outside the loader (no code) -> None", lambda: C.compression_pivot_of(CM.Concrete(fck=30.0, gamma_c=1.5, long_term_reduction_factor=0.85, n_parabola=2.0, eps_c2=-0.002, eps_cu2=-0.0035, fct=0.0, Ec=0.0)), lambda r: r[0] is None)
save(P)
