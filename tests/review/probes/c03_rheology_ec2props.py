"""Pass 12, closure of materials/rheology.py and materials/ec2_properties.py."""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np
from closer import case, save
import gensec.materials.rheology as R, gensec.materials.ec2_properties as E
P = "c03"
case(P, "_ec2_at age 0 refused", lambda: R._ec2_at(40.0, "N", 0.0), "raises")
class Bridge: ecm = 33000.0
class MatBridge:
    fck = 30.0; ec2 = Bridge()
    def reference_modulus(self): raise NotImplementedError("x")
class MatFck:
    fck = 30.0
    def reference_modulus(self): raise AttributeError("x")
class MatNone:
    def reference_modulus(self): raise NotImplementedError("x")
class MatBad:
    fck = -5.0
    def reference_modulus(self): raise NotImplementedError("x")
rm = R.EC2ReferenceModulus()
case(P, "EC2ReferenceModulus: bridge ecm used", lambda: rm.E_c(MatBridge()), ("eq", 33000.0, 0.0))
case(P, "EC2ReferenceModulus: fck only -> E_cm(C30, class N, 28 d) = 32837 (silent class-N fallback, R-50)", lambda: rm.E_c(MatFck()), ("eq", 32836.6, 1.0))
case(P, "EC2ReferenceModulus: no fck -> None", lambda: rm.E_c(MatNone()), lambda r: r is None)
case(P, "DEFECT R-58 #2: EC2ReferenceModulus with fck = -5 returns 22000*((fck+8)/10)^0.3 = 15330.6 MPa instead of refusing", lambda: rm.E_c(MatBad()), ("eq", 15330.596642590877, 1e-6))
class MatStr:
    fck = "abc"
    def reference_modulus(self): raise NotImplementedError("x")
case(P, "EC2ReferenceModulus: non-numeric fck -> None", lambda: rm.E_c(MatStr()), lambda r: r is None)
case(P, "default_reference_modulus()", lambda: type(R.default_reference_modulus()).__name__, ("eq", "EC2ReferenceModulus", None))
case(P, "EC2RheologicalModel unknown relaxation class refused", lambda: R.EC2RheologicalModel(fck=40.0, relaxation_class=7, cement_class="N", RH=70.0), "raises")
m = R.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, A_c=90000.0, u=1200.0, relaxation_class=2)
for t in (2.0, 5.0):
    case(P, f"service_law at {t} d (early-age branch)", lambda t=t: type(m.service_law(t)).__name__, "runs")
case(P, "eps_cd before the end of curing = 0 (no drying yet)", lambda: m.eps_cd(3.0, 7.0), ("eq", 0.0, 0.0))
case(P, "eps_ca at age 0 = 0", lambda: m.eps_ca(0.0), ("eq", 0.0, 0.0))
case(P, "with_steel unknown relaxation class refused", lambda: m.with_steel(1860.0, relaxation_class=9), "raises")
case(P, "with_steel rho_1000 = 2.0 bound", lambda: m.with_steel(1860.0, rho_1000=2.0).rho_1000, ("eq", 2.0, 0.0))
tp = np.array([7.0, 28.0]); t = np.array([7.0, 28.0, 365.0]); J = np.array([[1 / 3e4, np.nan], [2 / 3e4, 1 / 3e4], [3 / 3e4, 2.5 / 3e4]])
case(P, "Tabulated: fewer than 2 ages refused", lambda: R.TabulatedRheologicalModel(tp[:1], t, J[:, :1]), "raises")
case(P, "Tabulated: ages not increasing refused", lambda: R.TabulatedRheologicalModel(tp[::-1], t, J), "raises")
case(P, "Tabulated: first age <= 0 refused", lambda: R.TabulatedRheologicalModel(np.array([0.0, 28.0]), t, J), "raises")
case(P, "Tabulated: non-positive compliance refused", lambda: R.TabulatedRheologicalModel(tp, t, -J), "raises")
tx = R.TabulatedRheologicalModel(tp, t, J, extrapolate=True)
case(P, "Tabulated extrapolate: J beyond the table returns a value", lambda: tx.J(3650.0, 28.0), lambda r: np.isfinite(r) and r > 0)
case(P, "Tabulated service_law refused", lambda: tx.service_law(28.0), "raises")
case(P, "Tabulated without shrinkage table: eps_imposed = 0 (silent zero)", lambda: tx.eps_imposed(365.0, 7.0), ("eq", 0.0, 0.0), note="no table declared -> no shrinkage, no message")
case(P, "Tabulated without relaxation: relaxation = 0 (silent zero)", lambda: tx.relaxation(1000.0, 0.7), ("eq", 0.0, 0.0), note="no function declared -> no relaxation, no message")
# ---- ec2_properties
kw = dict(ls="F", loadtype="slow", TypeConc="R", NA="French", time=28, fck_age=28)
def fb(**o):
    a = dict(kw); a.update(o); return E.fben2(30, **a)
case(P, "fben2 unknown limit state refused", lambda: fb(ls="X"), "raises")
case(P, "fben2 unknown load type refused", lambda: fb(loadtype="medium"), "raises")
case(P, "fben2 unknown cement type refused", lambda: fb(TypeConc="Z"), "raises")
case(P, "fben2 strength age 90 d, time 100 d", lambda: fb(fck_age=90, time=100, NA="EC2").fcm, lambda r: np.isfinite(r) and r > 0)
case(P, "fben2 strength age 90 d asked at 60 d refused", lambda: fb(fck_age=90, time=60, NA="EC2").fcm, "raises")
case(P, "fben2 below 3 d: fcm = 0 marker", lambda: fb(time=2).fcm, ("eq", 0.0, 0.0))
c = fb()
case(P, "en2pr array: strain beyond eps_c2 -> fcd", lambda: E.en2pr(np.array([1.5 * c.eps_c2]), c), lambda r: abs(float(np.ravel(r)[0]) - c.fcd) < 1e-9 or abs(abs(float(np.ravel(r)[0])) - abs(c.fcd)) < 1e-9)
case(P, "en2pr array: tensile strain (negative here: compression positive in this module) -> 0", lambda: E.en2pr(np.array([-0.001]), c), lambda r: float(np.ravel(r)[0]) == 0.0)
c2 = fb(time=2)
case(P, "en2sargin below 3 d refused", lambda: E.en2sargin(-0.001, c2), "raises")
case(P, "en2sargin beyond eps_cu1 -> 0", lambda: E.en2sargin(2.0 * c.eps_cu1, c), lambda r: float(r) == 0.0)
e = np.linspace(1.2 * c.eps_cu1, 0.0, 9)
case(P, "en2sargin_array = scalar en2sargin", lambda: np.max(np.abs(np.asarray(E.en2sargin_array(e, c), float) - np.array([float(E.en2sargin(x, c)) for x in e]))), ("eq", 0.0, 1e-9))
case(P, "en2sargin_array below 3 d refused", lambda: E.en2sargin_array(e, c2), "raises")
h = 1e-7; ei = np.linspace(0.95 * c.eps_cu1, -1e-4, 7)
fd = (np.asarray(E.en2sargin_array(ei + h, c), float) - np.asarray(E.en2sargin_array(ei - h, c), float)) / (2 * h)
case(P, "en2sargin_tangent_array = central difference of the law", lambda: np.max(np.abs(np.asarray(E.en2sargin_tangent_array(ei, c), float) - fd) / np.max(np.abs(fd))), ("eq", 0.0, 1e-5))
case(P, "en2sargin_tangent_array below 3 d refused", lambda: E.en2sargin_tangent_array(e, c2), "raises")
tsh = R.TabulatedRheologicalModel(tp, t, J, shrinkage=lambda tt, ts: -1e-6 * (tt - ts))
case(P, "Tabulated shrinkage given as a function", lambda: tsh.eps_imposed(365.0, 7.0), ("eq", -3.58e-4, 1e-12))
save(P)
