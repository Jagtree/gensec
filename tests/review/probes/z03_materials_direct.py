"""Direct calls of the material-layer routines the runs never reach (library level), each with an expected behaviour.
(1) Compiled kernels: the Python source of each numba kernel (`.py_func`) against the compiled function and the hand values.
(2) Normative slots per code: every slot of every registered code is called; the table shows what each code declares.
    Expected from the standards: EN 1992-1-1 has no strength-reduction factor (phi) and no axial cap; ACI 318-19 has both.
(3) Uncalled EN-1992 helpers: EC2Code.rheological_model, EC2ReferenceModulus, CodeReferenceModulus against Table 3.1.
(4) Content tokens / declared rules / reference-modulus rules: equality, hashing, immutability, refusals.
(5) Relaxation function and ageing coefficient edge inputs; prestressing steel in compression; concrete f_ct defects."""
import sys, os, warnings, io, contextlib
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import v16_exports as V, x01_uncalled_physics as X1
import gensec.materials.steel as SM, gensec.materials.concrete as CM, gensec.materials.codes as CD, gensec.materials.base as B, gensec.materials.rheology as RH
def T(f, *a, **k):
    try: return f(*a, **k)
    except BaseException as e: return f"{type(e).__name__}: {str(e).splitlines()[0][:90]}"
def kernels():
    out = []; e = np.linspace(-0.012, 0.06, 2001)
    cases = [(SM._steel_stress_kernel, (e, 200000.0, 434.783, 469.565, 2.173915e-3, 0.05, True)), (SM._steel_tangent_kernel, (e, 200000.0, 434.783, 469.565, 2.173915e-3, 0.05, True)),
             (SM._steel_stress_kernel, (e, 200000.0, 434.783, 469.565, 2.173915e-3, 0.05, False)),
             (SM._pssteel_stress_kernel, None), (SM._pssteel_tangent_kernel, None), (CM._concrete_stress_kernel, None), (CM._concrete_tangent_kernel, None)]
    import inspect
    for fn, args in cases:
        py = getattr(fn, "py_func", None)
        if py is None: out.append((fn.__name__, "no py_func (not compiled)", None)); continue
        if args is None:
            names = list(inspect.signature(py).parameters)
            vals = {"eps_flat": e, "Ep": 195000.0, "sig_el": 1391.3, "eps_el": 1391.3 / 195000.0, "eps_ud": 0.0315, "E_hard": (1617.39 - 1391.3) / (0.035 - 1391.3 / 195000.0), "works_in_compression": True,
                    "fcd": 17.0, "eps_c2": -0.002, "eps_cu2": -0.0035, "n": 2.0, "Ec": 30000.0, "eps_ct": 1e-4, "tension_enabled": True, "fct": 3.0}
            miss = [n for n in names if n not in vals]
            if miss: out.append((fn.__name__, f"signature {names}: unknown {miss}", None)); continue
            args = tuple(vals[n] for n in names)
        a = np.asarray(fn(*args)); b = np.asarray(py(*args)); out.append((fn.__name__, float(np.max(np.abs(a - b))), float(b[np.argmin(np.abs(args[0] - 0.02))]) if isinstance(args[0], np.ndarray) else None))
    return out
def slots():
    d = gs.load(V.Y); conc, steel = d["materials"]["conc"], d["materials"]["steel"]
    st = CD.SectionalState(*[0.002] * len(CD.SectionalState._fields)) if hasattr(CD, "SectionalState") else None
    rows = {}
    for key in CD.known_codes():
        code = T(CD.resolve_code, {"code": key}) if False else None
        try: code = next(c for c in (getattr(CD, n)() for n in ("EC2Code", "NTC18Code", "ACI318Code", "CustomCode", "UndeclaredCode")) if getattr(c, "key", None) == key)
        except Exception as ex: rows[key] = f"cannot instantiate: {ex}"; continue
        r = {}
        r["reference_modulus"] = T(lambda: round(float(code.reference_modulus(conc).value), 1))
        r["design_reduction"] = T(lambda: tuple(code.design_reduction(conc)))
        r["capacity_factor"] = T(lambda: tuple(code.capacity_factor(st)))
        r["axial_cap"] = T(lambda: code.axial_cap(1.0e6) if key not in ("custom", "undeclared") else code.axial_cap())
        r["compression_pivot"] = T(lambda: tuple(code.compression_pivot(conc)))
        r["rheological_model"] = T(lambda: type(code.rheological_model(conc, RH=70.0, A_c=90000.0, u=1200.0, cement_class="N", relaxation_class=2)).__name__)
        r["capacity_envelope"] = T(lambda: [np.round(np.asarray(x, float), 3).tolist() for x in code.capacity_envelope([-1.0e6], [1.0e8], [0.0], [st])])
        rows[key] = r
    return rows
if __name__ == "__main__":
    for r in kernels(): print("(1) kernel", r[0], "| max |compiled - python| =", r[1], "| value at eps = 0.02:", r[2])
    print("    hand: steel sigma(0.02) = 434.783 + 34.782*(0.02-0.0021739)/(0.05-0.0021739) = 447.75 ; tangent = 727.3 MPa ; strand sigma(0.02) = 1391.3 + E_hard*(0.02-0.007135) ; concrete(+0.02) = 0")
    print("    SectionalState fields:", CD.SectionalState._fields, "| CapacityFactor fields:", CD.CapacityFactor._fields)
    for k, r in slots().items():
        print(f"(2) code {k}:")
        if isinstance(r, str): print("     ", r); continue
        for s, v in r.items(): print(f"      {s:18s}: {v}")
    d = gs.load(V.Y); conc = d["materials"]["conc"]
    ec2 = CD.EC2Code()
    m = T(ec2.rheological_model, conc, RH=70.0, A_c=90000.0, u=1200.0)
    print("(3) EC2Code.rheological_model(conc, RH, h0):", type(m).__name__ if not isinstance(m, str) else m, "| cement class used:", getattr(m, "cement_class", None), "(not passed by the caller)")
    rm = RH.EC2ReferenceModulus(); print("    EC2ReferenceModulus.E_c(conc fck 30, Ec declared 0):", T(rm.E_c, conc), "| Table 3.1 E_cm(C30) = 32837 | CodeReferenceModulus:", T(CD.CodeReferenceModulus(ec2).E_c, conc), "| repr:", repr(CD.CodeReferenceModulus(ec2)))
    R = B.DeclaredRule
    a = T(R, 25.0, source="s", domain=(0, 100)); b = T(R, 25.0, source="s", domain=(0, 100)); c = T(R, 26.0, source="s", domain=(0, 100))
    print("(4) DeclaredRule: a == b", a == b, "| a == c", a == c, "| hash equal", hash(a) == hash(b), "| repr", repr(a)[:70], "| at(50)", T(a.at, 50.0), "| at(500)", T(a.at, 500.0), "| mutate:", T(setattr, a, "value", 1.0), "| table:", T(lambda: R([[0, 1.0], [100, 3.0]], source="s", domain=(0, 100)).at(25.0)))
    print("    bad rules:", T(R, "abc", source="s", domain=(0, 1)), "|", T(R, 1.0, source="", domain=(0, 1)), "|", T(R, 1.0, source="s", domain=(5, 1)), "|", T(R, lambda t: 2 * t, source="s", domain=(0, 10)))
    ev = B.encode_value
    print("    encode_value: arrays equal", ev(np.arange(3.0)) == ev(np.arange(3.0)), "| differ", ev(np.arange(3.0)) != ev(np.arange(3.0) + 1e-12), "| set order-free", ev({1.0, 2.0}) == ev({2.0, 1.0}), "| object array:", T(ev, np.array([object()])), "| lambda:", T(ev, lambda x: x), "| function:", type(T(ev, np.sin)).__name__, "| unsupported:", T(ev, object()))
    print("    material tokens: same input equal", d["materials"]["steel"].content_token() == gs.load(V.Y)["materials"]["steel"].content_token(), "| different fyk differ", d["materials"]["steel"].content_token() != gs.load(V.Y.replace("fyk: 500.0", "fyk: 450.0"))["materials"]["steel"].content_token())
    model = RH.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, A_c=90000.0, u=1200.0, relaxation_class=2)
    print("(5) relaxation_function(t = t0):", T(B.relaxation_function, model, 28.0, 28.0), "| n_steps 0:", T(B.relaxation_function, model, 100.0, 28.0, 0), "| t < t0:", T(B.relaxation_function, model, 10.0, 28.0), "| aging t = t0:", T(B.aging_coefficient, model, 28.0, 28.0), "| aging t < t0:", T(B.aging_coefficient, model, 10.0, 28.0))
    print("    model.states('phi', 100):", T(model.states, "phi", 100.0), "| states('banana', 100):", T(model.states, "banana", 100.0), "| check_vocabulary:", T(type(model).check_vocabulary) if isinstance(getattr(type(model), "check_vocabulary", None), (classmethod, type(lambda: 0))) or True else None)
    ws = T(model.with_steel, f_pk=1860.0); print("    with_steel:", type(ws).__name__, getattr(ws, "f_pk", None), "| original untouched:", getattr(model, "f_pk", None))
    ps = gs.load(X1.YT.replace("works_in_compression: false", "works_in_compression: true"))["materials"]["strand"]
    print("    strand in compression (declared to work): sigma(-5e-3) =", float(ps.stress(-5e-3)), "(hand -975.0) | sigma(-0.02) =", round(float(ps.stress(-0.02)), 2), "| array", np.round(np.asarray(ps.stress_array(np.array([-5e-3, -0.02, -0.05]))), 2).tolist(), "| E:", ps.E)
    for fct, Ec in ((3.0, 0.0), (30.0, 30000.0), (-1.0, 30000.0)):
        y = V.Y.replace("fctm: 0.0, Ec: 0.0", f"fctm: {fct}, Ec: {Ec}"); r = T(gs.load, y); print(f"    concrete fct = {fct}, Ec = {Ec}:", "loads" if isinstance(r, dict) else r)
    nog = RH.EC2RheologicalModel(fck=40.0, cement_class="N", RH=70.0, relaxation_class=2)
    print("    model without geometry: phi ->", T(nog.phi, 1000.0, 28.0), "| eps_cd ->", T(nog.eps_cd, 1000.0, 3.0), "| with_geometry(A_c=0):", T(nog.with_geometry, A_c=0.0, u=1200.0), )
    mu = 1300.0 / 1860.0; hand = 0.66 * 2.5 * np.exp(9.1 * mu) * (1000.0 / 1000.0) ** (0.75 * (1 - mu)) * 1e-5
    print("    relaxation(t, mu) with steel f_pk 1860, class 2, mu = 0.6989, t = 1000 h = 41.667 d: hand (EN 1992-1-1 (3.29)) d_sigma/sigma = %.5f ->" % hand, T(lambda: model.with_steel(f_pk=1860.0).relaxation(1000.0 / 24.0, mu)), "| relaxation without steel bound ->", T(model.relaxation, 41.667, mu))
    tp = np.array([7.0, 28.0, 90.0]); t = np.array([7.0, 28.0, 90.0, 365.0, 3650.0]); f = lambda tt, a: (1 + 2 * (1 - np.exp(-(tt - a) / 100.0))) / 30000.0 if tt >= a else np.nan
    tab = np.array([[f(tt, a) for a in tp] for tt in t])
    tm = T(RH.TabulatedRheologicalModel, tp, t, tab, shrinkage=(np.array([7.0, 365.0, 3650.0]), np.array([0.0, -2e-4, -3e-4])), relaxation=lambda t, mu: 0.02 * mu)
    if isinstance(tm, str): print("    tabulated with shrinkage/relaxation tables:", tm)
    else: print("    tabulated: eps_imposed(365, 7) =", T(tm.eps_imposed, 365.0, 7.0), "(table: -2e-4) | relaxation(3650 d) =", T(tm.relaxation, 3650.0, 0.7), "| eps_imposed beyond the table:", T(tm.eps_imposed, 5000.0, 7.0), "| linearity_limit:", T(tm.linearity_limit, 100.0), "| phi:", T(tm.phi, 365.0, 28.0), "(table: J*E - 1 with E = 1/J(t',t'))")
