"""Remaining loader / geometry / API branches, each against a hand value.
(1) Section-level bulk pre-strain (`section: {prestrain: b}` or its alias `eps_init`): the bulk law is evaluated at
    eps_section + b.  Section 300x500 of v16 without bars (plain concrete, fcd = 17, parabola), b = -5e-4:
      plane eps = 0      -> sigma = -17*(1 - (1 - 0.25)^2) = -7.4375 MPa -> N = -7.4375*150000 = -1115.63 kN
      plane eps = +5e-4  -> sigma = 0 -> N = 0
      largest compression: -17*150000 = -2550.0 kN (unchanged)
    Both aliases with different values -> refused.
(2) Tendon `parent:` override and zone look-up by index on the composite section of v13.
(3) A section made of two disjoint rectangles (MultiPolygon): what is kept (reported).
(4) API: the 3-D surface payload after a contour call is in kN and kNm; yaml_path input equals yaml_text input.
(5) A prestress action referring to a tendon by index."""
import sys, os, warnings, io, contextlib, tempfile
warnings.simplefilter("ignore")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
import numpy as np, gs
with contextlib.redirect_stdout(io.StringIO()):
    import v16_exports as V, v13_activate_bulk as V13, y11_loader_features as Y11, y12_server_cli_rest as Y12
from gensec.solver import FiberSolver, NMDiagram
from gensec import api
def T(f, *a, **k):
    try: return f(*a, **k)
    except BaseException as e: return f"{type(e).__name__}: {' '.join(str(e).split())[:150]}"
def plain(extra):
    y = V.Y; a = y.index("  rebars:"); b = y.index("demands:")
    return y[:a] + extra + y[b:]
if __name__ == "__main__":
    for lab, extra in (("no pre-strain", ""), ("prestrain: -0.0005", "  prestrain: -0.0005\n"), ("eps_init: -0.0005", "  eps_init: -0.0005\n"), ("both, different", "  prestrain: -0.0005\n  eps_init: -0.0004\n"), ("both, equal", "  prestrain: -0.0005\n  eps_init: -0.0005\n"), ("prestrain: NaN", "  prestrain: .nan\n")):
        d = T(gs.load, plain(extra))
        if isinstance(d, str): print(f"(1) {lab}: {d}"); continue
        sv = FiberSolver(d["section"]); n0 = sv.integrate(0.0, 0.0, 0.0)[0] / 1e3; n1 = sv.integrate(5e-4, 0.0, 0.0)[0] / 1e3
        nm = NMDiagram(sv).generate(n_points=60); N = np.asarray(nm["N"], float)
        print(f"(1) {lab}: N(plane 0) = {n0:.2f} kN | N(plane +5e-4) = {n1:.2f} kN | domain N in [{np.nanmin(N)/1e3:.1f}, {np.nanmax(N)/1e3:.1f}] kN")
    print("    hand with b = -5e-4: -1115.63 ; 0.00 ; N_min = -2550.0")
    y2 = V13.Y(5.858e-4, -100.0, 0.0).replace("demands:", "  rebars:\n    - {name: R1, x: 150, y: 450, As: 500.0, material: steel, parent: base, embedded: true}\n    - {name: R2, x: 150, y: 450, As: 500.0, material: steel, embedded: true}\ndemands:").replace("materials:\n", "materials:\n  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}\n")
    d2 = T(gs.load, y2)
    if isinstance(d2, str): print("(2)", d2)
    else:
        sec = d2["section"]; print("(2) zone names", sec.zone_names, "| zone_index('topping')", T(sec.zone_index, "topping"), "| zone_index(1)", T(sec.zone_index, 1), "| zone_index(7)", T(sec.zone_index, 7), "| n_zones", sec.n_zones,
              "| rebar parents (R1 declared base at y = 450 inside the topping; R2 geometric):", T(lambda: np.asarray(getattr(sec, "mat_indices_rebar", getattr(sec, "rebar_parents", None))).tolist()), "| material of fibre 0:", T(lambda: type(sec.get_material_for_fiber(0)).__name__))
    y3 = plain("").replace("  B: 300\n  H: 500\n", "  shape: custom\n  params: {exterior: [[0, 0], [300, 0], [300, 200], [0, 200]], parts: [[[0, 300], [300, 300], [300, 500], [0, 500]]]}\n  mesh_size: 10\n  mesh_method: grid\n").replace("  n_fibers_y: 100\n  n_fibers_x: 60\n", "")
    d3 = T(gs.load, y3); print("(3) two disjoint parts via an unknown key 'parts':", d3 if isinstance(d3, str) else f"loaded, area {d3['section'].polygon.area:.0f} mm2")
    from shapely.geometry import box, MultiPolygon
    from gensec.geometry.geometry import GenericSection
    conc = gs.load(plain(""))["materials"]["conc"]
    s3 = T(GenericSection, polygon=MultiPolygon([box(0, 0, 300, 200), box(0, 300, 300, 400)]), bulk_material=conc, rebars=[], mesh_size=10.0)
    print("    GenericSection(MultiPolygon of 60000 + 30000 mm2):", s3 if isinstance(s3, str) else f"kept area {s3.polygon.area:.0f} mm2 of 90000 (the smaller part is dropped{'' if s3.polygon.area > 89999 else ' in silence'})")
    api.clear_cache() if hasattr(api, "clear_cache") else None
    c = api.contour_at_N(yaml_text=Y12.SMALL, N_kN=-800.0); a = api.analyze(yaml_text=Y12.SMALL)
    dom = a.domain.model_dump() if hasattr(a, "domain") and a.domain is not None else {}
    surf = dom.get("surface") or {}
    print("(4) domain payload keys:", list(dom.keys()), "| surface keys:", list(surf.keys()), "| ranges:", {k: (round(min(v), 1), round(max(v), 1)) for k, v in surf.items() if isinstance(v, list) and v and isinstance(v[0], (int, float))}, "| hand: N in [-3275, +820] kN, Mx within +-316 kNm, My within +-147 kNm")
    p = os.path.join(tempfile.mkdtemp(), "in.yaml"); open(p, "w").write(Y12.SMALL)
    b = T(lambda: api.analyze(yaml_path=p)); print("    yaml_path input:", b if isinstance(b, str) else [r.model_dump()["status"] for r in b.verification], "| yaml_text input:", [r.model_dump()["status"] for r in a.verification], "| missing file:", T(lambda: api.analyze(yaml_path=p + ".nope")))
    print("(5) prestress action ref by index 0:", Y11.run(Y11.Y(Y11.STR_C, "Ap: 700", "        prestress_actions: [{P_kN: 500.0, ref: 0}]")), "| index 7:", Y11.run(Y11.Y(Y11.STR_C, "Ap: 700", "        prestress_actions: [{P_kN: 500.0, ref: 7}]")))
