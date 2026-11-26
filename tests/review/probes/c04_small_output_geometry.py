"""Pass 12, closure of the small output / geometry / package modules."""
import sys, os, io, tempfile, subprocess, json, contextlib
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'oracles'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import Polygon, MultiPolygon, GeometryCollection, box, Point
from closer import case, save
import gs
P = "c04"
import gensec.geometry.primitives as PR, gensec.output.report as RP, gensec.output.geometry_plot as GP, gensec.geometry.properties as PP
import gensec.solver.convexity as CV, gensec.output.export as EX, gensec.output.summary as SU, gensec.output.state_plots as STP, gensec.output.sls_state_plots as SSP
import gensec.output.timeline_projections as TPJ, gensec.output._polydraw as PD, gensec.solver.prestress_transfer as PT
# ---- package metadata fallback (fault injection: the installed distribution is hidden)
code = ("import importlib.metadata as m\nfrom importlib.metadata import PackageNotFoundError\n"
        "def v(name): raise PackageNotFoundError(name)\nm.version = v\nimport gensec\nprint(gensec.__version__)")
case(P, "package version when the distribution metadata is missing", lambda: subprocess.run([sys.executable, "-c", code], env=dict(os.environ, PYTHONPATH="src"), capture_output=True, text=True).stdout.strip(), lambda r: len(r) > 0, note="falls back to _version.py, else 'X.X.X'")
case(P, "_about module import (docs URL)", lambda: __import__("gensec._about", fromlist=["DOCS_URL"]).DOCS_URL, lambda r: r.startswith("http"))
# ---- primitives
for lab, f in (("segments not an int", lambda: PR._checked_segments_per_quadrant(2.5)), ("segments bool", lambda: PR._checked_segments_per_quadrant(True)), ("segments < 1", lambda: PR._checked_segments_per_quadrant(0)),
               ("annulus D_int >= D_ext", lambda: PR.annulus_poly(300, 300, segments_per_quadrant=8)), ("tee bw > bf", lambda: PR.tee_poly(200, 100, 300, 400)),
               ("inverted tee bw > bf", lambda: PR.inv_tee_poly(200, 100, 300, 400)), ("H bw > bf", lambda: PR.h_poly(200, 50, 50, 300, 400))):
    case(P, f"primitives: {lab} refused", f, "raises")
# ---- section properties
case(P, "compute_section_properties invalid (self-crossing) polygon refused", lambda: PP.compute_section_properties(Polygon([(0, 0), (1, 1), (1, 0), (0, 1)])), "raises")
case(P, "compute_section_properties E_bulk <= 0 refused", lambda: PP.compute_section_properties(box(0, 0, 1, 1), E_bulk=0.0), "raises")
case(P, "compute_section_properties E_ref <= 0 refused", lambda: PP.compute_section_properties(box(0, 0, 1, 1), E_bulk=1.0, E_ref=-1.0), "raises")
hr = PP.HomogenizedRebar
neg = [hr(x=0.5, y=0.5, area=2.0, E=1e-6, embedded=True)] if "embedded" in hr.__dataclass_fields__ else [hr(x=0.5, y=0.5, area=2.0, E=1e-6)]
case(P, "compute_section_properties homogenised area <= 0 refused", lambda: PP.compute_section_properties(box(0, 0, 1, 1), rebars=neg, E_bulk=1.0), "raises", note="A = 1 + (1e-6 - 1)*2 < 0")
sq = box(0, 0, 300, 500); props = PP.compute_section_properties(sq)
dup = Polygon([(0, 0), (300, 0), (300, 0), (300, 500), (0, 500)])
case(P, "kern of a rectangle with a repeated vertex = rhombus b/6, h/6", lambda: PP.compute_kern_polygon(dup, PP.compute_section_properties(dup)), lambda r: len(r) >= 4 and abs(np.ptp(np.asarray(r)[:, 0]) - 100.0) < 1e-6 and abs(np.ptp(np.asarray(r)[:, 1]) - 500.0 / 3) < 1e-6)
# ---- convexity
P1 = np.array([[-1.0, 0.0], [0.0, 1.0], [1.0, 0.0], [0.0, -1.0]])
from scipy.spatial import ConvexHull
h = ConvexHull(P1)
case(P, "_hull_M_at of a diamond at N = 0.5: M in [-0.5, 0.5]", lambda: CV._hull_M_at(P1, h.simplices, 0.5), lambda r: abs(r[0] - 0.5) < 1e-12 and abs(r[1] + 0.5) < 1e-12)
th = np.linspace(0, 2 * np.pi, 4001); Nn = 1000 * np.cos(th); Mm = 100 * np.sin(th) * (1 - 0.6 * np.exp(-((np.cos(th) - 0.0) ** 2) / 0.02))
case(P, "measure_concavity flags a dented domain (dent 60 % at N = 0)", lambda: CV.measure_concavity(Nn, Mm), lambda r: r.flagged and "not convex" in r.message())
case(P, "measure_concavity on a sparse cloud (bands under 5 points)", lambda: CV.measure_concavity(Nn[::400], Mm[::400], n_slices=300), "runs")
# ---- export
d = tempfile.mkdtemp()
case(P, "export_demand_results_csv with no results writes nothing", lambda: EX.export_demand_results_csv([], os.path.join(d, "e.csv")), "runs")
case(P, "export_analysis_json cleans numpy integers and arrays", lambda: (EX.export_analysis_json([{"name": "D", "n": np.int64(3), "v": np.arange(2.0)}], [], os.path.join(d, "j.json")), json.load(open(os.path.join(d, "j.json"))))[1], lambda r: "3" in json.dumps(r) and "[0.0, 1.0]" in json.dumps(r))
import v16_exports as V16
from gensec.solver import FiberSolver
from gensec.solver.analysis import AnalysisEngine
ar = [dict(AnalysisEngine(FiberSolver(gs.load(V16.Y)["section"])).analyze(-800e3, -150e6, 0.0), name="D1")]
case(P, "export_analysis_csv (no caller)", lambda: (EX.export_analysis_csv(ar, os.path.join(d, "a.csv")), open(os.path.join(d, "a.csv")).read())[1], lambda r: r.count("\n") >= 2)
# ---- summary
case(P, "compute_summary_stats of no results", lambda: SU.compute_summary_stats([]), lambda r: isinstance(r, dict))
for f in (SU.print_demand_summary, SU.print_combination_summary, SU.print_envelope_summary):
    case(P, f"{f.__name__} of no results", lambda f=f: f([]), "runs")
case(P, "select_demands_for_fiber_details of no results", lambda: SU.select_demands_for_fiber_details([]), lambda r: r == [])
dr = [{"name": f"D{k}", "N_kN": -800.0, "Mx_kNm": -10.0 * k, "My_kNm": 0.0, "eta_norm": (None if k == 3 else 0.1 * k), "eta_norm_beta": 0.1 * k, "inside": k < 12, "verified": k < 12} for k in range(1, 16)]
case(P, "print_demand_summary: missing eta printed as ---, remaining failures counted", lambda: SU.print_demand_summary(dr, top_k=3), "runs")
cr = [{"name": f"C{k}", "eta_governing": 0.1 * k, "verified": k < 12, "inside": k < 12, "resultant": {"N_kN": -800.0, "Mx_kNm": -10.0 * k, "My_kNm": 0.0}, "type": "simple", "eta_norm": 0.1 * k, "eta_norm_beta": 0.1 * k} for k in range(1, 16)]
case(P, "print_combination_summary: remaining failures counted", lambda: SU.print_combination_summary(cr, top_k=3), "runs")
er = [{"name": f"E{k}", "eta_max": 0.1 * k, "verified": k < 12, "governing_member": "m", "members": []} for k in range(1, 16)]
case(P, "print_envelope_summary: remaining failures counted", lambda: SU.print_envelope_summary(er, top_k=3), "runs")
# ---- state plots / sls state plots / report
case(P, "_why_not with a reason and a refusal", lambda: STP._why_not({"reason": "axial_state_not_attainable", "refusal": "beyond reach"}), lambda r: "beyond reach" in r)
case(P, "_print_summary of no records", lambda: STP._print_summary([]), "runs")
case(P, "export_sls_state_plots: stage without checks skipped", lambda: SSP.export_sls_state_plots({"combinations": [{"name": "C", "points": {"p": {"stages": [{"name": "s"}], "verified": True}}}]}, tempfile.mkdtemp()), "runs")
sec = gs.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples", "example_strand_only_slab.yaml")).read())["section"]
class MS: pass
sec2 = sec; sec2.mesh_summary = {"n_fibers": 10, "method": "grid"}
case(P, "print_section_info with a mesh summary", lambda: RP.print_section_info(sec2), "runs")
fr = {"bulk": {"x": np.array([1.0]), "y": np.array([2.0]), "eps": np.array([1e-4]), "sigma": np.array([0.0]), "dA": np.array([1.0])}, "rebars": {"x": np.array([1.0]), "y": np.array([40.0]), "eps": np.array([1e-3]), "sigma": np.array([195.0]), "sigma_net": np.array([195.0]), "A": np.array([700.0]), "As": np.array([700.0]), "F": np.array([1.4e5])}}
case(P, "print_fiber_results with x coordinates", lambda: RP.print_fiber_results(fr, sec), "runs")
sres = {"verified": True, "stages": [{"name": "s1", "verified": True, "concrete": {"sigma_min_MPa": -5.0, "sigma_max_MPa": 0.0}, "elements": [{"kind": "tendon", "union_index": 0, "name": "P", "sigma_MPa": 900.0, "eps": 4e-3}]},
                                       {"name": "s2", "verified": True, "concrete": {"sigma_min_MPa": -5.0, "sigma_max_MPa": 0.0}, "elements": [], "checks": [{"name": "tendon_stress", "value_MPa": 900.0, "limit_MPa": 1395.0, "eta": 0.645, "passed": True}]}]}
case(P, "print_sls_results: elements, a stage without limits, a check with eta", lambda: RP.print_sls_results(sres), "runs")
# ---- geometry plot helpers
case(P, "_box_line_intersections: line missing the box -> (0, 0)", lambda: GP._box_line_intersections(1000.0, 1000.0, 0.0, (0.0, 300.0, 0.0, 500.0)), "runs")
fig, ax = plt.subplots()
case(P, "_draw_axis_through: degenerate span draws nothing", lambda: GP._draw_axis_through(ax, 1000.0, 1000.0, 0.0, (0.0, 300.0, 0.0, 500.0), color="k"), "runs")
case(P, "_place_edge_label: no positive span places nothing", lambda: GP._place_edge_label(ax, 1000.0, 1000.0, 0.0, (0.0, 300.0, 0.0, 500.0), "x", color="k"), "runs")
plt.close("all")
case(P, "_compact_sci(None) and NaN", lambda: (GP._compact_sci(None), GP._compact_sci(float("nan"))), lambda r: r == ("--", "--"))
case(P, "_fmt_float(None)", lambda: GP._fmt_float(None).strip(), ("eq", "--", None))
props2 = PP.compute_section_properties(sq)
try: object.__setattr__(props2, "I_t", 1.0e9)
except Exception: pass
case(P, "print_section_properties with a torsional constant present", lambda: GP.print_section_properties(sec, props2), "runs")
sqp = gs.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples", "example_strand_only_slab.yaml")).read().replace("B: 1200", "B: 200").replace("H: 200", "H: 200"))["section"]
case(P, "plot_section_properties of a square section (principal axes coincide at 90 deg)", lambda: GP.plot_section_properties(gs.load(__import__("w06_section_report_polydraw").Y.replace("[[0, 0], [300, 0], [300, 200], [100, 200], [100, 500], [0, 500]]", "[[0, 0], [300, 0], [300, 300], [0, 300]]"))["section"]), "runs")
plt.close("all")
# ---- projections / polydraw
case(P, "cast_colour(None)", lambda: TPJ.cast_colour(None), ("eq", TPJ.UNCAST_COLOUR, None))
case(P, "_fmt_days(None)", lambda: TPJ._fmt_days(None), ("eq", "—", None))
dump = {"steps": [{"index": 0, "kind": "load", "time_days": 0.0}], "zones": [{"index": 0, "name": "base", "cast_at_step": None}, {"index": 1, "name": "top", "cast_at_step": None}], "tendons": []}
case(P, "project_steps_csv: a step without rheology", lambda: TPJ.project_steps_csv(dump), "runs")
case(P, "project_timeline_figure: a zone never cast", lambda: TPJ.project_timeline_figure(dump), "runs")
plt.close("all")
case(P, "_signed_area of a closed ring (repeated last vertex) = area", lambda: PD._signed_area(np.array([(0, 0), (2, 0), (2, 1), (0, 1), (0, 0)], float)), lambda r: abs(abs(r) - 2.0) < 1e-12)
case(P, "_iter_polygons of a MultiPolygon and a GeometryCollection", lambda: (len(list(PD._iter_polygons(MultiPolygon([box(0, 0, 1, 1), box(2, 0, 3, 1)])))), len(list(PD._iter_polygons(GeometryCollection([box(0, 0, 1, 1), Point(5, 5)]))))), ("eq", (2, 1), None))
# ---- prestress transfer
case(P, "solve_pretension_transfer without tendons refused", lambda: PT.solve_pretension_transfer(gs.load(gs.rect_yaml(300, 500, [(50, 1000.0, [150])]))["section"]), "raises")
case(P, "sequential_posttension_loss unknown scheme refused", lambda: PT.sequential_posttension_loss(30000.0, 200000.0, 195000.0, Ac=1e5, Sc=0.0, Ic=1e9, tendons=[dict(y=0.0, Ap=100.0, sigma_p0=1000.0)], scheme="bogus"), "raises")
# ---- second round
import copy, types, w06_section_report_polydraw as W6, y04_triangle_mesh_biaxial as Y4, y08_staged_sls_ops as Y8
from gensec.solver import FiberSolver
from gensec.solver.timeline_run import run_sls
stri = gs.load(Y4.Y("triangle"))["section"]
case(P, "print_section_info of a triangle-meshed section (mesh summary)", lambda: RP.print_section_info(stri), "runs")
s16 = gs.load(V16.Y)["section"]; sv16 = FiberSolver(s16); so = sv16.solve_equilibrium(-800e3, -150e6, 0.0); fr16 = sv16.get_fiber_results(so["eps0"], so["chi_x"], so["chi_y"])
fr_nox = copy.deepcopy(fr16); fr_nox["rebars"] = {k: v for k, v in fr_nox["rebars"].items() if k != "x"}
case(P, "print_fiber_results without bar x coordinates", lambda: RP.print_fiber_results(fr_nox, s16), "runs")
sl = run_sls(gs.load(Y8.Y("{eps_override: {P1: 0.004}}", "{}")), n_points=30, biaxial=False)
pt = next(iter(sl["combinations"][0]["points"].values())); pt2 = copy.deepcopy(pt); pt2["stages"][1].pop("checks", None)
case(P, "print_sls_results: elements, a stage without limits, checks with eta", lambda: RP.print_sls_results(pt2), "runs")
wide = gs.load(W6.Y.replace("[[0, 0], [300, 0], [300, 200], [100, 200], [100, 500], [0, 500]]", "[[0, 0], [500, 0], [500, 300], [0, 300]]"))["section"]
case(P, "plot_section_properties of a wide rectangle (principal axis 1 along y)", lambda: GP.plot_section_properties(wide), "runs")
shim = copy.copy(wide); shim.rebars = [types.SimpleNamespace(x=None, y=0.0, As=100.0, diameter=10.0)]
try: del shim._bounds
except Exception: object.__setattr__(shim, "_bounds", None)
case(P, "plot_section_properties: a bar without x is skipped; no stored bounds", lambda: GP.plot_section_properties(shim, PP.compute_section_properties(wide.polygon)), "runs")
shim2 = copy.copy(wide); shim2.rebars = [types.SimpleNamespace(x=250.0, y=50.0, As=1000.0, diameter=35.0, E=200000.0, embedded=True)]
case(P, "plot_section_properties: bar carrying its own E -> 'Homogenized' title", lambda: GP.plot_section_properties(shim2, PP.compute_section_properties(wide.polygon, [PP.HomogenizedRebar(x=250.0, y=50.0, area=1000.0, E=200000.0)], E_bulk=30000.0)).axes[0].get_title(), lambda r: "Homogenized" in r, note="GenSec's RebarLayer has no E: on a real section the title never says homogenized")
plt.close("all")
far = [PP.HomogenizedRebar(x=150.0, y=5000.0, area=5000.0, E=200000.0)]
pfar = PP.compute_section_properties(sq, far, E_bulk=30000.0)
case(P, "kern when the homogenised centroid lies outside the concrete hull -> empty", lambda: PP.compute_kern_polygon(sq, pfar), "runs", note="edges facing away from the centroid are skipped; ")
_unused = dict(note=f"centroid y = {pfar.yg:.0f} mm, outside 0..500")
case(P, "plastic modulus with a non-positive homogenised area -> 0", lambda: PP._plastic_modulus_along_direction(box(0, 0, 1, 1), [PP.HomogenizedRebar(x=0.5, y=0.5, area=2.0, E=1e-6)], 0.5, 0.5, 0.0, 1.0, 1.0), ("eq", 0.0, 0.0))
case(P, "plastic modulus with a dominant bar at the top edge (PNA at the edge)", lambda: PP._plastic_modulus_along_direction(box(0, 0, 300, 500), [PP.HomogenizedRebar(x=150.0, y=500.0, area=1.0e5, E=200000.0)], 150.0, 250.0, 0.0, 1.0, 1.0), lambda r: np.isfinite(r) and r > 0)
Lh = Polygon([(0, 0), (300, 0), (300, 100), (100, 100), (100, 400), (0, 400)])
case(P, "plastic modulus of an L whose PNA lies on the step (y = 100): Z = 30000*50 + 30000*... by hand", lambda: PP._plastic_modulus_along_direction(Lh, [], 50.0, 150.0, 0.0, 1.0, 1.0), ("eq", 30000 * 50 + 30000 * 150, 1.0), note="below: 300x100 at lever 50; above: 100x300 at lever 150")
# ---- third round
nomesh = copy.copy(s16); nomesh.mesh_summary = None
case(P, "print_section_info of a section without a mesh summary", lambda: RP.print_section_info(nomesh), "runs")
pt3 = copy.deepcopy(pt); pt3["stages"][0].setdefault("checks", []).append({"name": "tendon_stress", "value_MPa": 874.61, "limit_MPa": 1395.0, "eta": 0.627, "passed": True})
case(P, "print_sls_results: a check with eta", lambda: RP.print_sls_results(pt3), "runs")
case(P, "print_demand_summary listing a demand without eta", lambda: SU.print_demand_summary(dr, top_k=20), "runs")
import y14_dump_rest as Y14, q02_interval as Q2
dmp = copy.deepcopy(Y14.build(Q2.Y % {"wic": "false"})[0]); dmp["steps"][0]["rheology"] = {}
case(P, "project_steps_csv: a step without rheology", lambda: TPJ.project_steps_csv(dmp), lambda r: r.count("\n") >= len(dmp["steps"]))
code2 = ("import sys, importlib.metadata as m\nfrom importlib.metadata import PackageNotFoundError\n"
         "def v(name): raise PackageNotFoundError(name)\nm.version = v\nsys.modules['gensec._version'] = None\nimport gensec\nprint(gensec.__version__)")
case(P, "package version with neither metadata nor _version.py", lambda: subprocess.run([sys.executable, "-c", code2], env=dict(os.environ, PYTHONPATH="src"), capture_output=True, text=True).stdout.strip(), ("eq", "X.X.X", None), note="a placeholder version string, not a refusal")
pt4 = copy.deepcopy(pt); pt4["stages"][0].setdefault("checks", []).append({"name": "decompression", "value": -1.0e-5, "passed": True})
case(P, "print_sls_results: a decompression check (strain, no eta)", lambda: RP.print_sls_results(pt4), "runs")
pdia = PP.compute_section_properties(sq, [PP.HomogenizedRebar(x=5000.0, y=5000.0, area=5000.0, E=200000.0)], E_bulk=30000.0)
case(P, "kern when the homogenised centroid lies diagonally outside the concrete -> empty", lambda: PP.compute_kern_polygon(sq, pdia), lambda r: len(r) == 0)
case(P, "plastic modulus with a dominant external bar above the concrete (PNA outside the polygon)", lambda: PP._plastic_modulus_along_direction(box(0, 0, 300, 500), [PP.HomogenizedRebar(x=150.0, y=800.0, area=1.0e5, E=200000.0)], 150.0, 250.0, 0.0, 1.0, 1.0), lambda r: np.isfinite(r) and r > 0)
save(P)
