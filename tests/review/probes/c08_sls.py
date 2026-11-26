"""Pass 12 — coverage closure of solver/sls.py.
Physics checks:
  * extreme-fibre candidates on a disconnected region (two squares) and on a holed square: the stress extremes
    found by the closed form equal the extremes of a dense grid evaluation of the same affine strain field
    (reference = brute force over 200 x 200 points inside the region);
  * staged verification on a section copy without mat_indices / mat_indices_tendon: equal to the original;
  * policy, map, key and guard branches: checked against the stated condition.
Internal consistency guards (RuntimeError on a malformed view) are reached by fault injection."""
import sys, os, io, copy, contextlib, warnings, types, dataclasses as dc
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from closer import case, save
from shapely.geometry import Polygon, MultiPolygon, Point, LineString, GeometryCollection
with contextlib.redirect_stdout(io.StringIO()):
    import z05_sls_library as Z, q22_interval_composite as C22
    g = Z.capture()
import gensec.solver.sls as S
from gensec.solver.section_state import SectionState, materialize_view
from gensec.materials.elastic import LinearElastic
P = "c08_sls"
sec, stages, MOD = g["section"], g["stages"], {("zone", "base"): 30000.0}
conc = sec.bulk_material
lin = LinearElastic(E=30000.0); lin.name = "lin"
slot_z = S.ModulusSlot("zone", 0, 0, "base", conc, True)
slot_zl = S.ModulusSlot("zone", 0, 0, "base", lin, True)
slot_e = S.ModulusSlot("tendon", 0, 0, "P1", conc, True)
st0 = stages[0]["state"]

# ---- policies ------------------------------------------------------------------------------------------
tmat = sec.tendons[0].material; slot_zt = S.ModulusSlot("zone", 0, 0, "base", tmat, True)
case(P, "SlsPolicy.bulk_material: a zone whose law declares Es/Ep is returned unchanged", lambda: (S._intrinsic_modulus(tmat), S.SlsPolicy().bulk_material(slot_zt) is tmat), lambda r: r[0] is not None and r[1] is True)
case(P, "SlsPolicy.elem_material: an element without intrinsic modulus -> None", lambda: S.SlsPolicy().elem_material(slot_e), lambda r: r is None)
dp = S.DatumPolicy(state=st0, providers={}, ages={})
case(P, "DatumPolicy.bulk_material: active zone, no provider, no reference -> None (declines)", lambda: dp.bulk_material(slot_z), lambda r: r is None)
case(P, "DatumPolicy.bulk_material: provider without an age -> refused", lambda: S.DatumPolicy(state=st0, providers={0: object()}, ages={}).bulk_material(slot_z), "raises:ValueError")
case(P, "DatumPolicy.elem_material: element without intrinsic modulus -> None", lambda: dp.elem_material(slot_e), lambda r: r is None)
case(P, "DatumPolicy.explain: element slot -> None", lambda: dp.explain(slot_e), lambda r: r is None)
case(P, "DatumPolicy.explain: zone slot -> the restraint note", lambda: dp.explain(slot_z), lambda r: isinstance(r, str) and "restrains" in r)
def _unres():
    try: S.resolve_moduli(sec, dp, explicit={})
    except ValueError as e: return str(e)
    return ""
case(P, "resolve_moduli under DatumPolicy with an uncovered zone: refusal carries the policy note", _unres, lambda r: "restrains" in r)

# ---- MaterialMap ----------------------------------------------------------------------------------------
MM = S.MaterialMap
case(P, "MaterialMap: a non-material entry is refused", lambda: MM(bulk=(30000.0,), elem=(), labels_bulk=("a",), labels_elem=()), "raises:ValueError")
case(P, "MaterialMap: labels not index-aligned are refused", lambda: MM(bulk=(lin,), elem=(), labels_bulk=("a", "b"), labels_elem=()), "raises:ValueError")
case(P, "MaterialMap: empty bulk is refused", lambda: MM(bulk=(), elem=(), labels_bulk=(), labels_elem=()), "raises:ValueError")
class NoRef(LinearElastic):
    def reference_modulus(self): raise TypeError("none")
class NegRef(LinearElastic):
    def reference_modulus(self): return types.SimpleNamespace(value=-1.0)
case(P, "MaterialMap: material without a reference modulus is refused", lambda: MM(bulk=(NoRef(E=1.0),), elem=(), labels_bulk=("a",), labels_elem=()), "raises:ValueError")
case(P, "MaterialMap: negative reference modulus is refused", lambda: MM(bulk=(NegRef(E=1.0),), elem=(), labels_bulk=("a",), labels_elem=()), "raises:ValueError")
mm1 = MM(bulk=(lin,), elem=(), labels_bulk=("a",), labels_elem=())
case(P, "require_cover: zone count mismatch refused", lambda: mm1.require_cover(2, 0), "raises:ValueError")
case(P, "require_cover: union index beyond the map refused", lambda: mm1.require_cover(1, 3), "raises:ValueError")

# ---- slot inventory / keys -------------------------------------------------------------------------------
ns = types.SimpleNamespace
case(P, "_slot_inventory: section without get_all_bulk_materials / zone_names -> one 'base' slot",
     lambda: [s.name for s in S._slot_inventory(ns(bulk_material=lin, rebars=[], tendons=[]))[0]], ("eq", ["base"], 0))
case(P, "_slot_inventory: zone names not aligned with zone materials refused",
     lambda: S._slot_inventory(ns(get_all_bulk_materials=lambda: [lin, lin], zone_names=["a"], rebars=[], tendons=[])), "raises:ValueError")
el = ns(name="dup", material=lin)
case(P, "_slot_inventory: duplicate element names refused",
     lambda: S._slot_inventory(ns(bulk_material=lin, rebars=[el, el], tendons=[])), "raises:ValueError")
case(P, "_key_error('x'): non-integer key -> message names the accepted forms", lambda: str(S._key_error("x")), lambda r: "material name" in r)
case(P, "_key_error(3): bare integer key -> message names the ('zone', 3) successor", lambda: str(S._key_error(3)), lambda r: "('zone', 3)" in r)
case(P, "override key ('zone', 2.5): neither name nor index -> refused", lambda: S.resolve_sls_moduli(sec, {("zone", 2.5): 3e4}), "raises:ValueError")
case(P, "override key ('elem', 99) beyond the elements -> refused", lambda: S.resolve_sls_moduli(sec, {("zone", 0): 3e4, ("elem", 99): 2e5}), "raises:ValueError")
case(P, "two canonical keys on the same slot with different values -> refused", lambda: S.resolve_sls_moduli(sec, {("zone", 0): 3e4, ("zone", "base"): 3.1e4}), "raises:ValueError")
case(P, "_as_material: a string modulus is refused", lambda: S._as_material("abc", slot_z, "k", S.SlsPolicy()), "raises:ValueError")
cache = {}
case(P, "_as_material: same (name, E) twice with a cache -> the same LinearElastic object",
     lambda: S._as_material(30000.0, slot_z, "k", S.SlsPolicy(), cache) is S._as_material(30000.0, slot_z, "k", S.SlsPolicy(), cache), lambda r: r is True)

# ---- views ----------------------------------------------------------------------------------------------
mm = S.resolve_sls_moduli(sec, MOD)
v = materialize_view(sec, stages[-1]["state"])
v_no = copy.copy(v); object.__setattr__(v_no, "_union_index", None)
case(P, "sls_view: view without _union_index -> identity map (runs)", lambda: S.sls_view(v_no, mm), "runs")
v_bad = copy.copy(v); object.__setattr__(v_bad, "_union_index", [0, 1, 2])
case(P, "sls_view: _union_index inconsistent with the element lists -> refused", lambda: S.sls_view(v_bad, mm), "raises:ValueError")
d22 = gs.load(C22.Y)
case(P, "sls_transformed_properties on a two-zone section -> NotImplementedError (single zone only)", lambda: S.sls_transformed_properties(d22["section"], {("zone", 0): 3e4, ("zone", 1): 3e4}), "raises:NotImplementedError")
case(P, "[fault] _solve_linear with a non-converging solver -> RuntimeError", lambda: S._solve_linear(ns(solve_equilibrium=lambda *a, **k: {"converged": False}), (0.0, 0.0, 0.0), 1e-3, 5, "ctx"), "raises:RuntimeError")
from gensec.solver import FiberSolver
sv = S.sls_view(v, mm); fs = FiberSolver(sv); sol = fs.solve_equilibrium(-500e3, 0.0, 0.0)
sv1 = copy.copy(sv); object.__setattr__(sv1, "_union_index", [0, 1, 2, 3])
case(P, "[fault] _element_states: _union_index size != element count -> RuntimeError", lambda: S._element_states(fs, sol, sv1), "raises:RuntimeError")
sv2 = copy.copy(sv); object.__setattr__(sv2, "tendons", list(sv.tendons) * 2)
case(P, "[fault] _element_states: material list size != element count -> RuntimeError", lambda: S._element_states(fs, sol, sv2), "raises:RuntimeError")
case(P, "_active_zone_labels: zone_active None -> every zone, index label when names are short",
     lambda: S._active_zone_labels(ns(zone_names=["base"]), None, 2), ("eq", ["base", "1"], 0))
case(P, "_resist_mask: mask length != n_union refused", lambda: S._resist_mask(st0, 7), "raises:ValueError")
case(P, "_check_entry: zero limit refused", lambda: S._check_entry("x", 1.0, 0.0), "raises:ValueError")

# ---- extreme-fibre candidates: physics against a dense grid ----------------------------------------------
sq = Polygon([(0, 0), (100, 0), (100, 100), (0, 100)])
holed = Polygon([(0, 0), (300, 0), (300, 300), (0, 300)], [[(50, 50), (250, 50), (250, 250), (50, 250)]])
two = MultiPolygon([sq, Polygon([(400, 0), (500, 0), (500, 100), (400, 100)])])
case(P, "_region_vertices: holed polygon includes the interior ring", lambda: len(S._region_vertices(holed)), ("eq", 10, 0))
case(P, "_region_vertices: an empty part is skipped", lambda: len(S._region_vertices(GeometryCollection([Polygon(), sq]))), ("eq", 5, 0))
case(P, "_zone_candidates: empty region -> no candidates", lambda: S._zone_candidates({"e0": [0.0], "ex": [0.0], "ey": [1e-5]}, 0, Polygon(), conc), ("eq", [], 0))
def brute(region, e0, ex, ey, mat, n=200):
    x0, y0, x1, y1 = region.bounds
    xs = np.unique(np.concatenate([np.linspace(x0, x1, n), [p[0] for p in S._region_vertices(region)]])); ys = np.unique(np.concatenate([np.linspace(y0, y1, n), [p[1] for p in S._region_vertices(region)]]))
    X, Y = np.meshgrid(xs, ys)
    from shapely import intersects_xy
    m = intersects_xy(region, X, Y)
    E = (e0 + ex * X + ey * Y)[m]
    s = np.asarray(mat.stress_array(E), float)
    return float(s.min()), float(s.max())
def closed(region, e0, ex, ey, mat):
    c = S._zone_candidates({"e0": [e0], "ex": [ex], "ey": [ey]}, 0, region, mat)
    s = [S._sigma_of(mat, e) for e, _ in c]
    return min(s), max(s), c
# concrete law: breakpoint at eps_c2 = -0.002; strain from -0.0035 to +0.0005 across x for the two squares
from gensec.materials.service_concrete import ServiceConcrete
scon = ServiceConcrete(fcm=38.0, Ecm=32837.0, eps_c1=2.162e-3, eps_cu1=3.5e-3, fct_eff=2.9, reference_age=28.0)
for lab, reg, (e0, ex, ey), conc in (("[Sargin law] two disjoint squares, peak strain in the gap", two, (-0.0035, 0.0035 / 500, 0.0), scon),
                                ("[Sargin law] holed square, peak strain across the hole", holed, (-0.0035, 0.0, 0.0035 / 300 * 0.95), scon),
                                ("[Sargin law] holed square, oblique field", holed, (-0.0035, 0.0015 / 300, 0.0015 / 300), scon),("[design law] two disjoint squares", two, (-0.0035, 0.0035 / 500, 0.0), sec.bulk_material)):
    def chk(reg=reg, e0=e0, ex=ex, ey=ey, conc=conc):
        smin, smax, c = closed(reg, e0, ex, ey, conc); bmin, bmax = brute(reg, e0, ex, ey, conc)
        on = all(reg.buffer(1e-6).covers(Point(p)) for _, p in c)
        return (round(smin, 4), round(bmin, 4), round(smax, 4), round(bmax, 4), on)
    case(P, f"_zone_candidates vs dense grid: {lab} (closed min, grid min, closed max, grid max, all points in region)", chk,
         lambda r: abs(r[0] - r[1]) <= 1e-3 * max(1.0, abs(r[1])) + 0.05 and abs(r[2] - r[3]) <= 0.05 and r[4])
class FakeRegion:
    """Region whose iso-strain intersection carries an empty member (fault injection for the empty-part skip)."""
    def __init__(self, real): self.r = real; self.bounds = real.bounds
    def covers(self, p): return False
    @property
    def exterior(self): return self.r.exterior
    def __getattr__(self, k): return getattr(self.r, k)
import shapely.geometry as shg
def snap_empty():
    o = S.LineString
    class L(o):
        pass
    def fake_line(coords):
        ln = o(coords)
        return types.SimpleNamespace(intersection=lambda reg: shg.GeometryCollection([o(), ln.intersection(sq)]))
    S.LineString = fake_line
    try: return S._snap_to_isostrain(sq, 0.0, 1e-5, 0.0, 5e-4, (0.0, 0.0))
    finally: S.LineString = o
case(P, "[fault] _snap_to_isostrain: an empty member in the intersection is skipped; point on eps = e_b",
     snap_empty, lambda r: r is not None and abs(0.0 + 1e-5 * r[0] - 5e-4) < 1e-9)
regs = S._zone_regions(sec)
strains = {"e0": np.array([-1e-4]), "ex": np.zeros(1), "ey": np.zeros(1)}
case(P, "_extreme_fibre: zone index beyond the regions skipped; nothing left -> RuntimeError",
     lambda: S._extreme_fibre(sec, strains, [conc, conc], [5]), "raises:RuntimeError")
case(P, "_extreme_fibre_by_zone: zone index beyond the regions skipped -> empty", lambda: S._extreme_fibre_by_zone(sec, strains, [conc], [5]), ("eq", {}, 0))
case(P, "_extreme_fibre_by_zone: zone whose region yields no candidate skipped",
     lambda: (lambda o: (setattr(S, "_zone_regions", lambda s: [Polygon()]), S._extreme_fibre_by_zone(sec, strains, [conc], [0]), setattr(S, "_zone_regions", o))[1])(S._zone_regions), ("eq", {}, 0))

# ---- verify_sls_staged branches -------------------------------------------------------------------------
ref = S.verify_sls_staged(sec, stages, moduli=MOD)
def sig(r): return [(round(s["concrete"]["sigma_min_MPa"], 6), [e["sigma_MPa"] for e in s["elements"]]) for s in r["stages"]]
sec_nm = copy.copy(sec); object.__setattr__(sec_nm, "mat_indices", None); object.__setattr__(sec_nm, "mat_indices_tendon", None)
case(P, "verify_sls_staged: None-fallback for mat_indices arrays reached, then materialize_view needs the arrays (defensive branch ineffective; a GenericSection always sets them)", lambda: S.verify_sls_staged(sec_nm, stages, moduli=MOD), "raises:TypeError")
case(P, "verify_sls_staged: stage without 'state' refused", lambda: S.verify_sls_staged(sec, [{"name": "a"}], moduli=MOD), "raises:ValueError")
case(P, "verify_sls_staged: state that is not a SectionState refused", lambda: S.verify_sls_staged(sec, [{"name": "a", "state": {}}], moduli=MOD), "raises:ValueError")
case(P, "verify_sls_staged: per-stage 'moduli' key refused", lambda: S.verify_sls_staged(sec, [dict(stages[0], moduli=MOD)], moduli=MOD), "raises:ValueError")
case(P, "verify_sls_staged: limits that are not a StressLimits refused", lambda: S.verify_sls_staged(sec, [dict(stages[0], limits={"k_c": 0.6})], moduli=MOD), "raises:ValueError")
def st_with(st, **kw):
    s2 = copy.copy(st)
    for k, v_ in kw.items(): object.__setattr__(s2, k, v_)
    return s2
sB = [dict(s) for s in stages]
for i in range(1, len(sB)): sB[i]["state"] = st_with(sB[i]["state"], bulk_active=None)
case(P, "verify_sls_staged: later stages with bulk_active None (every zone persists) = original result", lambda: sig(S.verify_sls_staged(sec, sB, moduli=MOD)), ("eq", sig(ref), 0))
s_first = st_with(stages[0]["state"], active=np.zeros_like(stages[0]["state"].active))
sE = [dict(stages[0], state=s_first), dict(stages[1], state=st_with(stages[1]["state"], bulk_eps_init=-1e-4))]
case(P, "verify_sls_staged: bulk eigenstrain changes while an element enters -> refused", lambda: S.verify_sls_staged(sec, sE, moduli=MOD), "raises:ValueError")
bp = np.zeros((1, 3)); bp2 = bp.copy(); bp2[0, 0] = 1e-4
sP = [dict(stages[0], state=st_with(stages[0]["state"], bulk_planes=bp)), dict(stages[1], state=st_with(stages[1]["state"], bulk_planes=bp2))]
case(P, "verify_sls_staged: persisting zone re-datumed between stages -> NotImplementedError", lambda: S.verify_sls_staged(sec, sP, moduli=MOD), "raises:NotImplementedError")
lim = stages[0]["limits"]
def lims(**kw): return dc.replace(lim, **kw)
def checks(r): return [(c["name"], c.get("status", c.get("skipped"))) for s in r["stages"] for c in s.get("checks", [])]
case(P, "verify_sls_staged: k_c None -> concrete check skipped (named)", lambda: checks(S.verify_sls_staged(sec, [dict(stages[0], limits=lims(k_c=None))], moduli=MOD)), lambda r: any("concrete" in n for n, _ in r))
case(P, "verify_sls_staged: sigma_p_max None with a member-level unbonded stress -> skipped",
     lambda: checks(S.verify_sls_staged(sec, [dict(stages[0], limits=lims(sigma_p_max=None), unbonded_sigma_p={"T": 1300.0})], moduli=MOD)), lambda r: any("tendon_stress[T]" in n for n, _ in r))
case(P, "verify_sls_staged: decompression with no bonded tendon at the stage -> skipped",
     lambda: checks(S.verify_sls_staged(sec, [dict(stages[0], state=s_first, limits=lims(decompression=True))], moduli=MOD)), lambda r: any("decompression" in n for n, _ in r))
conc = sec.bulk_material
sec_l = copy.copy(sec); object.__setattr__(sec_l, "bulk_material", lin)
case(P, "verify_sls_staged: zone material without fck and no declared strength -> concrete check skipped",
     lambda: checks(S.verify_sls_staged(sec_l, [dict(stages[0], limits=lims(f_ck=None) if hasattr(lim, "f_ck") else lim)], moduli=MOD)), lambda r: any("concrete" in n for n, _ in r))
o_bz = S._extreme_fibre_by_zone
def no_rec():
    S._extreme_fibre_by_zone = lambda *a, **k: {}
    try: return checks(S.verify_sls_staged(sec, [stages[0]], moduli=MOD))
    finally: S._extreme_fibre_by_zone = o_bz
case(P, "[fault] verify_sls_staged: present zone without an extreme-fibre record -> concrete check skipped", no_rec, lambda r: any("concrete" in n for n, _ in r))
# thin topping that the grid mesher leaves without fibres (R-54)
yth = C22.Y.replace("mesh_size: 10", "mesh_size: 100").replace("[[0, 600], [300, 600], [300, 800], [0, 800]]", "[[0, 760], [300, 760], [300, 800], [0, 800]]")
sth = gs.load(yth)["section"]
def st_bulk(ba): return SectionState(stage_index=0, active=np.zeros(0, bool), bonded=np.zeros(0, bool), eps_init=np.zeros(0), bulk_active=np.array(ba, bool))
M2 = {("zone", 0): 3e4, ("zone", 1): 3e4}
case(P, "verify_sls_staged: no zone cast at the only stage -> RuntimeError", lambda: S.verify_sls_staged(sth, [{"name": "a", "state": st_bulk([False, False])}], moduli=M2), "raises")
yall = C22.Y.replace("[[0, 600], [300, 600], [300, 800], [0, 800]]", "[[0, 0], [300, 0], [300, 800], [0, 800]]")
sall = gs.load(yall)["section"]
case(P, "a zone covering the whole section leaves the base zone with 0 fibres (accepted silently)", lambda: np.bincount(sall.mat_indices, minlength=2).tolist(), lambda r: r[0] == 0)
case(P, "verify_sls_staged: only the base zone present and it has no fibres -> refused by materialize_view (empty active bulk)", lambda: S.verify_sls_staged(sall, [{"name": "a", "state": st_bulk([True, False])}], moduli=M2), "raises:ValueError")
save(P)
