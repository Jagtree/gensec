"""Pass 12 — coverage closure of geometry/geometry.py: GenericSection refusals and branches, checked against the
stated condition; the external tendon's declared parent zone is checked against the zone it names; the triangle
mesher's fallback when the optional 'triangle' package is absent is reached by hiding the package."""
import sys, os, io, copy, contextlib, warnings, types
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import numpy as np, gs
from shapely.geometry import Polygon, box
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import q22_interval_composite as C22, q02_interval as Q
from gensec.geometry.geometry import GenericSection
from gensec.geometry.fiber import Tendon
P = "c20_geometry"
d22 = gs.load(C22.Y); s22 = d22["section"]
c1 = s22.bulk_material; c2 = s22.bulk_materials[0][1]
strand = gs.load(Q.Y % {"wic": "false"})["section"].tendons[0].material
R = box(0, 0, 300, 800); top = box(0, 600, 300, 800); mid = box(0, 300, 300, 600)
def G(**kw):
    a = dict(polygon=R, bulk_material=c1, rebars=[], mesh_size=50.0, mesh_method="grid"); a.update(kw); return GenericSection(**a)
case(P, "polygon of area 5e-9 mm2 refused", lambda: G(polygon=Polygon([(0, 0), (1e-4, 0), (0, 1e-4)]), mesh_size=1e-5), "raises:ValueError")
case(P, "unknown mesh_method refused", lambda: G(mesh_method="hex"), "raises:ValueError")
case(P, "zone given as (polygon, material) tuple -> name 'zone_1'", lambda: G(bulk_materials=[(top, c2)]).zone_names, ("eq", ["base", "zone_1"], 0))
case(P, "zone given as a 4-tuple refused", lambda: G(bulk_materials=[(top, c2, "t", 1)]), "raises:ValueError")
case(P, "zone name not a string refused", lambda: G(bulk_materials=[(top, c2, 5)]), "raises:ValueError")
case(P, "zone named 'base' refused", lambda: G(bulk_materials=[(top, c2, "base")]), "raises:ValueError")
case(P, "zone named by digits refused", lambda: G(bulk_materials=[(top, c2, "12")]), "raises:ValueError")
case(P, "two zones with the same name refused", lambda: G(bulk_materials=[(top, c2, "t"), (mid, c2, "t")]), "raises:ValueError")
gz = G(bulk_materials=[(top, c2, "top")])
case(P, "zone_index(True) refused", lambda: gz.zone_index(True), "raises:ValueError")
case(P, "zone_index of a float refused", lambda: gz.zone_index(1.5), "raises:ValueError")
case(P, "get_material_for_fiber of a topping fibre -> the topping material", lambda: gz.get_material_for_fiber(int(np.nonzero(gz.mat_indices == 1)[0][0])), lambda r: r is c2)
case(P, "compute_ideal_properties on a two-zone section -> NotImplementedError", lambda: G(bulk_materials=[(top, c2, "top"), (mid, c2, "mid")]).compute_ideal_properties(), "raises:NotImplementedError")
def ext_parent():
    t = Tendon(y=-100.0, Ap=500.0, material=strand, x=150.0, eps_pe=0.004, embedded=False, bonded=True, parent="top", name="E")
    g = G(bulk_materials=[(top, c2, "top")], tendons=[t])
    return int(g._resolve_tendon_parents()[0]) if hasattr(g, "_resolve_tendon_parents") else int(getattr(g, "staging_parent_tendon")[0])
case(P, "external tendon declaring parent 'top' -> staging parent zone 1", ext_parent, ("eq", 1, 0))
def tri_fallback():
    saved = sys.modules.get("triangle"); sys.modules["triangle"] = None
    try:
        g = G(mesh_method="triangle", mesh_size=100.0); return round(float(g.A_fibers.sum()), 3)
    finally:
        if saved is None: sys.modules.pop("triangle", None)
        else: sys.modules["triangle"] = saved
case(P, "[fault] triangle mesh with the 'triangle' package hidden -> ImportError naming the package (no fallback)", tri_fallback, "raises:ImportError")
case(P, "triangle mesh of a section with a hole: total area = outline - hole (slivers of zero area skipped)",
     lambda: round(float(G(polygon=Polygon([(0, 0), (300, 0), (300, 800), (0, 800)], [[(100, 100), (200, 100), (200, 700), (100, 700)]]), mesh_method="triangle", mesh_size=40.0).A_fibers.sum()), 3), ("eq", 240000.0 - 60000.0, 1e-3))
case(P, "embedded tendon in the topping declaring parent 'base' -> refused (declared parent contradicts the geometry)",
     lambda: G(bulk_materials=[(top, c2, "top")], tendons=[Tendon(y=700.0, Ap=500.0, material=strand, x=150.0, eps_pe=0.004, parent="base", name="T", embedded=True, bonded=True)])._resolve_tendon_parents(), "raises:ValueError")
def sliver():
    import triangle as tr
    o = tr.triangulate
    def t2(*a, **k):
        r = o(*a, **k); v = r["vertices"]; r = dict(r); r["triangles"] = np.vstack([r["triangles"], [[0, 0, 1]]]); return r
    tr.triangulate = t2
    try: return round(float(G(mesh_method="triangle", mesh_size=100.0).A_fibers.sum()), 3)
    finally: tr.triangulate = o
case(P, "[fault] triangle mesh with an injected degenerate triangle: skipped, total area unchanged (240000 mm2)", sliver, ("eq", 240000.0, 1e-3))
save(P)
