# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
# This file is part of GenSec.  AGPL-3.0-or-later.
# ---------------------------------------------------------------------------
"""Phase 44, L-9 (REVIEW_02 R-54, D3-bis (a)): fibres are clipped on the
zone polygons.

The integrated area of every zone equals the area of the region it owns
(its polygon minus the zones listed before it, within the outline) to
machine precision, on grid and triangle meshes, whatever the mesh size.
Until Phase 44 a fibre took the material of the zone containing its
centroid: a 10 mm topping on a 50 mm grid had no fibre at all.
"""
import importlib.util

import numpy as np
import pytest
from shapely.geometry import Polygon, box

from gensec.geometry.geometry import GenericSection
from gensec.io_yaml import load_yaml

_MATS = load_yaml("examples/example_input.yaml")["materials"]
CONC = _MATS["concrete_1"]

METHODS = ["grid"] + (["triangle"] if importlib.util.find_spec("triangle")
                      else [])


def _section(top, mesh, method, zones=None):
    outline = box(0, 0, 300, 800)
    zones = zones or [(box(0, 800 - top, 300, 800), CONC, "topping")]
    return GenericSection(outline, CONC, [], mesh_size=mesh,
                          mesh_method=method, bulk_materials=zones)


@pytest.mark.parametrize("method", METHODS)
@pytest.mark.parametrize("top, mesh", [(30, 50), (10, 50), (40, 100),
                                       (20, 100), (7.3, 25)])
def test_zone_area_is_the_polygon_area(top, mesh, method):
    s = _section(top, mesh, method)
    a_top = float(s.A_fibers[s.mat_indices == 1].sum())
    a_base = float(s.A_fibers[s.mat_indices == 0].sum())
    assert a_top == pytest.approx(300.0 * top, rel=1e-12)
    assert a_base == pytest.approx(300.0 * (800 - top), rel=1e-12)


@pytest.mark.parametrize("method", METHODS)
def test_zone_centroid_is_the_polygon_centroid(method):
    s = _section(10, 50, method)
    m = s.mat_indices == 1
    yg = float((s.A_fibers[m] * s.y_fibers[m]).sum() / s.A_fibers[m].sum())
    assert yg == pytest.approx(795.0, rel=1e-12)


def test_overlapping_zones_follow_the_precedence():
    # Zone 1 is listed first and wins where the two overlap.
    z1 = box(0, 700, 300, 800)
    z2 = box(0, 650, 300, 750)
    s = _section(0, 40, "grid", zones=[(z1, CONC, "a"), (z2, CONC, "b")])
    areas = [float(s.A_fibers[s.mat_indices == k].sum()) for k in (0, 1, 2)]
    assert areas == pytest.approx([300.0 * 650, 300.0 * 100, 300.0 * 50],
                                  rel=1e-12)


def test_a_section_without_zones_is_meshed_as_before():
    poly = Polygon([(0, 0), (300, 0), (300, 500), (0, 500)])
    s = GenericSection(poly, CONC, [], mesh_size=50.0, mesh_method="grid")
    assert s.n_fibers == 60 and np.all(s.mat_indices == 0)
