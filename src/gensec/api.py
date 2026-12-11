# ---------------------------------------------------------------------------
# GenSec — Copyright (c) 2026 Andrea Albero
#
# This file is part of GenSec.
#
# GenSec is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the
# Free Software Foundation, either version 3 of the License, or (at your
# option) any later version.
#
# GenSec is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Affero General Public
# License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with GenSec. If not, see <https://www.gnu.org/licenses/>.
# ---------------------------------------------------------------------------

"""
Public Python facade for GenSec.

All frontends (CLI, FastAPI server, pywebview desktop wrapper, notebooks)
call these functions.  Every function accepts YAML as a string or path and
returns Pydantic models that serialise cleanly to JSON.

The module deliberately knows nothing about HTTP, windowing, or rendering.
It orchestrates :mod:`gensec.io_yaml`, :mod:`gensec.solver`,
:mod:`gensec.solver.check`, and :mod:`gensec.output`.

Caching
-------
Heavy objects (parsed section, fiber solver, 3D resistance hull,
verification results) are memoised in-memory keyed on the SHA-256 hash
of the *normalised* YAML text.  Any meaningful change to the YAML
invalidates the cache automatically; whitespace, comments and key order
do not.  Cache size is bounded by ``SECTION_CACHE_SIZE`` (default 4).

Examples
--------
>>> from gensec.api import analyze
>>> result = analyze(yaml_path="examples/biaxial_column.yaml")
>>> result.verification[0].status in ("ok", "warn", "fail")
True
"""

from __future__ import annotations

import base64
import hashlib
import io
import math
import os
import tempfile
import time
from functools import lru_cache
from pathlib import Path
from typing import Any, Literal, Optional, Union
from gensec import __version__  # noqa: F401  (Phase 42 H-3: one resolution, in gensec/__init__)

import yaml as _yaml
from pydantic import BaseModel, Field

from gensec.materials.concrete import ModulusNotDeclared

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

SECTION_CACHE_SIZE: int = 4
"""Maximum number of distinct sections held in the in-memory cache.

Reduced from 32 to 4 to limit resident memory in the GUI server
context.  The N-slider reuses the cached session; holding dozens
of unrelated sessions simultaneously is unnecessary.
"""

#__version__ = "0.3.0"


# ---------------------------------------------------------------------------
# Pydantic response models
# ---------------------------------------------------------------------------

class MaterialInfo(BaseModel):
    """Derived properties of a material, for the GUI sidebar."""
    id: str
    kind: str
    cls: Optional[str] = None
    design_strength_MPa: Optional[float] = None
    modulus_MPa: Optional[float] = None
    eps_ultimate: Optional[float] = None


class RebarInfo(BaseModel):
    x: float
    y: float
    diameter: Optional[float] = None
    As_mm2: float
    material: str


class SectionInfo(BaseModel):
    B_mm: float
    H_mm: float
    bulk_material: str
    n_fibers_x: int
    n_fibers_y: int
    rebars: list[RebarInfo]


class DemandInfo(BaseModel):
    name: str
    N_kN: float
    Mx_kNm: float
    My_kNm: float


class CombinationInfo(BaseModel):
    name: str
    staged: bool
    resolved: DemandInfo
    stages: Optional[list[dict[str, Any]]] = None


class EnvelopeInfo(BaseModel):
    name: str
    members: list[dict[str, Any]]
    eta_max: Optional[float] = None


class VerificationRow(BaseModel):
    """One row of the verification table."""
    kind: Literal["demand", "combination", "envelope"]
    name: str
    N_kN: Optional[float] = None
    Mx_kNm: Optional[float] = None
    My_kNm: Optional[float] = None
    eta_3D: Optional[float] = None
    eta_2D: Optional[float] = None
    eta_path: Optional[float] = None
    eta_path_2D: Optional[float] = None
    #: Phase 46 E-2 (R-7): ``'origin'`` or ``'domain_centroid'``, where
    #: eta_norm_ray / eta_norm_beta and eta_2D measure from.
    eta_reference: Optional[str] = None
    eta_2D_reference: Optional[str] = None
    #: Phase 46 E-5 (R-35): the ratios the engine produces for the row
    #: (:data:`_ROW_ETAS` that apply to its kind); each one that is
    #: ``None`` has its reason in :attr:`eta_not_computable`.
    eta_norm: Optional[float] = None
    eta_norm_beta: Optional[float] = None
    eta_norm_ray: Optional[float] = None
    eta_governing: Optional[float] = None
    eta_max: Optional[float] = None
    eta_not_computable: dict[str, str] = Field(default_factory=dict)
    status: Literal["ok", "warn", "fail"]
    staged: bool = False


class DomainPayload(BaseModel):
    """Numeric domain data for interactive plotting in the frontend."""
    nm: list[tuple[float, float]] = Field(
        default_factory=list,
        description="Uniaxial N-Mx points  [(N_kN, M_kNm), ...]",
    )
    nm_y: list[tuple[float, float]] = Field(
        default_factory=list,
        description="Uniaxial N-My points (biaxial only)",
    )
    mxmy: dict[str, list[tuple[float, float]]] = Field(
        default_factory=dict,
        description="Mx-My contours keyed by N_kN label",
    )
    surface: dict[str, Any] = Field(
        default_factory=dict,
        description="3D hull payload: {'N_kN': [...], 'Mx_kNm': [...], "
                    "'My_kNm': [...]}",
    )
    mchi: list[dict[str, Any]] = Field(
        default_factory=list,
        description="[{'N_kN': N, 'points': [[chi_1_per_mm, M_kNm], ...]}]",
    )


class Meta(BaseModel):
    gensec_version: str = __version__
    elapsed_ms: float = 0.0
    cached: bool = False
    #: Phase 46 E-7: output.domain_resolution of the input, as used.
    domain_resolution: dict = Field(default_factory=dict)
    warnings: list[str] = Field(default_factory=list)


class AnalysisResult(BaseModel):
    """Full payload returned by :func:`analyze`."""
    materials: list[MaterialInfo]
    section: SectionInfo
    demands: list[DemandInfo]
    combinations: list[CombinationInfo]
    envelopes: list[EnvelopeInfo]
    verification: list[VerificationRow]
    domain: DomainPayload
    meta: Meta


class ContourResponse(BaseModel):
    N_kN: float
    points: list[tuple[float, float]]
    meta: Meta


class PointVerificationResponse(BaseModel):
    N_kN: float
    Mx_kNm: float
    My_kNm: float
    eta_3D: Optional[float] = None
    eta_2D: Optional[float] = None
    status: Literal["ok", "warn", "fail"]
    meta: Meta


PlotKindLit = Literal[
    "mxmy", "nm", "nm_y", "mchi", "surface", "polar", "section",
]


class PlotImageResponse(BaseModel):
    kind: str
    mime: Literal["image/png"]
    data_base64: str
    width_px: int
    height_px: int
    meta: Meta


class SectionPropertiesPayload(BaseModel):
    r"""Homogenized (ideal) section properties, JSON-safe.

    Mirrors :class:`gensec.properties.SectionProperties` field-for-field,
    but every quantity is ``Optional`` so non-finite values serialise as
    ``null`` rather than invalid JSON: the plastic moduli are
    :math:`\mathrm{NaN}` when ``compute_plastic=False``, and an elastic
    modulus :math:`W = I / c` is :math:`+\infty` when the extreme-fiber
    distance :math:`c` is zero.  See
    :class:`~gensec.properties.SectionProperties` for the full definition
    and units (mm-based) of each field.
    """
    # Homogenization
    E_ref: Optional[float] = None
    E_bulk: Optional[float] = None
    n_bulk: Optional[float] = None
    # Area and centroid
    area: Optional[float] = None
    Sx: Optional[float] = None
    Sy: Optional[float] = None
    xg: Optional[float] = None
    yg: Optional[float] = None
    # Second moments
    Ixx_o: Optional[float] = None
    Iyy_o: Optional[float] = None
    Ixy_o: Optional[float] = None
    Ix: Optional[float] = None
    Iy: Optional[float] = None
    Ixy: Optional[float] = None
    I_xi: Optional[float] = None
    I_eta: Optional[float] = None
    alpha: Optional[float] = None
    # Derived
    rho_x: Optional[float] = None
    rho_y: Optional[float] = None
    rho_xi: Optional[float] = None
    rho_eta: Optional[float] = None
    I_polar: Optional[float] = None
    is_convex: Optional[bool] = None
    # Extreme-fiber distances
    c_y_top: Optional[float] = None
    c_y_bot: Optional[float] = None
    c_x_left: Optional[float] = None
    c_x_right: Optional[float] = None
    c_xi_pos: Optional[float] = None
    c_xi_neg: Optional[float] = None
    c_eta_pos: Optional[float] = None
    c_eta_neg: Optional[float] = None
    # Elastic section moduli
    W_x_top: Optional[float] = None
    W_x_bot: Optional[float] = None
    W_y_left: Optional[float] = None
    W_y_right: Optional[float] = None
    W_xi_pos: Optional[float] = None
    W_xi_neg: Optional[float] = None
    W_eta_pos: Optional[float] = None
    W_eta_neg: Optional[float] = None
    # Plastic section moduli
    Z_x: Optional[float] = None
    Z_y: Optional[float] = None
    Z_xi: Optional[float] = None
    Z_eta: Optional[float] = None
    # Torsional constant (placeholder)
    I_t: Optional[float] = None


class InspectResult(BaseModel):
    """Payload returned by :func:`inspect`: parse + section properties only.

    No solver, no resistance domain, no verification.  ``properties`` is
    ``None`` when it could not be computed (e.g. multi-material bulk),
    in which case ``meta.warnings`` explains why.
    """
    materials: list[MaterialInfo]
    section: SectionInfo
    properties: Optional[SectionPropertiesPayload] = None
    meta: Meta


# ---------------------------------------------------------------------------
# Input normalisation & caching
# ---------------------------------------------------------------------------

def _load_yaml_text(
    yaml_text: Optional[str] = None,
    yaml_path: Optional[Union[str, Path]] = None,
) -> str:
    """Return YAML content as a string; exactly one input must be given."""
    if (yaml_text is None) == (yaml_path is None):
        raise ValueError(
            "Provide exactly one of 'yaml_text' or 'yaml_path'."
        )
    if yaml_path is not None:
        p = Path(yaml_path)
        if not p.is_file():
            raise FileNotFoundError(f"YAML file not found: {p}")
        return p.read_text(encoding="utf-8")
    return yaml_text  # type: ignore[return-value]


def _normalise_yaml(text: str) -> str:
    """Canonicalise YAML so equivalent inputs hash identically."""
    try:
        data = _yaml.safe_load(text) or {}
    except _yaml.YAMLError as exc:
        # R-31: a rejected input (HTTP 400), not a server error.
        raise ValueError(f"not valid YAML: {exc}") from exc
    return _yaml.safe_dump(data, sort_keys=True, default_flow_style=False)


def yaml_key(text: str) -> str:
    """SHA-256 hex digest of the *normalised* YAML text."""
    norm = _normalise_yaml(text)
    return hashlib.sha256(norm.encode("utf-8")).hexdigest()


def _load_normalised_yaml(normalised_yaml: str) -> dict:
    """Write normalised YAML to a temp file and run ``io_yaml.load_yaml``.

    ``load_yaml`` requires a filesystem path, so this wraps the temp-file
    dance once and is shared by both the full-session builder
    (:meth:`_Session.build`) and the lightweight :func:`inspect` parser.
    """
    from .io_yaml import load_yaml
    with tempfile.NamedTemporaryFile(
        mode="w", suffix=".yaml", delete=False, encoding="utf-8",
    ) as f:
        f.write(normalised_yaml)
        tmp = f.name
    try:
        return load_yaml(tmp)
    finally:
        try:
            os.unlink(tmp)
        except OSError:
            pass


@lru_cache(maxsize=SECTION_CACHE_SIZE)
def _get_session(key: str, normalised_yaml: str) -> "_Session":
    """Build or retrieve a cached :class:`_Session` for this YAML."""
    return _Session.build(normalised_yaml)


def _session_for(
    yaml_text: Optional[str], yaml_path: Optional[Union[str, Path]],
) -> tuple["_Session", bool]:
    """Resolve inputs -> (session, cached_flag).

    Used by every public entry point so caching is uniform.
    """
    text = _load_yaml_text(yaml_text, yaml_path)
    norm = _normalise_yaml(text)
    key = hashlib.sha256(norm.encode("utf-8")).hexdigest()
    hits_before = _get_session.cache_info().hits
    session = _get_session(key, norm)
    cached = _get_session.cache_info().hits > hits_before
    return session, cached


@lru_cache(maxsize=SECTION_CACHE_SIZE)
def _get_parsed(key: str, normalised_yaml: str) -> dict:
    """Cached lightweight parse for :func:`inspect` (no solver built)."""
    return _load_normalised_yaml(normalised_yaml)


def _parsed_for(
    yaml_text: Optional[str], yaml_path: Optional[Union[str, Path]],
) -> tuple[dict, bool]:
    """Resolve inputs -> (parsed_data, cached_flag) without building a solver.

    The cheap counterpart to :func:`_session_for`: it stops right after
    :func:`gensec.io_yaml.load_yaml`, so :func:`inspect` never pays for
    the fiber solver, the N-M diagram or the verification engine.
    """
    text = _load_yaml_text(yaml_text, yaml_path)
    norm = _normalise_yaml(text)
    key = hashlib.sha256(norm.encode("utf-8")).hexdigest()
    hits_before = _get_parsed.cache_info().hits
    data = _get_parsed(key, norm)
    cached = _get_parsed.cache_info().hits > hits_before
    return data, cached


# ---------------------------------------------------------------------------
# Session: holds parsed section, solver, precomputed domain, verification
# ---------------------------------------------------------------------------

class _Session:
    """Expensive, reusable per-YAML state.  Do not expose to frontends."""

    __slots__ = (
        "yaml_data", "section", "solver", "nmdiagram",
        "domain", "verification", "nm_3d",
    )

    def __init__(
        self, *, yaml_data, section, solver, nmdiagram,
        domain, verification,
    ):
        self.yaml_data    = yaml_data
        self.section      = section
        self.solver       = solver
        self.nmdiagram    = nmdiagram
        self.domain       = domain
        self.verification = verification

    # -- construction -------------------------------------------------------

    @classmethod
    def build(cls, normalised_yaml: str) -> "_Session":
        """Parse YAML, build section & solver, precompute full domain.

        Mirrors the pipeline in ``gensec.cli._run`` but keeps results in
        memory.  Heavy: runs once per unique YAML.
        """
        # Local imports keep this module lightweight at import time.
        from .solver import FiberSolver, NMDiagram
        from .solver.check import VerificationEngine

        data = _load_normalised_yaml(normalised_yaml)
        # Phase 42 S-3 (REVIEW_02 R-3): same stop as ``gensec run``.
        from .solver.verdict import refuse_unapplied_capacity_format
        refuse_unapplied_capacity_format(data["materials"].values())
        # Phase 42 S-8 (REVIEW_02 R-39) and S-9 (R-21): same stops.
        from .io_yaml import _refuse_implicit_or_passive_release
        _refuse_implicit_or_passive_release(
            data.get("combinations", []), data["section"])
        if data.get("construction_history"):
            from .solver.timeline import ConstructionTimeline
            from .solver.timeline_run import refuse_unbalanced_handover
            refuse_unbalanced_handover(data, ConstructionTimeline.from_block(
                data["construction_history"],
                losses_models=data.get("losses_models")))

        section      = data["section"]
        demands      = data["demands"]
        combinations = data.get("combinations", [])
        envelopes    = data.get("envelopes", [])
        opts         = data.get("output_options", {})
        # Phase 46 E-7 (ex C-2, R-49.4): the declared resolution, the
        # same the CLI reads; it was 400 points and 36 meridians here,
        # 50 and 36 in the CLI, written nowhere.
        resolution   = opts["domain_resolution"]
        n_points     = resolution["n_points"]

        solver    = FiberSolver(section)
        is_biaxial = section.is_biaxial      # Phase 45 G-1 (R-5)

        nm_gen    = NMDiagram(solver)

        nm_data   = nm_gen.generate(n_points=n_points)
        nm_data_y = nm_gen.generate(n_points=n_points, direction="y") if is_biaxial else None

        # AUD-E-1, measured in Phase 39: verifying a biaxial section
        # against the uniaxial N-Mx diagram reported a pure-My demand at
        # about 30 x the capacity as inside and verified, so no status
        # rule could fail it.  The session now verifies against the
        # domain the CLI verifies against: the 3-D surface when the
        # section's elements span both axes (Phase 45 G-1: one criterion
        # for plots and verdict, GenericSection.is_biaxial), the N-Mx
        # diagram otherwise.
        verify_biaxial = is_biaxial
        if verify_biaxial:
            domain_data = nm_gen.generate_biaxial(
                n_angles=resolution["n_angles"],
                n_points_per_angle=n_points)
        else:
            domain_data = nm_data

        # Phase-3 staged section-state evolution: same gate as the CLI
        # (``io_yaml.staged_ops_present``).  The manager mirrors the
        # engine's domain kind, so per-stage bundle domains are
        # commensurable with the single-domain path.  Without
        # ``section_ops`` anywhere, ``staged_mgr`` stays ``None`` and
        # the construction is byte-identical to the legacy
        # capacity-frozen session.
        from .io_yaml import staged_ops_present
        staged_mgr = None
        if staged_ops_present(combinations):
            from .solver.section_state import StagedDomainManager
            staged_mgr = StagedDomainManager(
                section, biaxial=verify_biaxial,
                gen_kwargs=({"n_angles": resolution["n_angles"],
                             "n_points_per_angle": n_points}
                            if verify_biaxial else {"n_points": n_points}))

        engine = VerificationEngine(
            domain_data, nm_gen, opts,
            n_points=n_points,
            staged_manager=staged_mgr,
        )
        
        demand_db = {d["name"]: d for d in demands}

        demand_results = engine.check_demands(demands) if demands else []

        # Phase-8 Task-2: construction-timeline driver (same opt-in
        # gate as the CLI). Anchored combinations are verified per
        # point and dropped from the legacy loop; without a
        # construction_history the call is inert (returns None). An
        # 'at' anchor with no timeline raises inside the driver.
        from .solver.timeline_run import run_timeline
        timeline_results: dict = {}
        # Phase 46 E-8 (W-3): on the domain the demands are verified on,
        # as the CLI does; it was the flat N-Mx diagram (My ignored).
        _tl = run_timeline(data, n_points=n_points, biaxial=verify_biaxial,
                           n_angles=resolution.get("n_angles"))
        if _tl is not None:
            timeline_results = _tl["anchored"]
            _anchored = set(timeline_results)
            combinations = [c for c in combinations
                            if c.get("name") not in _anchored]

        combination_results: list[dict] = []
        combination_db: dict[str, dict] = {}
        for combo in combinations:
            try:
                cr = engine.check_combination(combo, demand_db)
                combination_results.append(cr)
                combination_db[combo["name"]] = cr
            except KeyError as exc:
                # Phase 39: never skipped.  The loader refuses an
                # unresolved reference first; reaching this is a defect.
                raise ValueError(
                    f"combination {combo['name']!r}: {exc}") from exc

        envelope_results: list[dict] = []
        for env in envelopes:
            try:
                envelope_results.append(
                    engine.check_envelope(env, demand_db, combination_db))
            except KeyError as exc:
                raise ValueError(
                    f"envelope {env['name']!r}: {exc}") from exc

        return cls(
            yaml_data=data,
            section=section,
            solver=solver,
            nmdiagram=nm_gen,
            domain=dict(
                nm_data=nm_data,
                nm_data_y=nm_data_y,
                nm_3d=None,
                is_biaxial=is_biaxial,
            ),
            verification=dict(
                demands=demand_results,
                combinations=combination_results,
                envelopes=envelope_results,
                timeline=timeline_results,
                engine=engine,
            ),
        )

    # -- lazy 3D surface ----------------------------------------------------

    def get_nm_3d(self, n_angles: int = 36, n_points_per_angle: int = 80):
        """Lazy: compute the 3D resistance surface the first time it's asked.

        Method of :class:`_Session` (it mutates ``self.domain``).  Returns
        ``None`` for uniaxial sections, where no 3D hull is defined.
        """
        if self.domain.get("nm_3d") is None and self.domain.get("is_biaxial"):
            self.domain["nm_3d"] = self.nmdiagram.generate_biaxial(
                n_angles=n_angles,
                n_points_per_angle=n_points_per_angle,
            )
        return self.domain.get("nm_3d")


def clear_cache() -> None:
    """Evict every cached session.  Call after shutdown or in tests."""
    _get_session.cache_clear()
    _get_parsed.cache_clear()


# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

def inspect(
    yaml_text: Optional[str] = None,
    yaml_path: Optional[Union[str, Path]] = None,
    compute_plastic: bool = True,
) -> InspectResult:
    r"""Parse YAML and compute homogenized section properties only.

    The cheap counterpart to :func:`analyze`: it builds the section and
    its ideal (homogenized) properties but runs **no** fiber solver,
    **no** resistance domain and **no** verification.  Intended for the
    GUI's section-properties panel, refreshed live while the user edits
    the geometry.  Typically well under 200 ms.

    Parameters
    ----------
    yaml_text : str, optional
        Raw YAML content.
    yaml_path : str or Path, optional
        Path to a YAML file on disk.  Provide exactly one of
        ``yaml_text`` / ``yaml_path`` (same contract as :func:`analyze`).
    compute_plastic : bool, default True
        Also compute the plastic section moduli
        :math:`Z_x, Z_y, Z_\xi, Z_\eta`.  Set ``False`` to skip the
        plastic neutral-axis bisection when only elastic properties are
        needed.

    Returns
    -------
    InspectResult
        Materials, section summary and homogenized properties.  If the
        section uses more than one bulk material, ``properties`` is
        ``None`` and the reason is reported in ``meta.warnings`` rather
        than raising.

    Examples
    --------
    >>> from gensec.api import inspect
    >>> res = inspect(yaml_path="examples/rect_column.yaml")
    >>> res.properties.area  # doctest: +SKIP
    160000.0
    """
    t0 = time.perf_counter()
    data, cached = _parsed_for(yaml_text, yaml_path)
    section = data["section"]

    warnings: list[str] = []
    properties: Optional[SectionPropertiesPayload] = None
    try:
        props = section.compute_ideal_properties(
            compute_plastic=compute_plastic
        )
        properties = _section_properties_payload(props)
    except NotImplementedError as exc:
        warnings.append(str(exc))
    except ModulusNotDeclared as exc:
        # R-59: homogenised properties need every modulus; a material
        # without one leaves them undefined, which is a warning on the
        # inspection, not an HTTP 500.
        warnings.append(f"ideal properties not computed: {exc}")

    return InspectResult(
        materials=[_material_info(mid, m)
                   for mid, m in data["materials"].items()],
        section=_section_info(section),
        properties=properties,
        meta=Meta(
            elapsed_ms=(time.perf_counter() - t0) * 1000.0,
            cached=cached,
            warnings=warnings,
        ),
    )


def analyze(
    yaml_text: Optional[str] = None,
    yaml_path: Optional[Union[str, Path]] = None,
) -> AnalysisResult:
    """Run the full GenSec analysis from YAML and return a structured payload.

    Parameters
    ----------
    yaml_text : str, optional
        Raw YAML content.
    yaml_path : str or Path, optional
        Path to a YAML file on disk.

    Returns
    -------
    AnalysisResult
        All JSON-serialisable.  Cached transparently by YAML hash.
    """
    t0 = time.perf_counter()
    session, cached = _session_for(yaml_text, yaml_path)
    result = _build_analysis_result(session)
    result.meta = Meta(
        elapsed_ms=(time.perf_counter() - t0) * 1000.0,
        cached=cached,
        domain_resolution=dict(
            session.yaml_data["output_options"]["domain_resolution"]),
    )
    return result


def contour_at_N(
    N_kN: float,
    yaml_text: Optional[str] = None,
    yaml_path: Optional[Union[str, Path]] = None,
    n_angles: int = 72,
    n_points_per_angle: int = 200,
) -> ContourResponse:
    """Return a single Mx-My interaction contour at a fixed axial force.

    Fast path used by the N-slider in the GUI.  When the 3D
    resistance surface has been computed (biaxial sections), the
    contour is obtained by **slicing the cached hull** (~1 ms)
    instead of re-running the full vectorised Newton solve
    (~200 ms).  Falls back to :meth:`NMDiagram.generate_mx_my`
    when no 3D surface is available.

    Parameters
    ----------
    N_kN : float
        Axial force [kN].  Sign: negative = compression.
    n_angles : int, default 72
    n_points_per_angle : int, default 200
        Kept for API compatibility; only used in the fallback path.
    """
    from .solver.capacity import NMDiagram

    t0 = time.perf_counter()
    session, cached = _session_for(yaml_text, yaml_path)

    # ---- Fast path: slice the pre-computed 3D hull ----
    nm_3d = session.get_nm_3d()
    if nm_3d is not None:
        sliced = NMDiagram.slice_mx_my_at_N(
            nm_3d, float(N_kN), n_angles=n_angles,
        )
        if sliced is not None:
            mx = _as_list(sliced.get("Mx_kNm", []))
            my = _as_list(sliced.get("My_kNm", []))
            return ContourResponse(
                N_kN=float(N_kN),
                points=list(zip(mx, my)),
                meta=Meta(
                    elapsed_ms=(time.perf_counter() - t0) * 1000.0,
                    cached=cached,
                ),
            )

    # ---- Fallback: full vectorised Newton solve ----
    mx_my = session.nmdiagram.generate_mx_my(
        N_fixed=float(N_kN) * 1e3,
        n_angles=n_angles,
        n_points_per_angle=n_points_per_angle,
    )
    mx = _as_list(mx_my.get("Mx_kNm", []))
    my = _as_list(mx_my.get("My_kNm", []))
    points = list(zip(mx, my))

    return ContourResponse(
        N_kN=float(N_kN),
        points=points,
        meta=Meta(
            elapsed_ms=(time.perf_counter() - t0) * 1000.0,
            cached=cached,
        ),
    )


def verify_point(
    N_kN: float,
    Mx_kNm: float,
    My_kNm: float,
    yaml_text: Optional[str] = None,
    yaml_path: Optional[Union[str, Path]] = None,
) -> PointVerificationResponse:
    """Verify an ad-hoc demand against the cached resistance domain."""
    t0 = time.perf_counter()
    session, cached = _session_for(yaml_text, yaml_path)

    # Reuse the same engine the Session built.  VerificationEngine
    # expects demands in N / N*mm with the CLI's dict shape.
    demand = {
        "name": "probe",
        "N":  float(N_kN)  * 1e3,
        "Mx": float(Mx_kNm) * 1e6,
        "My": float(My_kNm) * 1e6,
    }
    engine = session.verification["engine"]
    rows = engine.check_demands([demand])
    row = rows[0] if rows else {}

    status = _status_from_row(row)

    return PointVerificationResponse(
        N_kN=float(N_kN),
        Mx_kNm=float(Mx_kNm),
        My_kNm=float(My_kNm),
        eta_2D=row.get("eta_2D"),
        status=status,
        meta=Meta(
            elapsed_ms=(time.perf_counter() - t0) * 1000.0,
            cached=cached,
        ),
    )


def render_plot(
    kind: PlotKindLit,
    yaml_text: Optional[str] = None,
    yaml_path: Optional[Union[str, Path]] = None,
    width_px: int = 1200,
    height_px: int = 800,
    dpi: int = 150,
    **kwargs: Any,
) -> PlotImageResponse:
    """Render a matplotlib plot as a base64-encoded PNG.

    Reuses the functions in :mod:`gensec.output` so images here are
    identical to CLI output.

    Parameters
    ----------
    kind : {'mxmy', 'nm', 'nm_y', 'mchi', 'surface', 'polar', 'section'}
    width_px, height_px, dpi : raster controls.
    **kwargs : forwarded to the underlying plotter
        (e.g. ``N_kN=-2000`` for 'mxmy' / 'polar' / 'mchi').
    """
    # Matplotlib Agg backend — no display needed.
    import matplotlib
    matplotlib.use("Agg", force=False)
    import matplotlib.pyplot as plt

    from .output import (
        plot_nm_diagram, plot_mx_my_diagram, plot_moment_curvature,
        plot_3d_surface, plot_polar_ductility, plot_polar_ductility_refactored, plot_section,
    )

    t0 = time.perf_counter()
    session, cached = _session_for(yaml_text, yaml_path)
    dom = session.domain
    nm_gen = session.nmdiagram

    fig = None
    try:
        if kind == "nm":
            fig = plot_nm_diagram(dom["nm_data"])
        elif kind == "nm_y":
            if dom["nm_data_y"] is None:
                raise ValueError("N-My plot requires a biaxial section.")
            fig = plot_nm_diagram(
                dom["nm_data_y"], title="N-My Interaction Diagram")
        elif kind == "surface":
            if dom["nm_3d"] is None:
                raise ValueError("3D surface requires a biaxial section.")
            fig = plot_3d_surface(
                dom["nm_3d"],
                demands=session.yaml_data.get("demands", []),
            )
        elif kind == "section":
            fig = plot_section(session.section, title="Section geometry")
        elif kind == "mxmy":
            N_kN = float(kwargs.get("N_kN", 0.0))
            data = nm_gen.generate_mx_my(
                N_fixed=N_kN * 1e3,
                n_angles=int(kwargs.get("n_angles", 144)),
                n_points_per_angle=int(kwargs.get("n_points_per_angle",
                                                  200)),
            )
            fig = plot_mx_my_diagram(data)
        elif kind == "mchi":
            N_kN = float(kwargs.get("N_kN", 0.0))
            direction = kwargs.get("direction", "x")
            data = nm_gen.generate_moment_curvature(
                N_fixed=N_kN * 1e3,
                n_chi=int(kwargs.get("n_chi", 400)),
                direction=direction,
            )
            fig = plot_moment_curvature(data)
        elif kind == "polar":
            if not dom["is_biaxial"]:
                raise ValueError("Polar plot requires a biaxial section.")
            N_kN = float(kwargs.get("N_kN", 0.0))
            fig = plot_polar_ductility_refactored(
                nm_gen,
                N_fixed=N_kN * 1e3,
                n_angles=int(kwargs.get("n_angles", 144)),
                n_points=int(kwargs.get("n_points", 400)),
            )
        else:
            raise ValueError(f"Unknown plot kind: {kind}")

        fig.set_size_inches(width_px / dpi, height_px / dpi)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
        buf.seek(0)
        data_b64 = base64.b64encode(buf.read()).decode("ascii")

    finally:
        if fig is not None:
            plt.close(fig)

    return PlotImageResponse(
        kind=kind,
        mime="image/png",
        data_base64=data_b64,
        width_px=width_px,
        height_px=height_px,
        meta=Meta(
            elapsed_ms=(time.perf_counter() - t0) * 1000.0,
            cached=cached,
        ),
    )


# ---------------------------------------------------------------------------
# Private helpers: payload assembly
# ---------------------------------------------------------------------------

#: The η values a verification row may carry, any of which can govern.
_ROW_ETAS = ("eta_norm", "eta_norm_beta", "eta_norm_ray", "eta_2D",
             "eta_governing", "eta_max")


#: The ratios of :data:`_ROW_ETAS` a row of each kind can carry.
_KIND_ETAS = {
    "demand": ("eta_norm", "eta_norm_beta", "eta_norm_ray", "eta_2D"),
    "combination": ("eta_norm", "eta_norm_beta", "eta_norm_ray", "eta_2D",
                    "eta_governing"),
    "envelope": ("eta_max",),
}


def _row_etas(row: dict, kind: str) -> dict:
    r"""
    The ratio fields of a :class:`VerificationRow` (Phase 46 E-5,
    REVIEW_02 R-35): every ratio of :data:`_KIND_ETAS` for *kind*, its
    value or ``None``; a ``None`` always with its reason in
    ``eta_not_computable`` -- the engine's ``<key>_not_computable``, or
    why the engine did not produce it.
    """
    out, why = {}, {}
    staged = "stages" in row
    for k in _KIND_ETAS[kind]:
        v = row.get(k)
        out[k] = v
        if v is not None:
            continue
        if row.get(f"{k}_not_computable"):
            why[k] = row[f"{k}_not_computable"]
        elif staged and k != "eta_governing":
            why[k] = "staged combination: the value is per stage"
        elif k in row:
            why[k] = "not computable"
        else:
            why[k] = "not enabled in the output block"
    for k in _ROW_ETAS:
        if k not in _KIND_ETAS[kind]:
            why[k] = f"not defined for a {kind} row"
    out["eta_not_computable"] = why
    return out


def _status_from_row(row: dict) -> Literal["ok", "warn", "fail"]:
    r"""
    Traffic-light status of one verification row (AUD-E-1).

    The verdict is the engine's own: ``fail`` unless the row states
    ``verified is True`` **and** does not state ``inside is False``.  A
    row that states no verdict fails -- "not computed" counts as "not
    verified" (D0-4).  Only a verified row is graded, ``warn`` when its
    governing η reaches 0.85.

    Until Phase 39 the status was read from ``eta_3D``, a metric the
    engine stopped producing in v0.3, falling back to ``eta_2D``; with
    both absent the light was ``ok``, so a demand at 2.9 x N_Rd and one
    at 30 x M_Rd were reported as passing.

    Parameters
    ----------
    row : dict
        A demand, combination or envelope result of
        :class:`~gensec.solver.check.VerificationEngine`.

    Returns
    -------
    str
    """
    if row.get("verified") is not True or row.get("inside") is False:
        return "fail"
    etas = [float(row[k]) for k in _ROW_ETAS
            if isinstance(row.get(k), (int, float))]
    if etas and max(etas) >= 0.85:
        return "warn"
    return "ok"


def _as_list(arr) -> list[float]:
    """NumPy array or list -> list[float]."""
    if arr is None:
        return []
    if hasattr(arr, "tolist"):
        return [float(x) for x in arr.tolist()]
    return [float(x) for x in arr]


def _material_info(mid: str, mat) -> MaterialInfo:
    """Extract display props from a Concrete/Steel/Tabulated instance."""
    info = MaterialInfo(id=mid, kind=type(mat).__name__.lower())

    # Concrete-ish: fcd, Ec, eps_cu2, optional EC2 class.
    if hasattr(mat, "fcd") and mat.fcd is not None:
        info.design_strength_MPa = float(mat.fcd)
    elif hasattr(mat, "fck") and mat.fck is not None:
        info.design_strength_MPa = float(mat.fck)
    if hasattr(mat, "Ec") and mat.Ec is not None and info.modulus_MPa is None:
        info.modulus_MPa = float(mat.Ec)
    if hasattr(mat, "eps_cu2") and mat.eps_cu2 is not None:
        info.eps_ultimate = float(mat.eps_cu2)
    if hasattr(mat, "ec2") and getattr(mat, "ec2", None) is not None:
        info.cls = getattr(mat.ec2, "name", None)

    # Steel-ish: fyd, Es, eps_su.
    if hasattr(mat, "fyd") and mat.fyd is not None:
        info.design_strength_MPa = float(mat.fyd)
    if hasattr(mat, "Es") and mat.Es is not None:
        info.modulus_MPa = float(mat.Es)
    if hasattr(mat, "eps_su") and mat.eps_su is not None:
        info.eps_ultimate = float(mat.eps_su)

    return info


def _section_info(section) -> SectionInfo:
    """Works for both RectSection and GenericSection (both expose B/H)."""
    B = float(section.B)
    H = float(section.H)
    rebars = []
    for r in getattr(section, "rebars", []) or []:
        x = float(r.x) if getattr(r, "x", None) is not None else B / 2.0
        rebars.append(RebarInfo(
            x=x,
            y=float(r.y),
            diameter=(float(r.diameter)
                      if getattr(r, "diameter", 0) else None),
            As_mm2=float(r.As),
            material=type(r.material).__name__.lower(),
        ))
    return SectionInfo(
        B_mm=B, H_mm=H,
        bulk_material=type(section.bulk_material).__name__.lower(),
        n_fibers_x=int(section.n_fibers_x),
        n_fibers_y=int(section.n_fibers_y),
        rebars=rebars,
    )


def _finite_or_none(value):
    """Float -> float if finite, else None; bools and others pass through.

    Used to keep :class:`SectionPropertiesPayload` strictly JSON-valid:
    ``NaN`` (skipped plastic moduli) and ``inf`` (zero extreme-fiber
    distance) become ``null``.
    """
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return float(value) if math.isfinite(value) else None
    return value


def _section_properties_payload(props) -> SectionPropertiesPayload:
    """Map a :class:`~gensec.properties.SectionProperties` dataclass to the
    public payload, sanitising non-finite floats to ``None``.

    Dataclass fields absent from the payload schema are dropped silently,
    so :class:`~gensec.properties.SectionProperties` may grow without
    breaking serialisation.
    """
    from dataclasses import asdict
    raw = asdict(props)
    known = SectionPropertiesPayload.model_fields
    clean = {k: _finite_or_none(v) for k, v in raw.items() if k in known}
    return SectionPropertiesPayload(**clean)


def _domain_payload(dom: dict) -> DomainPayload:
    """Serialise the numeric domain into the public shape."""
    nm = dom["nm_data"]
    nm_points = list(zip(_as_list(nm.get("N_kN")),
                         _as_list(nm.get("M_kNm"))))

    nm_y_points: list[tuple[float, float]] = []
    if dom.get("nm_data_y") is not None:
        nmy = dom["nm_data_y"]
        nm_y_points = list(zip(_as_list(nmy.get("N_kN")),
                               _as_list(nmy.get("M_kNm"))))

    surface: dict[str, Any] = {}
    if dom.get("nm_3d") is not None:
        s = dom["nm_3d"]
        # Units of the returned arrays are whatever generate_biaxial
        # emits; the CLI treats "_kN" / "_kNm" suffixes as already
        # converted, plain keys as SI.  We expose both when present.
        for out_key, candidates in (
            ("N_kN",  ("N_kN",  "N")),
            ("Mx_kNm", ("Mx_kNm", "Mx")),
            ("My_kNm", ("My_kNm", "My")),
        ):
            for c in candidates:
                if c in s:
                    vals = _as_list(s[c])
                    # If coming from raw SI, convert.
                    if c in ("N",):
                        vals = [v / 1e3 for v in vals]
                    elif c in ("Mx", "My"):
                        vals = [v / 1e6 for v in vals]
                    surface[out_key] = vals
                    break

    return DomainPayload(
        nm=nm_points, nm_y=nm_y_points,
        mxmy={}, surface=surface, mchi=[],
    )


def _build_analysis_result(session: "_Session") -> AnalysisResult:
    """Convert a built Session into the public payload.  Pure data shuffling."""
    raw = session.yaml_data
    ver = session.verification

    materials_info = [_material_info(mid, m)
                      for mid, m in raw["materials"].items()]
    section_info = _section_info(session.section)

    demands_info = [
        DemandInfo(name=d["name"],
                   N_kN=d["N"] / 1e3,
                   Mx_kNm=d["Mx"] / 1e6,
                   My_kNm=d["My"] / 1e6)
        for d in raw.get("demands", [])
    ]

    combinations_info: list[CombinationInfo] = []
    for cr in ver["combinations"]:
        res = cr.get("resultant", {}) or {}
        combinations_info.append(CombinationInfo(
            name=cr["name"],
            staged=("stages" in cr),
            resolved=DemandInfo(
                name=cr["name"],
                N_kN=float(res.get("N_kN", 0.0)),
                Mx_kNm=float(res.get("Mx_kNm", 0.0)),
                My_kNm=float(res.get("My_kNm", 0.0)),
            ),
            stages=cr.get("stages"),
        ))

    envelopes_info = [
        EnvelopeInfo(name=er["name"],
                     members=er.get("members", []),
                     eta_max=er.get("eta_max"))
        for er in ver["envelopes"]
    ]

    rows: list[VerificationRow] = []
    # AUD-E-1: the status is the engine's verdict (verified, inside),
    # never an η the engine may not have computed.  The ``eta_3D``
    # field of the schema is no longer read from the engine rows, which
    # do not carry it; for envelopes it still transports eta_max, as
    # the GUI expects (output/schema work is Phase 3 of the roadmap).
    for r in ver["demands"]:
        rows.append(VerificationRow(
            kind="demand", name=r["name"],
            N_kN=r.get("N_kN"), Mx_kNm=r.get("Mx_kNm"),
            My_kNm=r.get("My_kNm"),
            eta_reference=r.get("eta_reference"),
            eta_2D_reference=r.get("eta_2D_reference"),
            status=_status_from_row(r),
            **_row_etas(r, "demand"),
        ))
    for cr in ver["combinations"]:
        res = cr.get("resultant", {}) or {}
        rows.append(VerificationRow(
            kind="combination", name=cr["name"],
            N_kN=res.get("N_kN"), Mx_kNm=res.get("Mx_kNm"),
            My_kNm=res.get("My_kNm"),
            eta_path=cr.get("eta_path"),
            eta_path_2D=cr.get("eta_path_2D"),
            eta_reference=cr.get("eta_reference"),
            eta_2D_reference=cr.get("eta_2D_reference"),
            status=_status_from_row(cr),
            staged=("stages" in cr),
            **_row_etas(cr, "combination"),
        ))
    for er in ver["envelopes"]:
        members = er.get("members", []) or []
        # Phase 46 E-6: the engine's own verdict (all_verified of the
        # members), not a second conjunction written here.
        verdict = {"verified": er.get("verified") is True,
                   "inside": all(m.get("inside") is not False
                                 for m in members),
                   "eta_max": er.get("eta_max")}
        rows.append(VerificationRow(
            kind="envelope", name=er["name"],
            eta_3D=er.get("eta_max"),
            status=_status_from_row(verdict),
            **_row_etas(er, "envelope"),
        ))

    return AnalysisResult(
        materials=materials_info,
        section=section_info,
        demands=demands_info,
        combinations=combinations_info,
        envelopes=envelopes_info,
        verification=rows,
        domain=_domain_payload(session.domain),
        meta=Meta(),  # overwritten in analyze()
    )