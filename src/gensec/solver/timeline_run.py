# SPDX-License-Identifier: AGPL-3.0-or-later
# GenSec — reinforced/prestressed concrete sectional analysis.
# Copyright (C) 2026  Andrea (GenSec project).
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.  See <https://www.gnu.org/licenses/>.
r"""
Construction-timeline run driver (Phase 8, Task 2 — orchestration layer).

This is the thin orchestration layer that binds the timeline compiler
(:mod:`gensec.solver.timeline`, Layer 2) to the verification engine
(:mod:`gensec.solver.check`, Layer 3).  It lives *above* both — it may
import :class:`~gensec.solver.check.VerificationEngine` and
:class:`~gensec.solver.integrator.NMDiagram`, which the timeline module
deliberately does not — so the layering of ``10_0`` §2 is preserved
(the compiler never sees a domain; the driver assembles both).

Contract (single opt-in gate, mirroring
:func:`gensec.solver.io_yaml.staged_ops_present`):

* ``construction_history`` **absent** (``None``) → :func:`run_timeline`
  returns ``None`` and the caller falls through to the legacy
  per-combination path unchanged (byte-identical to the pre-Task-2 run).
* ``construction_history`` **present** → a single
  :class:`~gensec.solver.timeline.ConstructionTimeline` is built and
  resolved **once**; every combination that carries an ``at`` anchor is
  compiled against it and verified per anchor point; the governing point
  is the transparent maximum (decision C2).  Combinations without ``at``
  are returned in ``legacy`` for the caller to run the ordinary way.
"""

from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np

from .check import VerificationEngine
from .verdict import all_verified, issue_verdict
from .capacity import NMDiagram
from .integrator import FiberSolver
from .section_state import StagedDomainManager
from .timeline import ConstructionTimeline, governing_point
from .sls import verify_sls_staged


def _document_gamma_P_provider(data):
    r"""
    The ``gamma_P`` keyword provider of the document's declared code.

    ``None`` when the code's ``gamma_P_values`` slot is empty or no code
    is declared: the keyword is then refused and a number is required
    (R-42).  One home, so the CLI and the API get the same answer.
    """
    from ..materials.codes import known_codes, resolve_code
    code = data.get("code")
    if code is None or str(code) not in known_codes():
        return None
    values = resolve_code(model_code=code).gamma_P_values
    return None if values is None else values.__getitem__


def _demand_db(demands) -> Dict[str, dict]:
    r"""Build the SI demand database ``{name: {N, Mx, My}}``."""
    return {d["name"]: {"N": d.get("N", 0.0), "Mx": d.get("Mx", 0.0),
                        "My": d.get("My", 0.0)} for d in demands}


def timeline_active(data: dict) -> bool:
    r"""
    Whether a model carries a construction timeline (the opt-in gate).

    Parameters
    ----------
    data : dict
        The parsed model (:func:`gensec.solver.io_yaml.load_yaml` output).

    Returns
    -------
    bool
        ``True`` iff ``data['construction_history']`` is a non-empty list.
    """
    return bool(data.get("construction_history"))


def _declared_n_angles(data, n_angles):
    r"""The meridians of a biaxial domain: *n_angles* when given, else
    ``output.domain_resolution.n_angles`` of the document (Phase 46
    E-7), refused when neither says it."""
    if n_angles is not None:
        return int(n_angles)
    dr = (data.get("output_options") or {}).get("domain_resolution") or {}
    if "n_angles" not in dr:
        raise ValueError(
            "the section is biaxial and the number of meridians of its "
            "3-D domain is not declared: output.domain_resolution."
            "n_angles (or the n_angles argument).")
    return int(dr["n_angles"])


def run_timeline(data: dict, *, n_points: int = 40,
                 biaxial: Optional[bool] = None,
                 gamma_P_provider=None,
                 n_angles: Optional[int] = None) -> Optional[dict]:
    r"""
    Resolve the construction timeline and verify all anchored combinations.

    Parameters
    ----------
    data : dict
        Parsed model with ``section``, ``demands``, ``combinations`` and
        (optionally) ``construction_history``.
    n_points : int, optional
        Domain resolution (mirrors the CLI ``--n-points``); the staged
        manager and the main domain are built at this resolution so the
        per-stage metrics are commensurable.
    biaxial : bool or None, optional
        Force biaxial (3-D hull) domains.  ``None`` auto-detects from the
        section mesh, matching the CLI.
    gamma_P_provider : callable or None, optional
        ``provider(kind) -> float`` supplying the favourable /
        unfavourable :math:`\gamma_P` per the active normative.
        ``None`` (Phase 43, R-42): the document's declared code's
        ``gamma_P_values`` slot; a keyword under a code without one is
        refused.
    n_angles : int or None, optional
        Meridians of a biaxial domain.  ``None``: the document's
        ``output.domain_resolution.n_angles`` (Phase 46 E-7; it was a
        fixed 36).

    Returns
    -------
    dict or None
        ``None`` if no timeline is present (caller uses the legacy path).
        Otherwise a mapping with:

        ``resolution``
            the :class:`~gensec.solver.timeline.TimelineResolution`
            (frozen datums, pre/post classification);
        ``anchored``
            ``{combination_name: governing_point(...)}`` for every
            ``at``-anchored combination — each value carries
            ``governing_point``, ``eta_governing``, ``verified`` and the
            full ``per_point`` breakdown;
        ``legacy``
            the list of combinations **without** ``at`` (the caller runs
            these through the ordinary per-combination path).
    """
    if not timeline_active(data):
        # Fail loud: an ``at`` anchor with no timeline to anchor against is
        # a modelling error, not a silently-ignored key.  (Without this
        # guard the combination would fall through to the legacy path and
        # its ``at`` would be dropped — exactly the kind of quiet
        # mismodel the project forbids.)
        orphan = [c.get("name") for c in data.get("combinations", [])
                  if c.get("at") is not None]
        if orphan:
            raise ValueError(
                f"combination(s) {orphan} declare an 'at' anchor but the "
                f"model has no 'construction_history' to anchor against. "
                f"Add a construction_history, or remove the anchor."
            )
        return None

    section = data["section"]
    demands = data["demands"]
    combinations = data.get("combinations", [])
    ddb = _demand_db(demands)
    if gamma_P_provider is None:
        gamma_P_provider = _document_gamma_P_provider(data)

    tl = ConstructionTimeline.from_block(
        data["construction_history"],
        losses_models=data.get("losses_models"),
        zone_rheology=data.get("zone_rheology"))
    resolution = tl.resolve(section, ddb)

    if biaxial is None:
        biaxial = section.is_biaxial      # Phase 45 G-1 (R-5)

    solver_diagram = NMDiagram(FiberSolver(section))
    if biaxial:
        n_angles = _declared_n_angles(data, n_angles)
        domain = solver_diagram.generate_biaxial(
            n_angles=n_angles, n_points_per_angle=n_points)
        gen_kwargs = {"n_angles": n_angles, "n_points_per_angle": n_points}
    else:
        domain = solver_diagram.generate(n_points=n_points)
        gen_kwargs = {"n_points": n_points}

    mgr = StagedDomainManager(section, biaxial=biaxial, gen_kwargs=gen_kwargs)
    engine = VerificationEngine(domain, solver_diagram, {}, n_points=n_points,
                                staged_manager=mgr)

    # D5a (R-32): the jacking order of a multi-tendon event is stated.
    for ev in tl.events:
        names = ev.payload.get("tendons") if ev.kind == "stress" else None
        if isinstance(names, list) and len(names) > 1:
            print(f"  construction_history[{ev.index}]: tendons {names} "
                  f"jacked in the listed order (sequence: listed)")

    anchored: Dict[str, dict] = {}
    legacy: List[dict] = []
    for combo in combinations:
        if combo.get("at") is None:
            legacy.append(combo)
            continue
        compiled = tl.compile_combination(
            combo, resolution, section, ddb,
            gamma_P_provider=gamma_P_provider)
        per_point = {}
        for point, stages, _inactive in compiled:
            synthetic = {"name": f"{combo['name']}@{point}",
                         "stages": stages}
            per_point[point] = engine.check_combination(synthetic, ddb)
        anchored[combo["name"]] = governing_point(per_point)

    return {"resolution": resolution, "anchored": anchored,
            "legacy": legacy}


def _sls_stage_items(combo, tl, resolution, section, ddb,
                     gamma_P_provider):
    r"""
    The ``(point name, stages)`` pairs one combination is verified over.

    Three shapes reach here, and they are the three a combination can
    have.  An anchored combination is compiled against the timeline and
    yields one entry per anchor point; a staged combination carries its
    stages already; a simple combination is one stage holding its own
    components.  The last case exists so that a document without a
    construction history can still ask for a stress verification --
    there is nothing about SLS that requires staged construction.

    Parameters
    ----------
    combo : dict
        A parsed combination carrying an ``sls`` block.
    tl : ConstructionTimeline or None
    resolution : TimelineResolution or None
    section : GenericSection
    ddb : dict
        ``{name: {"N", "Mx", "My"}}``.
    gamma_P_provider : callable or None

    Returns
    -------
    list of tuple
        ``[(point_name, stages), ...]``.  The point name is ``'-'``
        when the combination is not anchored, so a key built from it
        is still well formed.

    Raises
    ------
    ValueError
        If the combination anchors at a point but the model carries no
        construction history.  The same refusal
        :func:`run_timeline` makes, for the same reason: an ``at``
        with nothing to anchor against is a modelling error, and
        dropping it would verify a state the author did not describe.
    """
    if combo.get("at") is not None:
        if tl is None:
            raise ValueError(
                f"combination '{combo['name']}' declares an 'at' anchor "
                f"but the model has no 'construction_history' to anchor "
                f"against.  Add a construction_history, or remove the "
                f"anchor."
            )
        return [(point, stages) for point, stages, _inactive
                in tl.compile_combination(
                    combo, resolution, section, ddb,
                    gamma_P_provider=gamma_P_provider)]
    if "stages" in combo:
        return [("-", combo["stages"])]
    return [("-", [{"name": combo["name"],
                    "components": combo.get("components", [])}])]


def retrofit_handover_defects(data, tl):
    r"""
    Retrofit tendons whose declared prestress no stage state carries
    (Phase 42 S-9; REVIEW_02 R-21).  One line per tendon.

    A ``retrofit`` declares the effective stress ``sigma_pe`` of a
    pre-existing tendon, which feeds the sequence driver only; the stage
    states read the tendon's ``eps_pe`` on the section entry.  With
    ``eps_pe: 0`` the existing cable is a passive strand at 0 MPa in every
    state the checks read, ULS and SLS alike (probe: concrete 0.000 MPa
    against -11.24 by hand).  The repair is roadmap 02 F47 T-5.

    Parameters
    ----------
    data : dict
        Output of :func:`~gensec.io_yaml.load_yaml`.
    tl : ConstructionTimeline

    Returns
    -------
    list of str
    """
    events = list(tl.events)
    if not events or events[0].kind != "retrofit":
        return []
    section = data["section"]
    names = {t.name: i for i, t in enumerate(section.tendons)}
    eps = np.asarray(section.eps_init_tendons, dtype=float)
    defects = []
    for name, spec in events[0].payload["tendons"].items():
        i = names.get(name)
        if i is None or i >= eps.size:
            continue              # an unknown tendon is refused elsewhere
        if float(spec["sigma_pe"]) > 0.0 and eps[i] == 0.0:
            defects.append(
                f"retrofit tendon '{name}' is declared at sigma_pe = "
                f"{float(spec['sigma_pe'])!r} MPa while its section entry "
                f"carries eps_pe = 0: the stage states read the section "
                f"entry, so the existing prestress would be absent from "
                f"every state checked, ULS and SLS (REVIEW_02 R-21)")
    return defects


def refuse_unbalanced_handover(data, tl):
    r"""
    Raise :class:`NotImplementedError` when
    :func:`retrofit_handover_defects` finds any: a limit of this build,
    reported before any result (Phase 42 S-9).
    """
    defects = retrofit_handover_defects(data, tl)
    if defects:
        raise NotImplementedError(
            "this construction history cannot be verified in this "
            "build:\n" + "\n".join(f"  - {d}" for d in defects))


def points_after_grout(tl):
    r"""
    Anchor points located after a ``grout`` event (Phase 42 S-9; R-14).

    At a ``grout`` the SLS walk removes the tendon's equivalent action and
    activates the tendon with its locked-in strain, but nothing puts the
    tendon force back on the concrete: from then on the stress field it
    reports does not balance the tendon force (a centred tendon: -11.12
    MPa before grouting, -0.65 MPa after, where statics says grouting
    changes nothing).  The SLS stresses at these points are therefore not
    computable in this build; the repair is roadmap 02 F47 T-4.

    Parameters
    ----------
    tl : ConstructionTimeline

    Returns
    -------
    set of str
    """
    events = list(tl.events)
    return {p for p, n in tl.points.items()
            if any(e.kind == "grout" for e in events[:n])}


def mark_points_after_grout(sls_out, tl):
    r"""
    Mark the SLS points after a ``grout`` as not computable, in place
    (Phase 42 S-9; REVIEW_02 R-14).

    Applied at the verdict boundary (``gensec run``), not inside
    :func:`run_sls`: the library keeps computing every point, because the
    state at the grout itself is the object of tests that are right (the
    tendon reads back its stress, Phase 40 F-2) -- what is wrong is the
    concrete stress the walk reports from then on, which a verdict must
    not rest on.  Each such point becomes ``{"verified": False,
    "not_computable": reason}`` and its combination is not verified.

    Parameters
    ----------
    sls_out : dict
        Output of :func:`run_sls`.
    tl : ConstructionTimeline or None

    Returns
    -------
    list of (str, str)
        ``(combination, point)`` marked.
    """
    if tl is None:
        return []
    after = points_after_grout(tl)
    marked = []
    for rec in sls_out.get("combinations", []):
        if rec.get("skipped"):
            continue
        for pname in list(rec["points"]):
            if pname in after:
                rec["points"][pname] = {
                    "verified": issue_verdict(
                        inside=None, etas=(),
                        not_computable=_AFTER_GROUT_REASON),
                    "not_computable": _AFTER_GROUT_REASON}
                marked.append((rec["name"], pname))
        if any(rec["name"] == c for c, _ in marked):
            rec["verified"] = all_verified(rec["points"].values())
    if marked:
        sls_out["verified"] = all_verified(
            r for r in sls_out["combinations"] if not r.get("skipped"))
    return marked


_AFTER_GROUT_REASON = (
    "not computable: this point follows a 'grout' event, and the SLS walk "
    "does not carry the grouted tendon's force on the concrete there, so "
    "the stresses it would report are not in equilibrium (REVIEW_02 R-14; "
    "roadmap 02 F47 T-4).  Counted as not verified.")


def _service_model(res):
    r"""
    The service model a YAML SLS check ran on, stated (Phase 42 S-10).

    The YAML route hands :func:`~gensec.solver.sls.verify_sls_staged`
    moduli only, which become linear-elastic laws with no tensile limit:
    every SLS check from a document is a linear **uncracked** analysis
    with unlimited concrete tension.  Past the cracking moment that
    understates the reinforcement stress several times (REVIEW_02 R-22:
    34.7 MPa reported where the cracked state gives 193.6 MPa) and was
    reported verified with no flag.  Until a tension law can be declared
    (roadmap 02 D4, F47 T-13) the model and the largest concrete tension
    it produced are stated with every result; no threshold is applied,
    because f_ct,eff is not declarable and a default would be normative.

    Parameters
    ----------
    res : dict
        Output of ``verify_sls_staged`` for one point.

    Returns
    -------
    dict
    """
    worst, stage = None, None
    for st in res.get("stages", ()):
        c = st.get("concrete") or {}
        s = c.get("sigma_max_MPa")
        if s is not None and (worst is None or s > worst):
            worst, stage = float(s), st.get("name")
    return {
        "analysis": "linear, uncracked: concrete tension unlimited "
                    "(no tension law declarable yet; REVIEW_02 R-22)",
        "max_concrete_tension_MPa": (max(worst, 0.0)
                                     if worst is not None else None),
        "at_stage": stage if worst is not None and worst > 0.0 else None,
    }


def run_sls(data, *, n_points=40, biaxial=None, gamma_P_provider=None,
            n_angles=None):
    r"""
    Verify the SLS stresses of every combination that declares them.

    The defect this closes
    ----------------------
    Until Phase 33 the staged SLS engine
    (:func:`gensec.solver.sls.verify_sls_staged` -- cracking, per-zone
    compression limits, decompression, tendon stresses) was reachable
    **only from the Python API**.  A user writing YAML received a ULS
    domain check and no stress check at all, and nothing said so.  That
    is not a wrong number: it is the answer to a different question,
    delivered in silence.

    What a combination must declare
    -------------------------------
    An ``sls`` block, parsed by
    :func:`gensec.io_yaml._parse_sls_block`:

    .. code-block:: yaml

        combinations:
          - name: SLS_char
            at: service
            components: [{ref: Q, factor: 1.0}]
            sls:
              moduli: {base: 36000, topping: 31000}
              limits: {kind: characteristic, fyk: 450, fpk: 1860}

    Both sub-blocks are mandatory and neither has a default: the
    modulus fixes the stiffness the section is analysed with
    (:math:`E_{c,\mathrm{eff}} = E_{cm}/(1+\varphi)` at quasi-permanent,
    :math:`E_{cm}` at characteristic -- two numbers for one zone,
    separated by the combination), and the limits fix what the
    resulting stresses are held to.

    Absence is a record, not a silence
    ----------------------------------
    A combination that declares no ``sls`` block produces an explicit
    ``skipped`` entry naming the lever, never an empty result.  The two
    statements *"no stress verification was requested here"* and *"no
    stress verification exists"* have to be distinguishable in the
    report, because the first is a choice and the second was, until
    this phase, the whole of GenSec's YAML behaviour.

    Where the demand increment comes from
    -------------------------------------
    :meth:`~gensec.solver.check.VerificationEngine.resolve_components`,
    the same static method the ULS staged walk calls -- one home for
    one fact.  The other two addends of that walk are not needed here
    and are not duplicated: ``verify_sls_staged`` sums a stage's
    ``prestress_actions`` itself, and it *refuses* a stage that removes
    elements from the resistance set, which is the only case that
    produces a deactivation-release term.

    Parameters
    ----------
    data : dict
        Parsed model (:func:`gensec.io_yaml.load_yaml` output).
    n_points : int, optional
        Domain resolution for the staged manager, so the section
        states are built the same way the ULS path builds them.
    biaxial : bool or None, optional
        Force biaxial domains; ``None`` auto-detects from the mesh,
        matching the CLI and :func:`run_timeline`.
    gamma_P_provider : callable or None, optional
        ``provider(kind) -> float`` for the favourable / unfavourable
        :math:`\gamma_P` of the governing document, forwarded to the
        timeline compiler.  ``None``: the declared code's slot, as in
        :func:`run_timeline`.

    Returns
    -------
    dict
        ``{"combinations": [...], "requested": int, "verified": bool}``.
        Each entry is either

        ``{"name", "skipped": True, "reason": str}``
            the combination declared no ``sls`` block, or

        ``{"name", "points": {point: result}, "verified": bool}``
            one :func:`~gensec.solver.sls.verify_sls_staged` result per
            anchor point (``'-'`` when unanchored).

        ``verified`` at the top level is the conjunction over the
        combinations that **were** requested; a document in which none
        was requested reports ``requested = 0`` rather than a vacuous
        ``True``.

    Raises
    ------
    ValueError
        A combination anchors at a point with no timeline to anchor
        against, or its moduli do not resolve every slot.
    NotImplementedError
        A stage removes elements from the resistance set (the SLS
        accumulation across deactivation is deferred).

    Examples
    --------
    >>> out = run_sls(load_yaml("model.yaml"))       # doctest: +SKIP
    >>> out["combinations"][0]["points"]["service"]["verified"]
    True
    """
    section = data["section"]
    ddb = _demand_db(data["demands"])
    combinations = data.get("combinations", [])
    if gamma_P_provider is None:
        gamma_P_provider = _document_gamma_P_provider(data)

    tl = None
    resolution = None
    if timeline_active(data):
        tl = ConstructionTimeline.from_block(
            data["construction_history"],
            losses_models=data.get("losses_models"),
            zone_rheology=data.get("zone_rheology"))
        resolution = tl.resolve(section, ddb)

    if biaxial is None:
        biaxial = section.is_biaxial      # Phase 45 G-1 (R-5)
    gen_kwargs = ({"n_angles": _declared_n_angles(data, n_angles),
                   "n_points_per_angle": n_points}
                  if biaxial else {"n_points": n_points})
    mgr = StagedDomainManager(section, biaxial=biaxial,
                              gen_kwargs=gen_kwargs)

    records: List[dict] = []
    requested = 0
    for combo in combinations:
        spec = combo.get("sls")
        if spec is None:
            records.append({
                "name": combo["name"],
                "skipped": True,
                "reason": (
                    "no 'sls' block declared on this combination, so no "
                    "stress verification was requested.  Add "
                    "sls: {moduli: {...}, limits: {kind: ...}} to have "
                    "the concrete, reinforcement and tendon stresses "
                    "checked at this combination."
                ),
            })
            continue
        requested += 1
        # ('zone', name) is the slot key resolve_moduli understands; the
        # YAML surface writes the zone name alone, because a tuple is
        # not expressible in YAML and a bare name is unambiguous once
        # the axis is fixed.
        moduli = {("zone", z): v for z, v in spec["moduli"].items()}
        limits = spec["limits"]

        points: Dict[str, dict] = {}
        for pname, stages in _sls_stage_items(
                combo, tl, resolution, section, ddb, gamma_P_provider):
            states, _hashes, _bundles, _deact = mgr.resolve_stages(stages)
            sls_stages = []
            for k, stage in enumerate(stages):
                inc = VerificationEngine.resolve_components(
                    stage.get("components", []), ddb)
                sls_stages.append({
                    "name": stage["name"],
                    "state": states[k],
                    "increment": (inc["N"], inc["Mx"], inc["My"]),
                    "prestress_actions": stage.get(
                        "_prestress_actions", []),
                    "limits": limits,
                })
            points[pname] = verify_sls_staged(
                section, sls_stages, moduli=moduli)
            points[pname]["service_model"] = _service_model(points[pname])
        records.append({
            "name": combo["name"],
            "points": points,
            "verified": all_verified(points.values()),
        })

    return {
        "combinations": records,
        "requested": requested,
        # Phase 46 E-6: no vacuous True when nothing was requested.
        "verified": all_verified(r for r in records
                                 if not r.get("skipped")),
    }
# GENSEC-COMPLETE phase=46 utc=2026-12-11T21:09:39Z sha256=ed8324ad91ab708adb4cf0bb52af9182e983236207c44f657a373e936bf47335 body_lines=640
