# ROADMAP_CRACK_01 — Crack control module for GenSec

**Status:** proposal, **not ratified**. Written 2026-12-08 against `claude_remerge` at `e2efcdb` (Phase 44 in progress).
**Nothing in this document has been implemented.** No file of GenSec was modified to write it.
**Scheduling:** unlike EXE 01 (X‑0…X‑7) and CLEANUP 01 (P‑0…P‑7), this roadmap is **not parallel** to REVIEW_02: it starts after the campaign closes (Phase 49 and the blind review AUDIT_ENG_03), because it builds on the state and normative interfaces the campaign is still changing (§2). Its phases are `C0`–`C8`, a prefix that does not collide with the campaign or with the other roadmaps.

---

## 0. How to use this document

1. Read §1–§4 once: they fix what the module is and why it is shaped this way.
2. Ratify the decisions of §6 (CP-0). Nothing in C1+ starts before that.
3. Run the phases of §7 in order, one session per phase, with the prompts of §11. Every phase produces a ledger and a recap, like `handoff/NN_0-…LEDGER` and `NN_1-…RECAP`.
4. The test program (§8) is part of every phase, not a phase of its own. The benchmark register (§8.3) is consulted from C0 on: sources must be acquired early.
5. Checkpoints with the user are in §9; stop-and-report triggers too.

Statements marked **[source]** still have to be confirmed on the normative text read in session (binding principle 8 of the campaign). They are written here as structure, not as values to implement.

---

## 1. Goal, scope, non-goals

### 1.1 Goal

Serviceability crack control in GenSec, for **any** code (current, future, unknown), with:

- a **code-neutral mechanical core**: the cracked state and the geometric quantities of the actual section;
- **one self-contained provider per code** (and per national annex when the annex replaces procedures), behind a generic slot of the normative module;
- **no parametric "universal formula"**: codes differ in *what* they verify, not only in coefficients (§4).

### 1.2 First release (proposed, DC-1)

| Code | Procedures | Why first |
|---|---|---|
| NTC 2018 + Circolare 2019 | decompression, crack formation, crack width (w_d against w1/w2/w3) | source already in `norms/NTC18/`; it is the user's working code |
| EN 1992-1-1:2004, recommended values | As,min (7.1–7.5), control without direct calculation (Tab. 7.2N/7.3N, eq. 7.6N/7.7N), crack width (7.8–7.15) | the reference most benchmarks use |
| DIN EN 1992-1-1/NA | same three, with the procedures DIN replaces | proves the annex-replaces-procedure mechanism; SF09 (SOFiSTiK DCE-EN12) is already in `validazione/` |
| ACI 318-19 | reinforcement spacing (§24.3) | proves the interface does not assume a crack width exists |
| fictitious code (test only) | two procedures of invented shape | proves D8 generality, as for every other slot |

Later (C7): bonded prestress in ρ_p,eff and Δσ_p; biaxial and non-rectangular generalisation (declared rules); fib MC2010 (shrinkage inside the formula); EN 1992-1-1:2023.

### 1.3 Non-goals (first release)

- Cracking from restraint and early-age thermal effects (EN 1992-1-1 §7.3.2 for restraint, EN 1992-3, BS 8007): needs member-level restraint, not a section analysis.
- Shear and torsion cracking, crack inclination with skew reinforcement beyond what the provider formula covers (EN 7.15 is a candidate for C7 only).
- Deflection (a member problem).
- Design (choosing bars): GenSec verifies, it does not design. A procedure may *report* the limiting diameter or spacing; it never changes the input.
- Fatigue.

---

## 2. Entry conditions (hard prerequisites)

The module stands on parts of GenSec that the current campaign is still changing. Starting earlier means building on moving ground.

| ID | Prerequisite | Where it is closed | Why the crack module needs it |
|---|---|---|---|
| E-1 | Generic slot interface of the normative module, with a fictitious code exercising every slot | Phase 44, L-3 (D8) | the crack slot must be one more slot of the same kind, not a new pattern |
| E-2 | SLS tension law **declared**, cracked branch, **cracking memory**, state output | Phase 47, T-13 (D4, R-22) | σ_s, the neutral axis and the cracked/uncracked flag come from this state |
| E-3 | One state object across engines; equilibrium invariant after every event | Phase 47, T-0 … T-8 | the crack state is read from it, after the right event, for the right combination |
| E-4 | Ideal properties with bonded tendons and non-embedded elements | Phase 48, O-4 (R-43) | ρ_p,eff with tendons and α_e-weighted properties |
| E-5 | CLI and API share one pipeline | Phase 48, O-10 (W-5) | the crack output is written once |
| E-6 | Input contract without optional physical or normative keys | Phase 44, A-6 (D3) | every crack declaration follows the same no-default rule |
| E-7 | Normative texts in `norms/`, read in session | D9 + C0 of this roadmap | no clause is implemented from memory |
| E-8 | Campaign closed and blind review AUDIT_ENG_03 done, or at least no open S1/S2 in SLS, state or normative modules | Phase 49 | otherwise a crack number may move because of a state bug |

**Gate to start C1:** E-1 … E-6 and E-8 closed, verified on `main` with the suite green; E-7 satisfied for the codes of the phase being started (a provider phase cannot start without its source).

---

## 3. Binding principles

### 3.1 Inherited from the campaign (unchanged)

Physics first, then the code. No defaults, no silent fallback, refusals that name field, value seen and reason (D3). The kernel asks slots, never a code name; no `if code == …` in `solver/`; every new slot proved with a fictitious code (D8). Measure before claiming. A code module never names another code. A source is cited only after reading it in session (file, page, line). No push unless asked, and never between 9:00 and 18:00 (D10).

### 3.2 Specific to crack control

| ID | Principle |
|---|---|
| P-C1 | **Layer separation.** Mechanics (state) and geometry (covers, bands, spacings) contain **no normative constant and no normative definition**. A provider *uses* the geometry toolkit; the toolkit never decides what "effective area" means. |
| P-C2 | **Procedures, not parameters.** A provider exposes named procedures. A national annex may replace a whole procedure, not only its constants. |
| P-C3 | **Own result type per code.** A common envelope only for what every check has (verdict, governing quantity and limit with units, utilisation, clauses, declarations used). The code-specific payload is typed by the provider. ACI is never asked for a w_k. |
| P-C4 | **Declared state basis.** Each procedure declares the state it consumes: which combination kind, instantaneous or after a time history, which tension law (no tension after cracking, or with tension stiffening), shrinkage included or not. A state that does not match is **refused**, never adapted silently (§5.10). |
| P-C5 | **Outside the code's scope = declared or refused.** Biaxial bending, non-rectangular sections, several zones, mixed bar diameters, tendons: whenever the code's text does not say how, GenSec does not decide. The input declares a rule from an admissible set, or the check is refused. |
| P-C6 | **"Not cracked" is a result, not a zero.** An uncracked section returns the state "uncracked" with the margin to cracking. A crack width of 0.000 mm is never published for a section that did not crack. |
| P-C7 | **No number moves outside the module.** ULS domains, η, SLS stresses and every existing output are INERT across all crack phases (fingerprints). |
| P-C8 | **Oracle independence.** Oracles of a procedure are written from the normative text in a separate session that has not read the provider's code (§8.2). |

---

## 4. Normative landscape

### 4.1 What differs between codes

| Code | Verified quantity | Core formula (structure) | Inputs beyond the state | Peculiarities |
|---|---|---|---|---|
| EN 1992-1-1:2004 §7.3 | w_k ≤ w_max; or bar diameter / spacing limits; As,min | w_k = s_r,max (ε_sm − ε_cm) (7.8); ε_sm − ε_cm from σ_s, k_t, f_ct,eff, ρ_p,eff, α_e with the lower bound 0.6 σ_s/E_s (7.9); s_r,max = k3 c + k1 k2 k4 φ/ρ_p,eff (7.11), or 1.3 (h − x) when spacing > 5 (c + φ/2) (7.14); As,min σ_s = k_c k f_ct,eff A_ct (7.1) | exposure class → w_max (Tab. 7.1N), load duration → k_t, bond → k1, f_ct,eff basis (age at cracking), cover c | k3, k4, w_max are NDPs; h_c,ef from Fig. 7.1 (min of 2.5 (h − d), (h − x)/3, h/2) **[source]**; φ_eq (7.12); k2 from ε1, ε2 (7.13) |
| DIN EN 1992-1-1/NA | same three | **replaced** s_r,max (form φ/(3.6 ρ) with a σ_s-dependent cap **[source]**), Tab. 7.2DE and eq. 7.7.1DE (seen in SF09: "4 (h − d) b 2.9"), f_ct,eff ≥ 3.0 MPa (seen in SF09) | as EC2 | proof that an annex replaces procedures |
| NTC 2018 §4.1.2.2.4 + Circolare | decompression; crack formation; w_d ≤ w1/w2/w3 (0.2/0.3/0.4 mm) by environment and combination | calculation method in the Circolare **[source: read C4.1.2.2.4.x in `norms/NTC18/`]** | environmental class (ordinary, aggressive, very aggressive), reinforcement sensitivity (sensitive / not sensitive), combination (frequent, quasi-permanent) | three distinct limit states; criteria table by environment × reinforcement × combination **[source]** |
| ACI 318-19 §24.3 | maximum bar spacing (no crack width) | s ≤ 15 (40 000 / f_s) − 2.5 c_c and ≤ 12 (40 000 / f_s) [psi, in] **[source]**; f_s computed or taken as 2/3 f_y | clear cover c_c | spacing of bars closest to the tension face; specific rules for flanges, deep members, prestressed class C **[source]** |
| fib MC2010 §7.6 | w_d ≤ w_lim | w_d = 2 l_s,max (ε_sm − ε_cm − ε_cs) **[source]** | bond stress τ_bms, β factors, **shrinkage strain** | shrinkage inside the formula: the state basis matters (§5.10) |
| EN 1992-1-1:2023 | crack width / limits | formulation revised (calibration factor and new s_r,max) **[source: section number and formulas to read]** | **[source]** | second generation: a separate provider, not an option of the 2004 one |
| AASHTO LRFD 5.6.7 (candidate only) | spacing | s ≤ 700 γ_e /(β_s f_ss) − 2 d_c **[source]** | exposure factor γ_e | a second spacing code, useful only as an extra generality test |

**Consequence:** the codes differ in the verified quantity (width, spacing, stress, area), the formula family, the inputs, the state they assume, and the granularity at which an annex intervenes. A single parametric module would have to encode one of them and force the others into it. Hence P-C2 and P-C3.

### 4.2 What is common (the mechanical core)

All procedures above consume a subset of the same facts. GenSec computes them once, without any normative content:

- the cracked state under a service combination: strain plane, neutral axis, curvature, σ and ε at every element (bars, tendons, concrete fibres), the cracked/uncracked flag of the section and of each zone;
- the decompression state of bonded tendons (Δσ_p from decompression), from the prestress ledger;
- the geometry of the tension side: tension edge, depth of the tension zone (h − x along the strain gradient), the covers and clear spacings of the bars in the tension zone, areas and centroids of bands parallel to the neutral axis;
- the material facts the state already carries: E_s, E_cm or effective modulus used, f_ct of the service law.

Everything normative (what the "effective area" is, which bars count, which modulus, which limit) is in the providers.

---

## 5. Architecture

### 5.1 Layers

```
 L5  IO and output     YAML 'sls.crack_control' (DC-4), CLI/API, crack_control.json/csv, section figure
       |
 L4  Envelope          CrackCheckResult (common) + provider payload (typed by the code)
       |
 L3  Providers         NormativeCode slot -> procedures (EC2-2004, NTC18, DIN NA, ACI, fictitious ...)
       |                 annex composition: annex may REPLACE a procedure
 L2  Geometry toolkit  covers, spacings, tension edge, bands, bars in region   (no normative content)
       |
 L1  CrackState        read-only snapshot of the SLS state for one combination/event (no normative content)
       |
 L0  Existing SLS      verify_sls_staged, ServiceConcrete, cracking memory (T-13), prestress ledger
```

Dependencies go only downwards. `solver/` and the toolkit never import a provider. A provider never imports another code's provider (it may import a **shared procedure implementation** only through composition declared in its own module, with its own citation; see §5.5).

### 5.2 L1 — `CrackState` (code-neutral)

Frozen dataclass, built by one function from the SLS result of a combination (and stage, when staged). Proposed fields (final shape ratified at CP-1):

| Field | Content |
|---|---|
| `combination`, `event`, `kind` | identity of the state (combination name, event of the history, combination kind as declared) |
| `plane` | ε0, χx, χy and reference point |
| `cracked` | bool for the section; per zone |
| `margin_to_cracking` | when uncracked: max tensile stress / f_ct of the service law, per zone |
| `neutral_axis` | line in the section plane; direction of the strain gradient; depth `x` and tension depth `h − x` measured along the gradient |
| `bars` | per bar: id, (x, y), area, diameter (declared or derived), material, `embedded`, ε, σ |
| `tendons` | per tendon: id, (x, y), area, bonded, ε, σ, Δσ_p from decompression (ledger) |
| `concrete` | per zone: material, modulus used by the SLS view, f_ct used by the service law, tension law kind (from D4), max/min stress |
| `basis` | instantaneous or after time history; shrinkage included in the state (yes/no); tension stiffening in the law (yes/no) |
| `provenance` | GenSec version, HEAD, input digest, combination and event |

Built only from existing results (no new solve). Its tests are mechanical (§8.5).

### 5.3 L2 — Geometry toolkit (code-neutral)

Pure functions on the section polygon(s) and bars (shapely already in use):

| Function | Returns | Notes |
|---|---|---|
| `tension_edge(polygon, plane)` | the boundary portion where ε is maximum, and the gradient direction | exact from the plane; for uniaxial reduces to the bottom or top edge |
| `depth_along(polygon, plane)` | h along the gradient, x, h − x | biaxial-ready by construction |
| `band(polygon, plane, from_edge, depth)` | polygon of the strip of given depth from the tension edge, parallel to the neutral axis, clipped to the section (and to zones) | the providers decide the depth; the toolkit only cuts |
| `bars_in(region, bars)` | bars whose centroid lies in region | boundary rule declared (closed set), tested |
| `cover(bar, polygon, toward=edge or any)` | clear cover to a given edge or to the nearest boundary | needs bar diameter; refusal when diameter unknown |
| `clear_spacing(bars, along=edge)` | clear spacings between adjacent bars along the tension edge | sorted along the edge direction |
| `equivalent_diameter(bars)` | Σ n φ² / Σ n φ | **Not** in the toolkit: EC2 7.12 is normative. Listed here only to mark it as forbidden in L2. |

Invariance properties (translation, rotation, mirroring) are tested on every function (§8.5).

### 5.4 L3 — Slot and procedure protocol

One new slot on `NormativeCode`, of the same kind as those unified by L-3 (exact name aligned with L-3's naming at CP-1):

```python
class NormativeCode(ABC):
    def crack_procedures(self) -> tuple["CrackProcedure", ...]:
        """Crack-control procedures of this code, in the order they are reported.
        Base class: declared empty slot -> raises NormativeChoiceNotDeclared naming the code."""

class CrackProcedure(Protocol):
    name: str                     # e.g. "min_reinforcement", "crack_width", "bar_spacing"
    clause: str                   # citation read in session
    requires: StateRequirement    # combination kinds admitted, basis (P-C4), quantities needed
    declarations: tuple[str, ...] # keys the input must declare for this procedure (no defaults)
    def evaluate(self, state: CrackState, geo: GeometryToolkit,
                 decl: Mapping[str, object]) -> CrackCheckResult: ...
```

- `UndeclaredCode`, `CustomCode`: decline with their own messages (custom: "declare a procedure set or no crack control").
- ACI: returns `(BarSpacing,)` only.
- The kernel loops over `crack_procedures()`; it never asks for a code name.

### 5.5 Annex composition

`national_annexes` already exists on `EC2Code`. Extension:

- an annex object may provide `replace: {procedure_name: CrackProcedure}` and `constants: {...}`;
- composition order: code procedures → annex replacements → declaration check;
- a replaced procedure cites the annex clause, not the base code;
- shared implementations (NTC18 reusing an EC2 formula) are composed **inside the NTC module** with the NTC citation; the EC2 module does not know NTC exists (isolation principle).

### 5.6 L4 — Result envelope

```python
@dataclass(frozen=True)
class CrackCheckResult:
    code: str; procedure: str; clause: str
    state_ref: str                 # combination / event
    status: Literal["verified", "not_verified", "uncracked", "not_applicable", "refused"]
    governing: Quantity            # value, unit, symbol, source
    limit: Quantity | None
    utilisation: float | None      # governing / limit when both exist and the code defines it
    declarations_used: Mapping[str, object]
    payload: object                # provider-typed (EC2CrackWidth, ACISpacing, ...)
    notes: tuple[str, ...]
```

`uncracked` and `not_applicable` are explicit (P-C6). `refused` carries the refusal message; the CLI exits non-zero only if the user asked for a check that was refused, by the same rule as other verdicts (aligned with D1).

### 5.7 Input contract (declarations, no defaults)

Per procedure the provider lists its keys. Expected set for EC2-2004 (to confirm in C0):

| Key | Meaning | Note |
|---|---|---|
| `w_max` **or** `exposure_class` | limit; or class mapped by the provider's table | under `custom`: number required |
| `load_duration` | `short` / `long` (k_t) | no default |
| `bond` | `high` / `plain` (k1) per bar material | could live on the bar material instead (DC-8) |
| `fct_eff_basis` | which f_ct and at what age | declared, cited |
| `bar diameter` | per bar | today optional when `As` is given: mandatory for crack checks |
| `geometry_rule` | for biaxial or non-rectangular sections, from the provider's admissible set | P-C5, DC-5/6 |

NTC: `environment` (ordinary / aggressive / very aggressive), `reinforcement_sensitivity`, combination kind. ACI: clear cover, f_s computed or 2/3 f_y (declared choice).

### 5.8 YAML sketch (illustrative only, ratified at CP-3)

```yaml
combinations:
  - name: SLS_QP
    at: service
    history_factors: {G1: 1.0, G2: 1.0, Q: 0.3}
    components: []
    sls:
      moduli: {...}                 # existing
      limits: {...}                 # existing
      crack_control:                # third sub-block (decision DC-4)
        code: ntc18                 # or inherited from the model
        procedures: [decompression, crack_width]
        environment: aggressive
        reinforcement_sensitivity: not_sensitive
        load_duration: long
        fct_eff_basis: {value: fctm, age_days: 28}
section:
  rebars:
    - {y: 40, x: 60, diameter: 20, n_bars: 1, material: s, embedded: true}
```

### 5.9 Output

`crack_control.json` (one entry per combination × procedure, envelope + payload), `crack_control.csv` (flat summary), `crack_<combination>.png`: section with tension edge, neutral axis, effective band, bars counted, cover and spacing used. Traceability header as decided in Phase 48 (O-9).

### 5.10 State-basis rule (avoiding double counting)

Two real risks, both handled by P-C4:

1. **Tension stiffening counted twice.** EC2's k_t term in (7.9) and MC2010's equivalent model the contribution of concrete between cracks. If the SLS state was computed with a service law that already carries post-cracking tension (a tension-stiffening branch), σ_s is already reduced and the provider would subtract the effect again. **Rule:** these procedures require a state solved with **no tension in cracked concrete** (the D4 law declared accordingly); otherwise refusal.
2. **Shrinkage counted twice (MC2010).** MC2010 subtracts ε_cs in the width formula. If the state comes from a time history that already includes shrinkage in the steel strain, subtracting it again is wrong. **Rule:** the MC2010 procedure declares which basis it accepts; the state carries `basis.shrinkage_included`.

Creep in the compression zone (effective modulus, or a time history) is **not** a double count with k_t: it changes x and σ_s, which the formula expects as inputs. The modulus basis is still declared and reported.

---

## 6. Decisions to ratify (CP-0)

| ID | Question | Options | Recommendation |
|---|---|---|---|
| DC-1 | Codes and procedures of the first release | (a) §1.2; (b) EC2-2004 only; (c) NTC18 only | (a) — NTC18 first among providers because its source is already in `norms/` |
| DC-2 | Result envelope fields | §5.6 as is; or reduced | §5.6 |
| DC-3 | Where procedures live | (a) slot on `NormativeCode` returning procedures; (b) separate registry keyed by code | (a), consistent with D8 |
| DC-4 | YAML location | (a) `sls.crack_control` on each combination; (b) top-level `crack_control` with combination references | (a): crack control is a property of a service combination; a third `VALID_SLS_KEYS` entry, as a decision |
| DC-5 | Biaxial bending | (a) refuse; (b) declared rule `strain_gradient` (tension edge and h − x along the gradient); (c) declared tension edge | (a) in first release, (b)+(c) in C7 |
| DC-6 | Non-rectangular effective area | (a) refuse non-rectangular; (b) declared rule: band parallel to neutral axis, clipped to the polygon; (c) user polygon | (b) + (c) as declared rules, refusal otherwise |
| DC-7 | Bars counted | (a) bars whose centroid is in the effective band (closed set); (b) provider-defined | provider-defined, using toolkit (a) |
| DC-8 | Bond class location | (a) on the bar material; (b) in the crack block | (a): it is a property of the bar |
| DC-9 | Diameter mandatory | for any bar entering a crack check | yes |
| DC-10 | Tension law required by width procedures | no tension after cracking; refusal otherwise (§5.10) | yes |
| DC-11 | Prestress in the first release | (a) no (refuse bonded tendons in crack checks); (b) yes | (a), moved to C7 after O-4 is proven |
| DC-12 | Restraint cracking | out of scope | out of scope |
| DC-13 | Verdict integration | crack verdicts separate from η and from SLS stress verdicts, aggregated in the report | separate, same `verified` semantics (D1) |
| DC-14 | Validation classification | same as `validazione/`: validating only with an independent, traceable reference | yes |

---

## 7. Phases

Size: S ≈ one session, M ≈ two or three, L ≈ four or more.

### C0 — Sources, clause register, decisions (no code) — size M

| Item | Work | Closure |
|---|---|---|
| C0-1 | Acquire texts into `norms/`: EN 1992-1-1:2004 §7.3 + Annex for NDPs; DIN EN 1992-1-1/NA §7.3; NTC18 §4.1.2.2.4 and Circolare §C4.1.2.2.4 (present); ACI 318-19 Ch. 24; fib MC2010 §7.6; EN 1992-1-1:2023 crack section | list with file, edition, pages; missing ones declared as blockers of their provider |
| C0-2 | Clause register `norms/CRACK_CLAUSES.md` (untracked like `norms/`): per code, clause → formula as printed → symbols → NDP values → page | every formula of §4.1 marked **[source]** confirmed or corrected |
| C0-3 | Benchmark acquisition (§8.3): at least two validating references for each first-release provider | register with status have/need |
| C0-4 | Measurement of the current SLS output on 3 sections (rectangle, T, prestressed): what state fields exist after Phase 47, what is missing for `CrackState` | gap list |
| C0-5 | Decisions DC-1 … DC-14 presented with the measured gaps | **CP-0**: user ratification |

Deliverables: ledger, recap, clause register, benchmark register, ratified decisions.

### C1 — `CrackState` (L1) — size M

| Item | Work | Closure |
|---|---|---|
| C1-1 | `CrackState` dataclass and builder from the SLS result (single combination, staged combination at an event) | constructed for every example with SLS combinations |
| C1-2 | Neutral axis and depths along the gradient, uniaxial and biaxial | hand oracles §8.5 M-1 … M-4 |
| C1-3 | `uncracked` with margin to cracking | P-C6 tests |
| C1-4 | `basis` flags read from the declared law and the history | refusal tests when the flags cannot be determined |
| C1-5 | grep gate: no normative constant or clause in L1 | gate script |

### C2 — Geometry toolkit (L2) — size M

| Item | Work | Closure |
|---|---|---|
| C2-1 | `tension_edge`, `depth_along`, `band`, `bars_in`, `cover`, `clear_spacing` | analytical oracles on rectangle, T, circle, annulus, L-shape, polygon with hole |
| C2-2 | Invariance tests (translation, rotation by arbitrary angles, mirroring) | property tests §8.5 G-1 … G-5 |
| C2-3 | Zones: bands clipped per zone, with zone labels | tests on `section_trave_getto*` |
| C2-4 | Performance on 10⁴ fibres and 200 bars | measured, recorded |
| C2-5 | grep gate: no normative names, no constants such as 2.5, 3.4, 0.425 in L2 | gate |

### C3 — Slot, protocol, fictitious code — size M

| Item | Work | Closure |
|---|---|---|
| C3-1 | Slot `crack_procedures` on `NormativeCode`; base class declines; `CustomCode` and `UndeclaredCode` own messages | refusal tests |
| C3-2 | `CrackProcedure` protocol, `StateRequirement`, `CrackCheckResult` | type tests |
| C3-3 | Annex composition with procedure replacement | test with a fictitious annex replacing one procedure |
| C3-4 | Fictitious code with two invented procedures (e.g. a "stress ratio at the tension edge" and a "count of bars within a band"), declared only in the test | kernel untouched; grep of code names in `solver/` empty |
| C3-5 | Declarations reader: per-procedure required keys, refusal naming each missing key | refusal matrix §8.6 |
| C3-6 | Interface frozen | **CP-1**: user ratification of the interface before any real provider |

### C4 — NTC18 and EN 1992-1-1:2004 providers — size L

| Item | Work | Closure |
|---|---|---|
| C4-1 | Independent oracles for every procedure, written from the clause register in a separate session (P-C8, prompt P-ORACLE) | oracle module in `tests/…/oracles/` not importing the provider |
| C4-2 | EC2-2004 recommended: As,min (7.1–7.5 with k_c for rectangles, webs, flanges), Tab. 7.2N/7.3N with 7.6N/7.7N, w_k (7.8–7.14), h_c,ef (Fig. 7.1), φ_eq (7.12), k2 from (7.13) | oracle agreement ≤ 1e-9 relative; boundary cases (spacing threshold, ε_sm − ε_cm lower bound, h_c,ef branches) each with a test |
| C4-3 | NTC18 provider: decompression, crack formation, w_d with the Circolare method; criteria table (environment × sensitivity × combination) | oracles from `norms/NTC18/` with page citations |
| C4-4 | Uniaxial rectangular and T sections only (DC-5/6 first release) | refusals for others tested |
| C4-5 | Published benchmarks (§8.3) for both providers | L1 and L2 tolerances §8.4 |
| C4-6 | Results reviewed with the user | **CP-2** |

### C5 — DIN NA as a procedure-replacing annex — size M (needs the DIN NA text)

| Item | Work | Closure |
|---|---|---|
| C5-1 | Annex object replacing s_r,max, Tab. 7.2 and eq. 7.7.1DE, setting f_ct,eff lower bound, per the register | oracles from the DIN text |
| C5-2 | SF09 (SOFiSTiK DCE-EN12) as acceptance test: As,min 6.93 / 10.39 / 4.04 cm², σ_s limits 440.53 / 436.28 MPa, w_k 0.13 mm. The σ_s = 264.06 MPa used in case IV comes from SOFiSTiK's section analysis: compared as **comparative** only | promoted to `tests/review/suite` style test |
| C5-3 | Independent DIN reference: "Beispiele zur Bemessung nach Eurocode 2, Band 1" (the source SOFiSTiK cites) if acquired | validating |

### C6 — ACI 318-19 spacing — size S/M (needs the ACI text)

| Item | Work | Closure |
|---|---|---|
| C6-1 | `BarSpacing` procedure: f_s from the state or 2/3 f_y (declared), clear cover, spacing of tension-face bars, payload with limit and governing spacing | oracle from the ACI text |
| C6-2 | Proof that the envelope works without a width: no field of the envelope forces one | contract test |
| C6-3 | Benchmarks: textbook (Wight & MacGregor) or StructurePoint beam examples with §24.3 checks, if acquired | validating where derivation is complete |

### C7 — Extensions — size L (each item may become its own phase)

| Item | Work | Prerequisite |
|---|---|---|
| C7-1 | Bonded prestress: ξ1 in ρ_p,eff, Δσ_p from decompression, prestressed rows of Tab. 7.1N | O-4, ledger stable; prestressed benchmark |
| C7-2 | Biaxial and non-rectangular declared rules (DC-5 b/c, DC-6 b/c) | user ratification of each rule |
| C7-3 | fib MC2010 provider (shrinkage basis rule §5.10) | MC2010 text |
| C7-4 | EN 1992-1-1:2023 provider | text |
| C7-5 | Skew cracks with orthogonal reinforcement (EC2 7.15), if needed | text |

### C8 — IO, CLI/API, output, documentation, closure — size M

| Item | Work | Closure |
|---|---|---|
| C8-1 | YAML `sls.crack_control` per DC-4; `yaml_reference.rst` section | **CP-3** schema ratified before freezing |
| C8-2 | CLI/API through the shared pipeline (O-10); JSON/CSV/figure | output tests; parity CLI = API |
| C8-3 | `docs/theory/crack_control.rst`: layers, state basis, per-code pages | every command in docs executed (O-6 rule) |
| C8-4 | `validazione/`: SF09 and new cases moved to "Risultati GenSec"; comparative cases listed separately | case sheets updated |
| C8-5 | Blind review prompt run on the module (P-REVIEW) | findings triaged |
| C8-6 | Release | **CP-4** |

---

## 8. Test and validation program

### 8.1 Levels

| Level | What | Where | When |
|---|---|---|---|
| T0 | Unit: toolkit functions, dataclasses, readers | `tests/` | every phase |
| T1 | Independent hand oracles per procedure (from the clause register) | `tests/review/oracles/ref_crack_*.py` + tests | C4–C7 |
| T2 | Properties and invariants (§8.5) | `tests/` | C1–C7 |
| T3 | Published benchmarks, validating vs comparative (§8.3) | `tests/review/suite/test_Cxx_*.py`, `validazione/` | C4–C8 |
| T4 | Generality: fictitious code, fictitious annex, ACI | `tests/` | C3, C5, C6 |
| T5 | Refusals (§8.6) | `tests/` | every phase |
| T6 | Non-regression: fingerprints `domain`/`datum`/`numeric` INERT; SLS stress outputs INERT | gate | every phase |
| T7 | Mutation sweep on crack YAML keys: only named refusals | `z01`-style | C8 |
| T8 | Performance: crack checks on all examples within a recorded budget | bench | C2, C8 |

Test strategy follows the user's standing rule: full suite only PRE and POST with `-n 8`; per item only the touched modules' tests and the phase's tests.

### 8.2 Oracle independence protocol

1. Oracles are written in a session that receives **only** the clause register and the benchmark sheets (prompt P-ORACLE), never `src/gensec/materials/codes.py` nor the provider.
2. Oracles use plain Python (no GenSec import) on scalar inputs: section dimensions, d, x, σ_s, areas. Where σ_s comes from a cracked section, the oracle computes it itself (transformed section, closed form) for rectangles and T sections.
3. Disagreement provider ↔ oracle: stop-and-report; the fix is decided reading the clause, never by aligning one to the other.
4. Expected values are never re-recorded from GenSec output (review §7.7 rule).

### 8.3 Benchmark register (to complete in C0)

| ID | Source | Code | Quantities | Status | Class |
|---|---|---|---|---|---|
| B-1 | SOFiSTiK DCE-EN12 (`validazione/.../SF09`) | DIN NA | As,min (3 cases), σ_s limits, w_k | **have** | validating for the formula part; σ_s 264.06 comparative |
| B-2 | "Beispiele zur Bemessung nach Eurocode 2, Band 1" (Ernst & Sohn) | DIN NA | worked crack examples | need | validating |
| B-3 | The Concrete Centre, "Worked Examples to Eurocode 2: Volume 1" | EC2 (UK NA) | crack width / bar limits | need; check NA used | validating if inputs complete |
| B-4 | Beeby & Narayanan, "Designers' Guide to EN 1992-1-1 and EN 1992-1-2" | EC2 | crack examples | need | validating |
| B-5 | Mosley, Bungey, Hulse, "Reinforced Concrete Design to Eurocode 2" | EC2 (UK NA) | crack width example | need | validating |
| B-6 | Toniolo & di Prisco, "Reinforced Concrete Design to Eurocode 2" (Springer 2017) | EC2 / Italian practice | crack examples | need | validating |
| B-7 | Italian textbook or Circolare-based worked example (NTC18) | NTC18 | w_d, decompression | need | validating |
| B-8 | Wight & MacGregor, "Reinforced Concrete: Mechanics and Design" | ACI 318 | §24.3 spacing | need | validating |
| B-9 | StructurePoint beam design examples with §24.3 checks | ACI 318-19 | spacing | need | validating where derivation complete |
| B-10 | GeoStru crack width check page (`validazione/_raw/geostru_en_crack_width_check.htm`) | EC2 | w_k | **have** | comparative |
| B-11 | fib Bulletin / MC2010 worked examples | MC2010 | w_d | need (C7) | validating |
| B-12 | Prestressed crack example (e.g. from B-2 or B-4) | EC2 / DIN | ρ_p,eff with ξ1, Δσ_p | need (C7) | validating |

Rule: a book is validating only if it gives inputs and the derivation; final values alone make it comparative (same criterion as `validazione/README.md`).

### 8.4 Tolerances

| Comparison | Tolerance |
|---|---|
| Provider vs independent oracle (same inputs, same σ_s) | relative 1e-9 (closed forms) |
| GenSec σ_s, x vs closed-form transformed section (rectangle, T) | relative 1e-4, after mesh refinement check |
| Provider vs published values | half a unit of the last printed digit, plus the propagated effect of rounded intermediate values when the source rounds (written per case) |
| Comparative sources | reported, never a pass/fail criterion |

### 8.5 Properties and invariants

Mechanics (L1):
- M-1 Cracked rectangle: x from b x²/2 = α_e A_s (d − x) (+ compression steel term); σ_s = M / (A_s (d − x/3)).
- M-2 T section with the neutral axis in the web.
- M-3 Equilibrium: integrating the state returns the combination's N, Mx, My (reuse T-0 invariant).
- M-4 Biaxial: x and h − x along the gradient equal the uniaxial values after a rigid rotation of the section and loads.
- M-5 Uncracked state when max tension < f_ct; margin reported (P-C6).

Geometry (L2):
- G-1 Translation invariance of every output.
- G-2 Rotation invariance (section, bars and loads rotated by the same angle).
- G-3 Mirror symmetry.
- G-4 Band area = analytical value for rectangle, T, circle segment (polygon error bounded by `segments_per_quadrant`).
- G-5 Cover and spacing on hand-placed bars, including bars at corners and on curved edges.

Procedures (L3):
- P-1 Monotonicity: w_k non-decreasing with M; non-increasing with A_s at fixed M; s_r,max non-decreasing with c.
- P-2 Branch continuity documented: where a code is discontinuous (spacing > 5 (c + φ/2)), test both sides and the switch.
- P-3 Lower bound (7.9) active and inactive cases.
- P-4 Unit consistency: same check in N-mm and in kN-m inputs gives the same result.
- P-5 Annex replacement leaves non-replaced procedures bit-identical.
- P-6 Fictitious code: the kernel produces its results without code changes.

### 8.6 Refusal matrix (each a test)

| Situation | Expected refusal names |
|---|---|
| Crack check under `UndeclaredCode` / `CustomCode` without procedures | code, slot |
| Procedure key missing (`w_max`/`exposure_class`, `load_duration`, …) | the key and the procedure |
| Bar without diameter in a crack check | the bar id |
| Biaxial state, no declared rule (first release) | combination, rule set admitted |
| Non-rectangular section, no declared rule | idem |
| State with tension stiffening for a width procedure (§5.10) | law, procedure |
| MC2010 with shrinkage-included state (C7) | basis, procedure |
| Bonded tendon in a crack check before C7 | tendon id |
| Combination kind not admitted by the procedure (e.g. characteristic where QP required) | combination, kinds admitted |
| ACI asked for `crack_width` | procedure not provided by the code |

### 8.7 Non-regression

Fingerprints `domain`/`datum`/`numeric` captured PRE in every phase and expected INERT POST; SLS stress verdicts of all examples unchanged; any movement is stop-and-report (P-C7).

---

## 9. Checkpoints and stop-and-report

| Checkpoint | When | User decides |
|---|---|---|
| CP-0 | end of C0 | DC-1 … DC-14; sources available; benchmark register sufficient to start |
| CP-1 | end of C3 | interface frozen (slot, protocol, envelope, state, toolkit) |
| CP-2 | end of C4 | first providers' results and refusals |
| CP-3 | before C8-1 | YAML schema and output files |
| CP-4 | end of C8 | release, merge, tag |

Stop-and-report triggers (any phase):
- a normative value or formula not found in a source read in session;
- an oracle and a provider disagree;
- any fingerprint or existing SLS verdict moves;
- a needed state field cannot be built without a new solve or a change to L0;
- a code would need a branch in `solver/` or a code name outside its provider;
- a published benchmark disagrees beyond §8.4 after the inputs have been checked.

---

## 10. Risks

| Risk | Effect | Mitigation |
|---|---|---|
| Sources missing (EN 1992-1-1, DIN NA, ACI) | providers blocked | C0 first; NTC18 provider can start alone (source present) |
| Phase 47 changes the state object late | `CrackState` builder rewritten | E-2/E-3 as hard prerequisites |
| Generalisation beyond the codes (biaxial, polygons) perceived as a code result | engineer trusts a number the code never defined | P-C5: declared rules only, reported as such in the output |
| Double counting (§5.10) | unconservative or wrong widths | state basis declared and checked |
| Benchmarks with national annex differences (UK NA in B-3, B-5) | false failures | each benchmark sheet records the NA and its NDPs; providers compared under that NA or the case is comparative |
| Discontinuous code formulas | flaky tolerances | branch tests on both sides (P-2) |
| Bar diameter now mandatory for crack checks | input files need updating | only when a crack check is requested; documented |
| Scope creep (restraint cracking, deflections) | delays | non-goals §1.3; separate roadmap if wanted |

---

## 11. Prompts

Format follows `handoff/PROMPT_FASE_44.md`. Replace `<…>` when scheduling. Every prompt ends with the two standing lines:

> In chat: italiano, solo misure, decisioni, blocchi di codice.
> **Istruzione permanente:** quando scrivo «Continua», riprendi esattamente dal punto in cui ti eri fermato, senza riassunti né ripetizioni.

### P-C0 — Sources, clause register, decisions

```
# GenSec — Phase C0 (crack control): sources, clause register, decisions

You are GenSec's lead developer. This phase writes NO code in src/.
Read first: roadmap/ROADMAP_CRACK_01.md (all), audit/20261117/ROADMAP_POST_REVIEW_02.md §1.0
(D1–D11), the last phase ledger and recap in handoff/, tests/review/README.md.

Binding: principles of ROADMAP_CRACK_01 §3. A source is cited only after reading it in session
(file, page, line). norms/ is untracked and holds protected texts: never commit them.

Items: C0-1 … C0-5 (ROADMAP_CRACK_01 §7, C0).
- C0-1: list what is in norms/ for each code of §4.1; declare missing texts as blockers.
- C0-2: write norms/CRACK_CLAUSES.md: per code, clause, formula as printed, symbols with units,
  NDP values, page. Confirm or correct every [source] mark of §4.1, quoting the page.
- C0-3: fill the benchmark register §8.3 with status and classification (validating only with
  complete inputs and derivation).
- C0-4: on main, run gensec on three SLS examples (rectangle, T, prestressed) and list which
  CrackState fields (§5.2) exist in today's SLS result and which are missing. Measure, don't infer.
- C0-5: present DC-1 … DC-14 with the measured gaps and a recommendation each. STOP for CP-0.

Deliverables: handoff/<NN>_0-GENSEC_LEDGER_<NN>.md, handoff/<NN>_1-…RECAP.md, norms/CRACK_CLAUSES.md,
updated §8.3 register (in the ledger). No commit of norms/. No push.
```

### P-ORACLE — Independent oracles (separate session, run before each provider phase)

```
# GenSec — independent crack-control oracles for <code>

You write test oracles. You must NOT open src/gensec/ (any file) in this session.
Inputs you may read: norms/CRACK_CLAUSES.md (section <code>), the normative text pages it cites,
the benchmark sheets listed in ROADMAP_CRACK_01 §8.3 for <code>, tests/review/oracles/ref_rc.py
(style only).

Write tests/review/oracles/ref_crack_<code>.py: plain Python, no gensec import, one function per
procedure of the code, scalar inputs (b, h, d, d', c, phi, As, As', M or sigma_s, material values,
declarations). Include a closed-form cracked transformed section for rectangles and T sections
so sigma_s and x can be computed independently. Every function docstring cites clause and page.

Then write tests (pytest, marker review) that check each oracle against every benchmark of the
register with complete inputs, with the tolerances of ROADMAP_CRACK_01 §8.4, and list the
benchmarks you could not use and why.
Stop-and-report if a benchmark disagrees with the clause as printed: never adjust the oracle to fit.
```

### P-C1 — CrackState

```
# GenSec — Phase C1 (crack control): CrackState (L1)

Read first: ROADMAP_CRACK_01 §2 (verify E-1…E-8 on main, stop if any is open), §3, §5.1, §5.2, §5.10,
§8.5 M-1…M-5; ledger of C0 (gap list C0-4).
Provenance: HEAD expected <sha>; worktree D:\<pNN>\wt on branch wip<NN>; baselines measured PRE
(full suite -n 8, fingerprints domain/datum/numeric, review selection).

Items C1-1 … C1-5. Constraints: no new solve, no change to L0 behaviour; L1 contains no normative
constant, clause or code name (grep gate). P-C6: 'uncracked' is a state with a margin, never a zero.
Tests: M-1…M-5 with closed-form oracles written in the test file (not from GenSec output);
basis-flag refusals.
Gates: fingerprints INERT; full suite POST 0 red; grep gate clean.
Deliverables: ledger, recap, tests. One item per commit. No push unless asked (never 9:00–18:00).
```

### P-C2 — Geometry toolkit

```
# GenSec — Phase C2 (crack control): geometry toolkit (L2)

Read first: ROADMAP_CRACK_01 §3 (P-C1, P-C5), §5.3, §8.5 G-1…G-5; ledger of C1.
Items C2-1 … C2-5. The toolkit cuts and measures; it never defines an effective area, a counted
bar set or an equivalent diameter (those are normative). Boundary conventions (closed sets) are
declared in docstrings and tested.
Tests: analytical oracles (rectangle, T, circle, annulus, L, polygon with hole); invariance under
translation, rotation (random angles, seeded), mirroring; zones from section_trave_getto*.
Measure performance on 1e4 fibres / 200 bars and record it.
Gates: grep for code names and for the constants 2.5, 3.4, 0.425, 1.3, 0.6 in the toolkit = empty;
fingerprints INERT; full suite POST 0 red.
```

### P-C3 — Slot, protocol, fictitious code

```
# GenSec — Phase C3 (crack control): slot, protocol, fictitious code

Read first: ROADMAP_CRACK_01 §5.4–§5.7, §8.6; materials/codes.py (slot inventory as unified by L-3);
the fictitious-code test of L-3.
Items C3-1 … C3-6. Name and shape of the slot follow L-3's conventions. The fictitious code and
annex live only in tests. The kernel loops over procedures and never asks for a code name.
Refusal matrix §8.6: one test per row that applies at this phase.
Stop for CP-1: present slot, protocol, envelope, CrackState and toolkit signatures for ratification
before any real provider is written.
Gates: grep of code names in solver/ empty; fingerprints INERT; full suite POST 0 red.
```

### P-C4 — NTC18 and EN 1992-1-1:2004 providers

```
# GenSec — Phase C4 (crack control): NTC 2018 and EN 1992-1-1:2004 providers

Precondition: P-ORACLE run for ntc18 and ec2-2004; oracles and their tests exist and are green on
the benchmarks. Read first: norms/CRACK_CLAUSES.md (ntc18, ec2-2004), ROADMAP_CRACK_01 §4.1, §5.4–
§5.7, §8.3–§8.6; the CP-1 decisions.
Items C4-1 … C4-6. Every constant and formula cites the clause read in session. NTC reuses EC2
procedures only by composition inside the NTC module, with NTC citations; the EC2 module never
names NTC. First release: uniaxial rectangular and T sections; everything else refused (DC-5/6).
Tests: provider vs oracle (1e-9), boundary branches on both sides, monotonicity P-1, units P-4,
refusals, published benchmarks with §8.4 tolerances; comparative sources reported separately.
Stop for CP-2 with a table: case, quantity, reference, GenSec, deviation, class.
Gates: fingerprints INERT; SLS stress verdicts of all examples unchanged; full suite POST 0 red.
```

### P-C5 — DIN NA

```
# GenSec — Phase C5 (crack control): DIN EN 1992-1-1/NA as a procedure-replacing annex

Precondition: DIN NA text in norms/ and in the clause register; P-ORACLE run for din-na.
Items C5-1 … C5-3. The annex replaces procedures (s_r,max, Tab. 7.2DE, eq. 7.7.1DE) and sets the
f_ct,eff bound; non-replaced procedures stay bit-identical to EC2 (P-5).
Acceptance: SF09 (validazione/casi/validanti/SOFiSTiK/SF09_…): As,min 6.93/10.39/4.04 cm2,
sigma_s limits 440.53/436.28 MPa, w_k 0.13 mm. The sigma_s 264.06 MPa of case IV is SOFiSTiK's own
section result: compare it as comparative only, with GenSec's cracked state, and report.
Gates as in C4.
```

### P-C6 — ACI 318-19 spacing

```
# GenSec — Phase C6 (crack control): ACI 318-19 §24.3 bar spacing

Precondition: ACI 318-19 Ch. 24 in norms/ and in the clause register; P-ORACLE run for aci318-19.
Items C6-1 … C6-3. The provider exposes only BarSpacing; asking for crack_width under ACI is a
named refusal. f_s from the state or 2/3 f_y is a declared choice (no default). Imperial formulas
implemented in SI with the conversion written next to the clause.
Contract test: no envelope field forces a width. Gates as in C4.
```

### P-C7 — Extensions (one prompt per item when scheduled)

```
# GenSec — Phase C7-<k> (crack control): <extension>

Read first: ROADMAP_CRACK_01 §7 C7, §5.10 (state basis), the relevant DC decision and its CP record.
Each extension: new declared rule or provider, its oracles (P-ORACLE), its refusals, its benchmarks.
Prestress (C7-1): ξ1 and Δσ_p from the ledger; tendon rows of the limits table; benchmark B-12.
Biaxial/non-rectangular (C7-2): only the rules ratified by the user, reported as GenSec rules (not
code results) in the output. MC2010 (C7-3): enforce the shrinkage basis rule. EN 2023 (C7-4): a new
provider, not an option of the 2004 one.
```

### P-C8 — IO, output, documentation, closure

```
# GenSec — Phase C8 (crack control): YAML, CLI/API, output, documentation, closure

Read first: ROADMAP_CRACK_01 §5.8, §5.9, §8.1 T7–T8, §9 CP-3/CP-4; Phase 48 decisions O-6, O-9, O-10.
Items C8-1 … C8-6. Present the YAML schema and output files for CP-3 before freezing them.
sls.crack_control is the third key of VALID_SLS_KEYS: every key refused by name when misspelled;
mutation sweep on the block: only named refusals. CLI and API through the shared pipeline; parity
test. Docs: theory page, yaml_reference section, every command executed.
Update validazione/ case sheets (Risultati GenSec) for every crack benchmark.
Then run P-REVIEW and triage findings. Stop for CP-4.
```

### P-REVIEW — Blind review of the crack module

```
# Blind review — GenSec crack control module

You review without access to the ledgers, recaps or roadmap. You receive: the repository at <sha>,
norms/CRACK_CLAUSES.md, the normative texts it cites, validazione/ benchmark sheets.
Find: formulas that differ from the printed clause; constants not cited; normative content in L1/L2;
code names in solver/; defaults or silent fallbacks; states accepted for the wrong basis (§5.10 of
the module's theory page); generalisations presented as code results; outputs that hide 'uncracked'
as zero; refusals that do not name the field. For each finding: file:line, clause, falsification test.
```

---

## 12. Appendix

### 12.1 Clause register template (`norms/CRACK_CLAUSES.md`)

```markdown
## <code> — <edition>
| Ref | Clause / page | Formula as printed | Symbols (unit) | NDP / value | Read on (date, file) |
|---|---|---|---|---|---|
| EC2-7.8 | §7.3.4(1), p. <n> | w_k = s_r,max (ε_sm − ε_cm) | … | — | … |
```

### 12.2 Benchmark sheet addition (in `validazione/` case files)

```markdown
## Parametri per GenSec (crack control)
- Code / annex / NDPs used by the source:
- State: combination kind, modulus basis, tension law, time basis
- Section and bars (diameters, covers, spacings)
- Declarations: w_max or class, load duration, bond, fct_eff basis
- Expected: quantity, value, unit, source page; class validating/comparative
```

### 12.3 Ledger skeleton per phase

1. Provenance and baselines (PRE measurements).
2. Sources read (file, page).
3. Items: PRE, change, POST, tests.
4. Fingerprints and SLS verdicts (INERT evidence).
5. Benchmarks: table with deviations and class.
6. Deviations from this roadmap, open points, decisions requested.
7. Gates.
