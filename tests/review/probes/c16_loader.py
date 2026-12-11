"""Pass 12 — coverage closure of io_yaml.py: every remaining loader refusal, each reached by one mutation of a
working document; the expectation is a refusal (ValueError / NotImplementedError) whose message names the key.
A mutation that does not change the text is reported as such (the replace target is asserted)."""
import sys, os, io, contextlib, warnings
warnings.simplefilter("ignore")
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, H); sys.path.insert(0, os.path.join(H, "..", "oracles"))
import gs
from closer import case, save
with contextlib.redirect_stdout(io.StringIO()):
    import q02_interval as Q, v05_deactivation as V5, v13_activate_bulk as V13, s03_moment_curvature as S
P = "c16_loader"
QY = Q.Y % {"wic": "false"}
VY = V5.Y
B13 = V13.Y(5.858e-4, -100.0, 0.0)
def m(base, old, new):
    assert old in base, f"mutation target not found: {old!r}"
    return base.replace(old, new, 1)
def ld(y): return gs.load(y)
def expect(label, y, kind="raises", key=None):
    def run():
        try: ld(y)
        except Exception as e:
            if key and key not in str(e): return f"{type(e).__name__} without '{key}': {str(e)[:160]}"
            raise
        return "accepted"
    case(P, label, run, kind)
conc_q = "conc: {type: concrete_ec2_gen1, enable_tension: false, fck: 40,"
# materials
expect("tension_fct declared with enable_tension false", m(QY, conc_q, "conc: {type: concrete_ec2_gen1, enable_tension: false, tension_fct: fctm, fck: 40,"))
expect("alpha_cc given by its clause name", m(VY, "long_term_reduction_factor: 0.85,", "alpha_cc: 0.85,"))
cust = "  conc: {type: concrete, code: custom, fck: 40.0, gamma_c: 1.5, long_term_reduction_factor: 0.85, n_parabola: 2.0, eps_c2: -0.002, eps_cu2: -0.0035, fctm: 0.0, Ec: 0.0, compression_pivot: %s}"
vline = next(l for l in VY.splitlines() if l.strip().startswith("conc:"))
expect("compression_pivot not a {eps_c, eps_cu} mapping", m(VY, vline, cust % "5"))
expect("compression_pivot with a non-numeric value", m(VY, vline, cust % "{eps_c: a, eps_cu: -0.0035}"))
# shapes
sec_v = VY[VY.index("section:"):VY.index("demands:")]
circ = "section:\n  shape: circle\n  params: {D: 400, %s}\n  bulk_material: conc\n  mesh_size: 20\n"
expect("circle with 'resolution' (retired key)", VY.replace(sec_v, circ % "resolution: 16"))
expect("circle without segments_per_quadrant", VY.replace(sec_v, circ % "mesh: 1").replace(", mesh: 1}", "}"))
# blocks that must be mappings
expect("zone_rheology not a mapping", m(QY, "zone_rheology:\n  base: {model: rheo, age: 28, curing: 3}", "zone_rheology: 5"))
expect("losses_models: 5 (truthy non-mapping) -> AttributeError in the schema-version check (note N7)", QY[:QY.index("losses_models:")] + "losses_models: 5\n" + QY[QY.index("zone_rheology:"):], "raises:AttributeError")
expect("losses_models: [] (falsy non-mapping) accepted as no model (note N7)", QY[:QY.index("losses_models:")] + "losses_models: []\n" + QY[QY.index("zone_rheology:"):].replace("zone_rheology:\n  base: {model: rheo, age: 28, curing: 3}\n", ""), "runs")
import gensec.io_yaml as IOY
case(P, "_parse_losses_models(5) directly -> refused (unreachable through load_yaml: the schema check crashes first)", lambda: IOY._parse_losses_models(5), "raises:ValueError")
expect("declared rules block not a mapping", m(QY, "    relaxation_reduction: 0.8", "    relaxation_reduction: 0.8\n    declared: 5"))
expect("declared rule spec not a mapping", m(QY, "    relaxation_reduction: 0.8", "    relaxation_reduction: 0.8\n    declared: {phi: 5}"))
expect("declared rule without value", m(QY, "    relaxation_reduction: 0.8", "    relaxation_reduction: 0.8\n    declared: {phi: {source: report}}"))
expect("declared rule table with one pair", m(QY, "    relaxation_reduction: 0.8", "    relaxation_reduction: 0.8\n    declared: {phi: {value: [[28, 2.0]], source: report}}"))
expect("declared rule table with non-increasing ages", m(QY, "    relaxation_reduction: 0.8", "    relaxation_reduction: 0.8\n    declared: {phi: {value: [[28, 2.0], [7, 2.5]], source: report}}"))
# section elements
expect("biaxial section, a rebar layer of several bars without x", m(S.Y, "  rebars:\n", "  n_fibers_x: 20\n  rebars:\n    - {name: L, y: 450, n_bars: 3, diameter: 16, material: steel, embedded: true}\n"))
expect("tendon with the retired 'system' key", m(QY, "eps_pe: 0.0, bonded: true, embedded: true}", "eps_pe: 0.0, bonded: true, embedded: true, system: post}"))
expect("two tendons with the same name", m(QY, "    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}",
                                         "    - {name: P1, y: 150, x: 150, Ap: 1000, material: strand, eps_pe: 0.0, bonded: true, embedded: true}\n    - {name: P1, y: 100, x: 150, Ap: 500, material: strand, eps_pe: 0.0, bonded: true, embedded: true}"))
expect("rebar and tendon with the same name", m(VY, "    - {name: A4, x: 250, y: 250, diameter: 20, material: steel, embedded: true}", "    - {name: A4, x: 250, y: 250, diameter: 20, material: steel, embedded: true}\n  tendons:\n    - {name: A1, y: 150, x: 150, Ap: 100, material: steel, eps_pe: 0.0, bonded: true, embedded: true}"))
# demands
expect("demand entry not a mapping", m(VY, "  - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, My_kNm: 0.0}", "  - 5"))
expect("demand with both M_kNm and Mx_kNm", m(VY, "  - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, My_kNm: 0.0}", "  - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, M_kNm: 1.0, My_kNm: 0.0}"))
expect("demand without any component", m(VY, "  - {name: Q, N_kN: -300.0, Mx_kNm: 0.0, My_kNm: 0.0}", "  - {name: Q}"))
# sls blocks
expect("sls block not a mapping", m(VY, "    sls:\n      moduli: {base: 30000.0}\n      limits: {kind: characteristic, fyk: 500.0, decompression: false}", "    sls: 5"))
expect("sls moduli not a mapping", m(VY, "      moduli: {base: 30000.0}", "      moduli: 5"))
expect("sls limits not a mapping", m(VY, "      limits: {kind: characteristic, fyk: 500.0, decompression: false}", "      limits: 5"))
expect("sls limits overrides not a mapping", m(VY, "decompression: false}", "decompression: false, overrides: 5}"))
expect("sls limits with no code anywhere (materials declare code: custom themselves)", m(m(m(VY, "code: ec2\n", ""), "conc: {type: concrete,", "conc: {type: concrete, code: custom, compression_pivot: none,"), "steel: {type: steel,", "steel: {type: steel, code: custom,"))
expect("sls limits under a code with no limit provider", m(VY, "decompression: false}", "decompression: false, code: aci318}"))
# combinations
cS = VY[VY.index("combinations:"):]
expect("combination with neither components nor stages", VY.replace(cS, "combinations:\n  - name: X\n"))
expect("component combination with prestress_actions", VY.replace(cS, "combinations:\n  - name: X\n    components: [{ref: G, factor: 1.0}]\n    prestress_actions: [{P_kN: 100.0, x: 150, y: 150}]\n"))
expect("component combination with section_ops", VY.replace(cS, "combinations:\n  - name: X\n    components: [{ref: G, factor: 1.0}]\n    section_ops: {deactivate: [A1]}\n"))
expect("staged combination with prestress_actions at combination level", m(VY, "  - name: S\n    stages:", "  - name: S\n    prestress_actions: [{P_kN: 100.0, x: 150, y: 150}]\n    stages:"))
expect("staged combination with time at combination level", m(VY, "  - name: S\n    stages:", "  - name: S\n    time: 5\n    stages:"))
expect("stage time not a number", m(VY, "      - name: loaded\n", "      - name: loaded\n        time: abc\n"))
expect("stage time negative", m(VY, "      - name: loaded\n", "      - name: loaded\n        time: -1\n"))
expect("stage times decreasing", m(m(VY, "      - name: loaded\n", "      - name: loaded\n        time: 10\n"), "      - name: bars_removed\n", "      - name: bars_removed\n        time: 5\n"))
expect("prestress action without P, P_kN or sigma_p0 + Ap", m(VY, "      - name: more_load\n", "      - name: more_load\n        prestress_actions: [{x: 150, y: 150}]\n"))
expect("prestress action referring to an unknown tendon name", m(QY, "    components: []", "    components: []") if False else
       m(VY, "      - name: more_load\n", "      - name: more_load\n        prestress_actions: [{ref: PX, P_kN: 100.0}]\n"))
# section_ops
expect("section_ops not a mapping", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: 5"))
expect("section_ops deactivate not a list", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: {deactivate: A1}"))
expect("section_ops eps_override not a mapping", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: {eps_override: 5}"))
expect("section_ops release not a bool", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: {deactivate: [A1], release: maybe}"))
expect("section_ops deactivate_bulk", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: {deactivate_bulk: [1]}"), "raises:NotImplementedError")
expect("section_ops element id given as a bool", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: {deactivate: [true]}"))
expect("section_ops element id out of range", m(VY, "section_ops: {deactivate: [A1, A2, A3, A4]}", "section_ops: {deactivate: [99]}"))
ab = "section_ops: {activate_bulk: {topping: {eps0: 0.0005858, chi_x: 0.0, chi_y: 0.0}}}"
expect("activate_bulk empty", m(B13, ab, "section_ops: {activate_bulk: {}}"))
expect("activate_bulk of the base zone", m(B13, ab, ab.replace("activate_bulk: {topping:", "activate_bulk: {base:")))
expect("activate_bulk of the same zone twice (by name and by index)", m(B13, ab, "section_ops: {activate_bulk: {topping: {eps0: 0.0005858, chi_x: 0.0, chi_y: 0.0}, 1: {eps0: 0.0, chi_x: 0.0, chi_y: 0.0}}}"))
QS = QY[:QY.index("construction_history:")] + "combinations:\n  - name: S\n    stages:\n      - name: a\n        components: [{ref: G, factor: 1.0}]\n        prestress_actions: [{ref: P1, P_kN: 1300.0}]\n      - name: b\n        components: []\n        section_ops: {eps_override: {P1: 0.005}}\n"
expect("staged combination: action at stage a, eps_override at stage b on the same tendon -> accepted (R-56: counted twice)", QS, "runs")
QS2 = QS.replace("      - name: b\n        components: []\n", "      - name: b\n        components: []\n        prestress_actions: [{ref: P1, P_kN: -1300.0}]\n")
expect("staged combination: the cancelling action by ref at stage b is refused (R-56)", QS2)
expect("materials entry not a mapping -> AttributeError instead of a message (note N7)", m(VY, "  steel: {type: steel, fyk: 500.0, gamma_s: 1.15, Es: 200000.0, k_hardening: 1.0, eps_su: 0.01, eps_uk: 0.01, works_in_compression: true}", "  steel: 5"), "raises:AttributeError")
expect("envelope member not a mapping -> TypeError instead of a message (note N7)", VY + "envelopes:\n  - name: E\n    members:\n      - 5\n", "raises:TypeError")
# envelopes
expect("envelope member with both ref and inline components", VY + "envelopes:\n  - name: E\n    members:\n      - {ref: G, N_kN: 1.0}\n")
save(P)
