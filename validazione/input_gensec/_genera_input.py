"""Genera gli input GenSec (YAML) dei casi validanti confrontabili oggi.

Uso (dalla radice del repository):  uv run python validazione/input_gensec/_genera_input.py
Ogni valore deriva dalla scheda md del caso (casi/validanti/...) o dal PDF citato
nell'intestazione del file generato. Unita' GenSec: mm, MPa, kN, kNm.
"""
import math
import os
import yaml

OUT = os.path.dirname(os.path.abspath(__file__))
IN = 25.4                      # mm
IN2 = IN * IN                  # mm2
PSI = 0.00689476               # MPa
ES_ACI = 29000e3 * PSI         # 199 948 MPa (29 000 ksi)
AS_BAR = {5: 0.31, 6: 0.44, 8: 0.79, 9: 1.00, 10: 1.27}   # in2, ASTM A615

# Output ridotto: i confronti usano lo script confronta.py, non i grafici.
OUTPUT_LIGHT = {"generate_moment_curvature": False,
                "generate_polar_ductility": False,
                "generate_3d_moment_curvature": False}


def r(v, n=4):
    return float(round(v, n))


def beta1(fc_psi):
    """ACI 318-19 Tab. 22.2.2.4.3."""
    return max(0.65, min(0.85, 0.85 - 0.05 * (fc_psi - 4000) / 1000))


def whitney(fc_psi):
    """Stress block ACI come legame tabulato (vedi GUIDA_COMPARAZIONE.md 3.4)."""
    fc = fc_psi * PSI
    e0 = -(1 - beta1(fc_psi)) * 0.003
    return {"type": "tabulated", "name": f"whitney_b1_{beta1(fc_psi):.2f}",
            "strains": [-0.003, r(e0, 7), r(e0 + 1e-7, 7), 0.0, 1.0],
            "stresses": [r(-0.85 * fc), r(-0.85 * fc), 0.0, 0.0, 0.0],
            "compression_pivot": "none"}


def aci_steel(fy_psi):
    # eps_su grande: i punti si ottengono per integrazione sul piano, non dall'inviluppo.
    return {"type": "steel", "fyk": r(fy_psi * PSI), "gamma_s": 1.0, "Es": r(ES_ACI, 1),
            "k_hardening": 1.0, "eps_su": 0.2, "works_in_compression": True}


def ec2_concrete(fck):
    return {"type": "concrete_ec2_gen1_custom", "fck": fck, "gamma_c": 1.5,
            "long_term_reduction_factor": 0.85, "n_parabola": 2.0,
            "eps_c2": -0.002, "eps_cu2": -0.0035, "fct": 0.0, "Ec": 0.0}


def din_b500a(inclined):
    # DIN EN 1992-1-1/NA Fig. 3.8: ramo inclinato fino a ftk,cal = 525 MPa a eps_ud = 25 per mille.
    return {"type": "steel", "fyk": 500.0, "gamma_s": 1.15, "Es": 200000.0,
            "k_hardening": 1.05 if inclined else 1.0, "eps_su": 0.025,
            "works_in_compression": True}


def elastic(E, name):
    return {"type": "tabulated", "name": name, "strains": [-1.0, 1.0],
            "stresses": [-E, E]}


def bar(x, y, As, mat="s", **kw):
    d = {"x": r(x, 3), "y": r(y, 3), "As": r(As, 3), "material": mat}
    d.update(kw)
    return d


def write(name, header, model):
    path = os.path.join(OUT, name)
    with open(path, "w", encoding="utf-8") as f:
        f.write("".join(f"# {l}\n" if l else "#\n" for l in header.strip().splitlines()))
        f.write("\n")
        f.write(yaml.safe_dump(model, sort_keys=False, default_flow_style=None,
                               allow_unicode=True, width=110))
    print("scritto", path)


def aci_model(mat_c, mat_s, section, note_demand="sezione scarica: i punti sono nello script"):
    return {"code": "custom",
            "materials": {"c": mat_c, "s": mat_s},
            "section": section,
            "demands": [{"name": "D0", "N_kN": 0.0, "Mx_kNm": 0.0, "My_kNm": 0.0}],
            "output": dict(OUTPUT_LIGHT)}


# --------------------------------------------------------------------------- StructurePoint
def sp_square(fname, title, fy_psi):
    H = 16 * IN
    xs = [2.5 * IN + k * (11 * IN) / 3 for k in range(4)]     # 4 barre per lato, copriferro 2.5 in
    rb = [bar(x, 2.5 * IN, AS_BAR[9] * IN2) for x in xs] + \
         [bar(x, H - 2.5 * IN, AS_BAR[9] * IN2) for x in xs]
    sec = {"B": r(H), "H": r(H), "bulk_material": "c", "n_fibers_y": 200, "rebars": rb}
    write(fname, f"""{title}
Fonte: casi/validanti/StructurePoint/{fname[:-5]}.md e PDF in fonti/validanti/02_StructurePoint_spColumn/
Modello: ACI 318-19 nominale, stress block di Whitney tabulato (beta1 = {beta1(5000):.2f}), code: custom.
f'c = 5000 psi, fy = {fy_psi/1000:g} ksi, Es = 29 000 ksi; 4 #9 sopra + 4 #9 sotto, copriferro al baricentro 2.5 in.
x delle barre ricostruite con passo uniforme (ininfluente per la flessione attorno a x).
Confronto: python validazione/input_gensec/confronta.py {fname[:4]}  (integrazione sul piano, GUIDA 4.1).
Lembo compresso in alto = Mx < 0 in GenSec; il confronto usa |Mx|.""",
          aci_model(whitney(5000), aci_steel(fy_psi), sec))


def sp03():
    D = 20 * IN
    R = 7.36 * IN          # da d1 = 2.64 in: R = 10 - 2.64
    rb = [bar(D / 2 + R * math.cos(math.radians(90 + 45 * k)),
              D / 2 + R * math.sin(math.radians(90 + 45 * k)), AS_BAR[10] * IN2) for k in range(8)]
    sec = {"shape": "circle", "params": {"D": r(D), "segments_per_quadrant": 64},
           "bulk_material": "c", "mesh_size": 4.0, "rebars": rb}
    write("SP03.yaml", """SP03 - pilastro circolare con spirale, P-M (ACI 318-19)
Fonte: casi/validanti/StructurePoint/SP03_PM_pilastro_circolare_spirale.md
D = 20 in, 8 #10 su R = 7.36 in (dedotto da d1 = 2.64 in; verifica: d2 = 10 - 7.36 cos45 = 4.80 in, rif. 4.79),
una barra in sommita' (angolo 90 gradi) e passo 45 gradi. f'c = 5000 psi (beta1 0.80), fy = 60 ksi.
Cerchio poligonale a 256 lati: area 0.01 % sotto pi D^2/4 (trascurabile).
Spirale: phi = 0.75 nei punti in compressione (lo script lo applica).""",
          aci_model(whitney(5000), aci_steel(60000), sec))


def sp04():
    # Polilinea in pollici, ala (muro di sostegno) in alto: y = 398 - d.
    ext = [(58, 0), (82, 0), (82, 24), (77, 24), (77, 384), (140, 384), (140, 398),
           (0, 398), (0, 384), (63, 384), (63, 24), (58, 24)]
    rb = []
    for d in (2.5, 11.5):                                    # strati 1-2: 12 #8 sull'ala
        rb += [bar((70 + (k - 5.5) * 12) * IN, (398 - d) * IN, AS_BAR[8] * IN2) for k in range(12)]
    for j in range(30):                                      # strati 3-32: 2 #5 nell'anima
        d = 20 + 12 * j
        rb += [bar((70 + s * 4.69) * IN, (398 - d) * IN, AS_BAR[5] * IN2) for s in (-1, 1)]
    for d, xs in ((376.5, (-9.5, 0, 9.5)), (386.0, (-9.5, 9.5)), (395.5, (-9.5, 0, 9.5))):
        rb += [bar((70 + x) * IN, (398 - d) * IN, AS_BAR[8] * IN2) for x in xs]
    sec = {"shape": "custom", "params": {"exterior": [[r(x * IN), r(y * IN)] for x, y in ext]},
           "bulk_material": "c", "mesh_size": 12.7, "rebars": rb}
    write("SP04.yaml", """SP04 - setto a T con elemento di bordo (barbell), P-M (ACI 318-19)
Fonte: casi/validanti/StructurePoint/SP04_PM_setto_barbell_asimmetrico.md, PDF Tab. 1-2 e Fig. 1.
Ala 140 x 14 in in alto, anima 14 x 360 in, pilastro 24 x 24 in in basso; ala, anima e pilastro
centrati sullo stesso asse (Fig. 1). Armatura INIZIALE usata dal calcolo del PDF (Ast = 43.88 in2):
24 #8 ala + 60 #5 anima + 8 #8 pilastro; quella "final" della figura NON e' quella del calcolo.
Posizione trasversale delle barre: ipotesi (ininfluente per la flessione attorno a x).
Momenti riferiti al baricentro geometrico (PDF: x = 160.22 in dal lembo dell'ala) = riferimento GenSec.
"-Y" del PDF = ala compressa = Mx < 0 in GenSec; "+Y" = pilastro compresso = Mx > 0.
f'c = 4000 psi (beta1 0.85), fy = 60 ksi.""",
          aci_model(whitney(4000), aci_steel(60000), sec))


def sp05():
    B, H = 16 * IN, 20 * IN
    pts = [(-5.5, -7.5), (-5.5, -2.5), (-5.5, 2.5), (-5.5, 7.5), (0, -7.5), (0, 7.5),
           (5.5, -7.5), (5.5, -2.5), (5.5, 2.5), (5.5, 7.5)]         # PDF Tabella 1, strati 1-10
    rb = [bar(B / 2 + x * IN, H / 2 + y * IN, AS_BAR[8] * IN2, name=f"L{i+1}") for i, (x, y) in enumerate(pts)]
    sec = {"B": r(B), "H": r(H), "bulk_material": "c", "n_fibers_y": 200, "rebars": rb}
    write("SP05.yaml", """SP05 - pilastro rettangolare in flessione deviata (ACI 318-19), caso Pincheira
Fonte: casi/validanti/StructurePoint/SP05_biassiale_rettangolare_Pincheira.md; coordinate barre dalla
Tabella 1 del PDF (bracci x, y dal baricentro). 16 (x) x 20 (y) in, 10 #8. f'c = 6000 psi (beta1 0.75), fy 60 ksi.
Piano imposto: c = 12.50 in, alpha = 43.9 gradi (vedi confronta.py). Riferimento nominale.""",
          aci_model(whitney(6000), aci_steel(60000), sec))


def sp06():
    H = 16 * IN
    pts = [(5.6, 5.6), (0, 5.6), (-5.6, 5.6), (-5.6, 0), (-5.6, -5.6), (0, -5.6), (5.6, -5.6), (5.6, 0)]
    rb = [bar(H / 2 + x * IN, H / 2 + y * IN, AS_BAR[8] * IN2, name=f"B{i+1}") for i, (x, y) in enumerate(pts)]
    sec = {"B": r(H), "H": r(H), "bulk_material": "c", "n_fibers_y": 200, "rebars": rb}
    write("SP06.yaml", """SP06 - pilastro quadrato in flessione deviata (ACI 318-19), esempio Wight
Fonte: casi/validanti/StructurePoint/SP06_biassiale_quadrato_Wight.md; coordinate dalla Tabella del PDF.
16 x 16 in, 8 #8 a +-5.6 in. f'c = 4000 psi (beta1 0.85), fy 60 ksi.
Piano imposto: c = 12.66 in, alpha = 30 gradi. Riferimento fattorizzato con phi = 0.65.""",
          aci_model(whitney(4000), aci_steel(60000), sec))


def sp07():
    D = 16 * IN
    # Tabella 1 del PDF con bracci x e y SCAMBIATI: solo cosi' le somme danno Mny = 110.87 e Mnx = 93.51.
    pts = [(0, 5.25), (-4.55, 2.63), (-4.55, -2.63), (0, -5.25), (4.55, -2.63), (4.55, 2.63)]
    rb = [bar(D / 2 + x * IN, D / 2 + y * IN, AS_BAR[6] * IN2, name=f"B{i+1}") for i, (x, y) in enumerate(pts)]
    sec = {"shape": "circle", "params": {"D": r(D), "segments_per_quadrant": 64},
           "bulk_material": "c", "mesh_size": 4.0, "rebars": rb}
    write("SP07.yaml", """SP07 - pilastro circolare con spirale in flessione deviata (ACI 318-19)
Fonte: casi/validanti/StructurePoint/SP07_biassiale_circolare_spirale.md; coordinate dalla Tabella del PDF
(R = 5.25 in = 8 - 2.0 copriferro - 0.375 spirale - 0.375 meta' #6). 6 #6. f'c = 5000 psi (beta1 0.80), fy 60 ksi.
ATTENZIONE: nella Tabella 1 del PDF i bracci x e y delle barre sono scambiati. Coordinate qui usate
(x, y) = (0, 5.25), (-4.55, 2.63), ... : sono le uniche che riproducono le somme del PDF
(Mny = 110.87, Mnx = 93.51 kip-ft) e le d delle barre con la normale (sin 50, cos 50), la stessa
convenzione di SP05 e SP06. Piano imposto: c = 10.05 in. Riferimento con phi = 0.75.""",
          aci_model(whitney(5000), aci_steel(60000), sec))


def sp08():
    ext = [(0, 0), (96, 0), (96, 248), (0, 248), (0, 240), (88, 240), (88, 8), (0, 8)]
    xs = [4 + k * 88 / 7 for k in range(8)]
    rb = [bar(x * IN, 4 * IN, AS_BAR[5] * IN2) for x in xs]                       # barre 1-8
    rb += [bar(92 * IN, (4 + k * 240 / 21) * IN, AS_BAR[5] * IN2) for k in range(1, 21)]  # 9-28
    rb += [bar(x * IN, 244 * IN, AS_BAR[5] * IN2) for x in reversed(xs)]          # 29-36
    sec = {"shape": "custom", "params": {"exterior": [[r(x * IN), r(y * IN)] for x, y in ext]},
           "bulk_material": "c", "mesh_size": 12.7, "rebars": rb}
    write("SP08.yaml", """SP08 - parete a C in flessione deviata (ACI 318-19)
Fonte: casi/validanti/StructurePoint/SP08_biassiale_parete_C.md; geometria dalla Fig. 1 del PDF
(96 x 248 in, spessore 8 in, anima a destra), barre dalla Tabella 1 (36 #5 a meta' spessore:
8 per ala con passo 88/7 in, 20 in anima con passo 240/21 in). Verificato: area compressa del
blocco = 636.9 in2 (PDF 637.12); d29 = 5.40 e d1 = 201.6 in (PDF 5.40 e 201.56).
f'c = 4000 psi (beta1 0.85), fy 60 ksi. Piano: c = 36.12 in, compressione verso l'angolo in alto a destra,
normale (cos30, sin30). phi = 0.90 (eps_t = 0.01374).""",
          aci_model(whitney(4000), aci_steel(60000), sec))


# --------------------------------------------------------------------------- SOFiSTiK (EC2 / DIN NA)
def sf_rc(fname, title, fck, inclined, section, demand, note):
    model = {"code": "ec2",
             "materials": {"c": ec2_concrete(fck), "s": din_b500a(inclined)},
             "section": section,
             "demands": [demand],
             "output": dict(OUTPUT_LIGHT, eta_2D=True)}
    write(fname, f"""{title}
Fonte: casi/validanti/SOFiSTiK/{note}
Modello (PDF, "Design Process"): DIN EN 1992-1-1/NA, alpha_cc = 0.85, gamma_c = 1.5, gamma_s = 1.15,
parabola-rettangolo (eps_c2 = -2, eps_cu2 = -3.5 per mille), B500A con ramo {'INCLINATO (ftk,cal = 525 MPa, k = 1.05)' if inclined else 'ORIZZONTALE'},
eps_ud = 25 per mille. Problema di progetto invertito: armatura = As di SOFiSTiK, atteso eta ~ 1.00
(con l'As degli abachi lo scarto atteso e' entro il 3 %, GUIDA 4.4). embedded: default (true);
il PDF non dice se l'area delle barre e' dedotta: ripetere con embedded: false e riportarlo.""", model)


def sofistik():
    sf_rc("SF01.yaml", "SF01 - DCE-EN1 soletta in flessione", 25.0, True,
          {"B": 1000.0, "H": 200.0, "bulk_material": "c", "n_fibers_y": 40,
           "rebars": [bar(500, 30, 333.4)]},
          {"name": "mEd", "N_kN": 0.0, "Mx_kNm": -25.0, "My_kNm": 0.0},
          "SF01_DCE-EN1_soletta_flessione.md. b = 1 m, d = 170 mm, as1 = 3.334 cm2/m (abachi 3.328-3.334).\n"
          "Momento che tende il lembo inferiore = Mx < 0 in GenSec.")
    sf_rc("SF02.yaml", "SF02 - DCE-EN2 rettangolo a doppia armatura", 20.0, True,
          {"B": 250.0, "H": 400.0, "bulk_material": "c", "n_fibers_y": 80,
           "rebars": [bar(125, 50, 1073.0), bar(125, 350, 247.0)]},
          {"name": "MEd", "N_kN": 0.0, "Mx_kNm": -135.0, "My_kNm": 0.0},
          "SF02_DCE-EN2_rettangolo_flessione_doppia_armatura.md. As1 = 10.73, As2 = 2.47 cm2 (SOFiSTiK).")
    sf_rc("SF03.yaml", "SF03 - DCE-EN3 sezione a T", 20.0, True,
          {"shape": "tee", "params": {"bf": 2580.0, "hf": 180.0, "bw": 300.0, "hw": 470.0},
           "bulk_material": "c", "mesh_size": 10.0, "rebars": [bar(1290, 50, 1590.0)]},
          {"name": "MEd", "N_kN": 0.0, "Mx_kNm": -425.0, "My_kNm": 0.0},
          "SF03_DCE-EN3_sezione_T_flessione.md. beff = 2580, hf = 180, bw = 300, h = 650, d = 600; As1 = 15.90 cm2.\n"
          "Ala compressa in alto = Mx < 0.")
    sf_rc("SF04.yaml", "SF04 - DCE-EN4 rettangolo in pressoflessione", 30.0, False,
          {"B": 300.0, "H": 500.0, "bulk_material": "c", "n_fibers_y": 100,
           "rebars": [bar(150, 50, 1751.5), bar(150, 450, 1751.5)]},
          {"name": "NM_Ed", "N_kN": -1785.0, "Mx_kNm": -382.0, "My_kNm": 0.0},
          "SF04_DCE-EN4_rettangolo_pressoflessione.md. As,tot = 35.03 cm2 simmetrica (abaco: 35.19).")
    a = 11590.0 / 4
    sf_rc("SF05.yaml", "SF05 - DCE-EN5 rettangolo in pressoflessione deviata", 35.0, True,
          {"B": 400.0, "H": 500.0, "bulk_material": "c", "n_fibers_y": 100,
           "rebars": [bar(50, 50, a), bar(350, 50, a), bar(50, 450, a), bar(350, 450, a)]},
          {"name": "NM_Ed", "N_kN": -1600.0, "Mx_kNm": 500.0, "My_kNm": 450.0},
          "SF05_DCE-EN5_rettangolo_pressoflessione_deviata.md. As,tot = 115.9 cm2 agli spigoli (abaco 113.1).\n"
          "C35/45: il PDF scrive 'fck = 30' ma calcola con 35 (refuso della fonte).\n"
          "MEdy (asse orizzontale, leva su h = 500) -> Mx; MEdz -> My. Segni ininfluenti (sezione bisimmetrica).")


def sf20():
    model = {"code": "custom",
             "materials": {"c": dict(elastic(30000.0, "lineare_E30000"), compression_pivot="none")},
             "section": {"shape": "tee", "params": {"bf": 90.0, "hf": 40.0, "bw": 15.0, "hw": 160.0},
                         "bulk_material": "c", "mesh_size": 1.0, "rebars": []},
             "demands": [{"name": "Mz100", "N_kN": 0.0, "Mx_kNm": 100.0, "My_kNm": 0.0}],
             "output": dict(OUTPUT_LIGHT)}
    write("SF20.yaml", """SF20 - BE5 tensioni elastiche in sezione a T
Fonte: casi/validanti/SOFiSTiK/SF20_BE5_tensioni_elastiche_sezione_T.md
T: ala 90 x 40, anima 15 x 160 (h = 200, baricentro a 60 dal lembo superiore, I = 2000 cm4).
Legame lineare E = 30 000 MPa (tabulato simmetrico). M = 100 kNm che tende l'ala: Mx > 0 in GenSec.
Atteso: +300 MPa al lembo superiore, -700 MPa all'inferiore (lineari: estrapolare al lembo, confronta.py).""",
          model)


def sf12():
    z = 390.1                    # mm, cavo sotto il baricentro lordo in mezzeria (PDF: z_cp = 0.3901 m)
    yt = 500.0 - z
    hole = [[r(500 + 48.5 * math.cos(2 * math.pi * k / 128)), r(yt + 48.5 * math.sin(2 * math.pi * k / 128))]
            for k in range(128)]
    conc = dict(elastic(34000.0, "cls_E34000"), compression_pivot="none")
    m0 = {"code": "custom", "materials": {"c": conc},
          "section": {"shape": "custom",
                      "params": {"exterior": [[0, 0], [1000, 0], [1000, 1000], [0, 1000]], "holes": [hole]},
                      "bulk_material": "c", "mesh_size": 5.0, "rebars": []},
          "demands": [{"name": "I_P_cs0", "N_kN": -3653.0, "Mx_kNm": 1435.91, "My_kNm": 0.0},
                      {"name": "II_PG_cs0", "N_kN": -3653.0, "Mx_kNm": 185.91, "My_kNm": 0.0}],
          "output": dict(OUTPUT_LIGHT)}
    write("SF12_cs0.yaml", """SF12 - DCE-EN17 tensioni in sezione precompressa, fase 0 (prima dell'iniezione)
Fonte: casi/validanti/SOFiSTiK/SF12_DCE-EN17_tensioni_cap_rettangolare.md e PDF pp. 6-8.
Sezione netta: 1000 x 1000 con foro della guaina Phi 97 al livello del cavo (z_cp = 390.1 mm sotto il
baricentro lordo); cls lineare Ecm = 34 000 MPa. Np = -3653.0 kN.
Mx = |My| di SOFiSTiK (momento riferito al baricentro NETTO, che e' anche il riferimento GenSec:
centroide del poligono con foro). Compressione al lembo inferiore = Mx > 0.
Atteso sigma_c al lembo inferiore: caso I -12.47 MPa, caso II -4.82 MPa.""", m0)
    m1 = {"code": "custom",
          "materials": {"c": conc, "p": elastic(195000.0, "cavo_E195000")},
          "section": {"B": 1000.0, "H": 1000.0, "bulk_material": "c", "n_fibers_y": 200,
                      "rebars": [bar(500, yt, 2850.0, mat="p")]},
          "demands": [{"name": "III_P_cs1", "N_kN": -3653.0, "Mx_kNm": r(3653.0 * z / 1000, 2), "My_kNm": 0.0},
                      {"name": "IV_PG_cs1", "N_kN": -3653.0, "Mx_kNm": r(3653.0 * z / 1000 - 1250, 2), "My_kNm": 0.0}],
          "output": dict(OUTPUT_LIGHT)}
    write("SF12_cs1.yaml", """SF12 - DCE-EN17 tensioni in sezione precompressa, fase 1 (dopo l'iniezione)
Sezione ideale: lorda 1000 x 1000 + cavo aderente Ap = 28.5 cm2 (Ep = 195 000) a 109.9 mm dal fondo,
embedded: true -> contributo (alpha_E - 1) Ap, come Ade = 1.013 m2 del PDF.
Momenti riferiti al baricentro LORDO (riferimento GenSec): Mx = Np z_cp (+ Mg), equivalente ai
-1406.11 / -156.11 kNm di SOFiSTiK riferiti al baricentro ideale.
Atteso sigma_c al lembo inferiore: caso III -11.76 MPa, caso IV -4.51 MPa.""", m1)


if __name__ == "__main__":
    sp_square("SP01.yaml", "SP01 - pilastro quadrato staffato, P-M (ACI 318-19), Wight Ex. 11-1", 60000)
    sp_square("SP02.yaml", "SP02 - pilastro quadrato con barre ad alta resistenza fy = 80 ksi, P-M (ACI 318-19)", 80000)
    sp03(); sp04(); sp05(); sp06(); sp07(); sp08()
    sofistik(); sf20(); sf12()
