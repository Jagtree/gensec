# Guida alla comparazione e all'uso dei casi di validazione GenSec

Questa guida spiega **come usare i casi di `casi/` per validare GenSec**: quali casi si possono confrontare oggi, come tradurre gli input nel formato GenSec, quale grandezza estrarre, con quale tolleranza e come registrare l'esito.
Il `README.md` è l'indice; questa guida è il metodo.

Stato del codice a cui si riferisce: branch `claude_remerge`, dicembre 2026 (REVIEW_02, fasi 42–44).
Le affermazioni marcate **[verificato]** sono state controllate eseguendo GenSec; quelle marcate **[da verificare]** sono deduzioni dal codice o dalla documentazione, non ancora provate.

---

## 1. Regole di base

1. **Solo i casi in `casi/validanti/` decidono l'esito della validazione.** I casi in `casi/comparativi/` servono come controllo incrociato e si riportano a parte (§9); non sono mai un criterio di accettazione.
2. **Confrontare lo stesso modello.** Prima di confrontare un numero bisogna avere lo stesso legame costitutivo, le stesse deformazioni limite, gli stessi coefficienti parziali e lo stesso trattamento dell'area delle barre. Uno scarto che nasce da un modello diverso non dice nulla su GenSec.
3. **Due livelli di controllo per ogni caso:**
   - **L1, contro il documento.** Il valore di riferimento del caso, con la tolleranza del §5.
   - **L2, contro un oracolo indipendente con il modello identico a GenSec.** Ad esempio `tests/review/oracles/ref_rc.py` oppure l'integrazione sul piano di deformazione (§4.1), con tolleranza stretta (≤ 0.3 %).

   L1 dice che GenSec riproduce la letteratura; L2 dice che lo scarto di L1 è spiegato solo dalla differenza di modello. `test_O01_published_benchmarks.py` è già costruito così.
4. **Mai allargare una tolleranza per far passare un caso.** Uno scarto fuori tolleranza si spiega (modello diverso, refuso della fonte, risoluzione) e la spiegazione si scrive nella scheda del caso.
5. **Ogni esito è riproducibile.** Si registrano commit, YAML e script (§7).

---

## 2. Cosa si può confrontare oggi

GenSec oggi copre: integrazione a fibre in N-Mx-My, domini e η, legami EC2/NTC e tabulati, acciaio da armatura e strutturale (senza taglio), precompressione aderente e non aderente, fasi costruttive, perdite (viscosità e ritiro EC2/NTC, rilassamento EC2), tensioni in esercizio, momento-curvatura e duttilità.
Non ha: taglio e torsione, ampiezza delle fessure, fatica, frecce di elemento, verifiche di stabilità, analisi termica e legami in temperatura (previsti nel futuro ramo del motore termico), coefficiente φ ACI e stress block ACI nativo.

### 2.1 Casi validanti

| Caso | Applicabilità | Cosa confrontare | Note |
|---|---|---|---|
| SP01, SP02, SP03, SP04 | **Sì** | Pn, Mn nominali ai punti di controllo | ACI: legame tabulato "Whitney" (§3.4) e integrazione sul piano (§4.1). SP01 **[verificato]**, §8 |
| SP05, SP06, SP07, SP08 | **Sì** | Pn, Mnx, Mny per (c, α) assegnati | Caso ideale per l'integrazione sul piano (§4.1). SP07: il PDF scambia i bracci x e y delle barre (vedi scheda) |
| SF01, SF02, SF03, SF04, SF05 | **Sì, invertendo** | M_Rd (o η) con l'armatura del riferimento | Sono problemi di progetto: GenSec verifica, quindi si inserisce As del riferimento e ci si aspetta η ≈ 1 (§4.4). Riferimento da abachi, quindi approssimato |
| SF12 | **Sì** | σc al lembo inferiore, sezione netta e ideale | Calcolo elastico: sezione netta con foro e sezione ideale con cavo `embedded` (scheda) |
| SF13 | Parziale | εcs, φ(t,t0) | A livello di materiale (`EC2RheologicalModel`). Δσp,c+s (eq. 5.46) non confrontabile direttamente |
| SF16 | **Sì** | Δσpr = 15.388 MPa (eq. 3.29) | A livello di materiale (`EC2RheologicalModel.with_steel(...).relaxation`) |
| SF17 | No | — | Rilassamento secondo omologazione DIN, non implementato |
| SF18, SF19 | No | — | Provider MC2010 e MC1990 non implementati |
| SF15 | Parziale | Utilizzo di N e My plastici, senza riduzione per taglio | Il dominio N-M plastico di una sezione in acciaio è confrontabile; la parte V non lo è |
| SF10 | Parziale | Solo Mz plastico | Taglio non disponibile |
| SF11, SF14, SF06, SF07, SF08, SF09 | No | — | Classificazione EN 1993, fatica, taglio, fessurazione |
| SF20 (BE5) | **Sì** | σmax, σmin elastiche | Legame lineare (tabulato) con E = 30 000 MPa |
| SF21 (BE9) | Parziale | Iy | Proprietà lorde e ideali (`ideal_gross_properties`); IT non è calcolato |
| SA01 … SA09, SF22, SF23, DL01 | No (oggi) | — | Analisi termica e legami in temperatura assenti. Sono i casi di accettazione del futuro motore termico: SA05 (20 fibre con gradiente) è il test naturale dell'integratore con deformazioni termiche imposte; per SA03 e SA04 a 20 °C si possono controllare solo le righe a temperatura ambiente |

### 2.2 Casi comparativi utilizzabili come controllo incrociato

GS01 (già nell'oracolo O-1), GS02, GS04 (punto biassiale con S.F. ≈ 1), SK01–SK04 ed SK07–SK09 (flessione retta), AS01 (η biassiale contro il "coeff. vettoriale" di AS: prima di confrontare verificare che la definizione sia la stessa, §4.3), GS05 e GS08 (momento-curvatura: solo qualitativo, perché i legami di RC-SEC non sono dichiarati per intero).

---

## 3. Tradurre gli input

### 3.1 Unità

YAML: mm, MPa, kN, kNm. API Python: N e N·mm (`N_target=-1500e3`, `Mx_target=200e6`).
Fattori imperiali usati nei casi ACI: 1 in = 25.4 mm; 1 in² = 645.16 mm²; 1 psi = 0.00689476 MPa; 1 ksi = 6.89476 MPa; 1 kip = 4.4482216 kN; 1 kip-ft = 1.35582 kNm. Es ACI = 29 000 ksi = 199 948 MPa (non 200 000).

### 3.2 Coordinate

- L'origine è nell'**angolo in basso a sinistra** del rettangolo d'ingombro; y verso l'alto.
- Le fonti danno quasi sempre `d` (dal lembo compresso), oppure coordinate baricentriche (AS01, figure StructurePoint). Le conversioni sono `y = H − d` per un lembo compresso superiore, e `(x, y) = (x_c + B/2, y_c + H/2)` per coordinate centrate.
- **[verificato]** In una sezione rettangolare "legacy" con `n_fibers_x` omesso o pari a 1, la griglia è isotropa, quindi la sezione è trattata come biassiale e **ogni barra deve avere `x`**: senza, il caricamento si ferma. Per un confronto uniassiale basta mettere `x: B/2`.

### 3.3 Segni

- N < 0 è compressione; ε < 0 è compressione; le tensioni di compressione sono negative, anche nelle tabelle dei materiali tabulati.
- **Mx > 0 comprime il lembo inferiore** (χx > 0 tende il lembo superiore). Il momento "positivo" dei libri per una trave inflessa (lembo superiore compresso) è quindi **Mx < 0 in GenSec**: confrontare i valori assoluti oppure cambiare segno, e scrivere quale delle due cose si è fatta.
- My > 0 comprime il lembo destro.

### 3.4 Materiali: come rendere identico il modello

**Calcestruzzo, EC2 parabola-rettangolo** (GS, SF, SK EC2):

```yaml
code: ec2            # obbligatorio: nessun default
materials:
  c:
    type: concrete_ec2_gen1_custom
    fck: 30.0
    gamma_c: 1.5
    long_term_reduction_factor: 0.85   # = alpha_cc: la chiave `alpha_cc` viene RIFIUTATA dal loader
    n_parabola: 2.0
    eps_c2: -0.002
    eps_cu2: -0.0035
    fct: 0.0
    Ec: 0.0
```

**Riferimenti EC2 con stress block rettangolare** (ECP, Mosley, SkyCiv: λ = 0.8, η = 1). Ci sono due strade:

- *(a)* tenere la parabola-rettangolo e accettare lo scarto di modello. Esempio: ECP 6.1 dà −0.9 % a N = 5000 kN (`test_O01`); il controllo L2 si fa con un oracolo parabola-rettangolo;
- *(b)* **[da verificare]** usare lo stesso artificio del §3.5: un legame tabulato nullo tra 0 e (1 − λ)·εcu2 = −0.0007, pari a η·fcd fino a −0.0035, più un ramo di trazione nullo. È esatto solo per i piani con la fibra estrema a εcu2, cioè per tutti i punti di rottura a pivot B. Non vale per i piani a pivot C (compressione quasi centrata): lì il legame tabulato non riproduce il diagramma rettangolare.

**Calcestruzzo ACI** (casi SP e SK ACI). GenSec oggi **non applica φ** (slot dichiarato vuoto: `ACI318Code.capacity_factor` rifiuta) e **non ha lo stress block di Whitney**. Il legame d'esempio `example_aci318.yaml` (parabola con picco 0.85 f'c ed εcu = 0.003) dà valori sistematicamente più bassi. Su SP01 **[verificato]**: −6.2 % a fs = 0, −3.1 % a fs = 0.5 fy, −2.2 % al bilanciato, −0.3 % in flessione semplice. Per un confronto esatto si usa il legame tabulato "Whitney" con `code: custom`:

```yaml
code: custom
materials:
  c:
    type: tabulated
    name: whitney
    # beta1 = 0.80 per f'c = 5000 psi (ACI 318-19 Tab. 22.2.2.4.3); e0 = -(1-beta1)*0.003 = -0.0006
    strains:  [-0.003,  -0.0006, -0.0005999, 0.0, 1.0]
    stresses: [-29.30,  -29.30,   0.0,       0.0, 0.0]   # 0.85 f'c = 0.85*34.474
    compression_pivot: none
  s: {type: steel, fyk: 413.685, gamma_s: 1.0, Es: 199948, k_hardening: 1.0,
      eps_su: 0.01, works_in_compression: true}
```

Tre dettagli, tutti **[verificato]**:

- con `code: custom` GenSec chiede di dichiarare `compression_pivot`. In ACI non esiste il pivot C (fibra estrema a 0.003 anche in compressione pura), quindi si scrive `none`;
- la tabella **deve continuare in trazione** con tensione nulla (`1.0 → 0.0`). Se si ferma a ε = 0, GenSec interpreta εmax = 0 come rottura a trazione del calcestruzzo e il dominio si riduce alla sola compressione pura;
- Po esce esatto (1534.0 kip in SP01).

Il valore di β1 si ricava da f'c (ACI 318-19 Tab. 22.2.2.4.3) e cambia caso per caso: SP05 f'c = 6000 psi → β1 = 0.75; SP06 e SP08 4000 psi → 0.85; SP01, SP03 e SP07 5000 psi → 0.80.

**Acciaio da armatura.** Elastico-perfettamente plastico: `k_hardening: 1.0`.
`eps_su` vale εud in EC2 (0.0675 in AS01; ECP e GeoStru usano il ramo orizzontale senza limite pratico). ACI non ha limite sull'acciaio, ma un `eps_su` molto grande peggiora la risoluzione del dominio (§4.2): conviene 0.01–0.05, controllando che il punto di interesse non sia limitato dall'acciaio.

**Area occupata dalle barre (`embedded`).**

| Fonte | Deduce il cls al posto delle barre? | GenSec |
|---|---|---|
| StructurePoint (hand calc) | Sì: sottrae 0.85 f'c per le barre nella zona compressa | `embedded: true` (default) |
| ECP, Mosley, SkyCiv, GeoStru (confronto con il libro) | No | `embedded: false` |
| SOFiSTiK AQB | Non dichiarato nel benchmark | Provare entrambi e riportarlo |
| AS (Gaddi) | Non dichiarato | Idem |

### 3.5 Forma della sezione

- Rettangoli: formato legacy (`B`, `H`, `n_fibers_y`).
- Forme parametriche (`shape: tee`, `circle`, `annulus`, `box`, `h_section`…) richiedono `mesh_size`, che è obbligatorio.
- Poligoni (AS01, SP04, SP08): `shape: custom` con `exterior` ed eventuali `holes`, in mm, ruotati e traslati nel sistema GenSec.
- Cerchi (SP03, SP07): `circle` con `segments_per_quadrant` alto (≥ 16). L'area del poligono inscritto è minore di πD²/4: confrontare l'area effettiva e annotare lo scarto.

---

## 4. Quale grandezza estrarre

### 4.1 Punto con piano di deformazione assegnato (metodo raccomandato)

È il confronto più pulito perché non passa per l'inviluppo convesso né per la discretizzazione del dominio. Si applica a tutti i casi StructurePoint (punti di controllo SP01–SP04, oppure (c, α) assegnati in SP05–SP08).

Il piano di GenSec è `ε(x, y) = ε0 + χx·(y − y_ref) − χy·(x − x_ref)`.
Dati la profondità dell'asse neutro c, la deformazione ultima εcu (0.003 ACI) e il versore **n** che punta verso la fibra più compressa P*:

```
ε(p) = −εcu + (εcu / c) · n·(P* − p)
→ χx = −εcu·n_y / c        χy = +εcu·n_x / c        ε0 = ε(p_ref)
```

Per una sezione compressa in alto, n = (0, 1) e χx = −εcu/c < 0. Per i punti di controllo ACI al posto di c si impone la deformazione della barra tesa (fs = 0, 0.5 fy, fy, εy + 0.003) e si ricava χ dalla coppia (fibra estrema, barra). Poi:

```python
from gensec.solver import FiberSolver
sol = FiberSolver(section)
N, Mx, My = sol.integrate(eps0, chi_x, chi_y)   # N, N·mm
```

Esempio completo e risultati: §8.

### 4.2 Momento resistente a sforzo normale assegnato (dominio)

Per GS01, SF02–SF05 e SK01–SK04 si genera il dominio e si legge M a N fissato con `gs.hull_m_at_n` (in `tests/review/oracles/gs.py`), come in `test_O01`.
Attenzione alla **risoluzione** **[verificato]**. Su SP01 con `n_points = 600`, la lettura dall'inviluppo dà −1.9 % a fs = 0 e −6.4 % al bilanciato con `eps_su = 0.2`, e ancora −3.6 % e −3.8 % con `eps_su = 0.01`. L'integrazione sul piano esatto dà invece +0.02 %. L'inviluppo convesso di una nuvola rada sottostima nei tratti curvi, quindi il solo `eps_su` non basta.
Contromisure:

- `eps_su` realistico e `n_points` ≥ 400 aiutano, ma non eliminano lo scarto;
- per i casi validanti, controllare sempre il punto anche con §4.1 o con `NMDiagram.attained_moment(N, direction, side)`, che cerca lo stato ammissibile a N fissato ed è un limite inferiore garantito.

### 4.3 Verifica di una domanda (η)

`gensec run` produce `demand_summary.csv` con le metriche scelte nel blocco `output:` (`eta_norm`, `eta_norm_ray`, `eta_2D`…).
Prima di confrontare un η con il coefficiente di un altro programma bisogna verificare **la definizione del percorso**:

- GeoStru: S.F. con N costante, cioè un raggio nel piano Mx-My alla N della domanda, che si confronta con `eta_2D` **[da verificare]**;
- AS: "coeff. vettoriale", la cui definizione va letta nel manuale AS prima del confronto;
- le metriche `eta_norm*` di GenSec lavorano in uno spazio normalizzato e non coincidono con un raggio nello spazio fisico (N, Mx, My).

Se le definizioni non coincidono, si confronta la capacità (§4.1 o §4.2), non η.

### 4.4 Casi di progetto (SOFiSTiK SF01–SF05, GS02)

GenSec verifica, non progetta. Si inserisce l'armatura del riferimento e si calcola M_Rd (o η) alla N di progetto: il risultato atteso è M_Rd ≈ M_Ed (η ≈ 1).
Poiché i riferimenti vengono da abachi (μ-ν, ω, kd), lo scarto atteso è dell'ordine di quello che SOFiSTiK stesso mostra (fino al 2.5 % su As in SF05). Il confronto più forte è L2: con l'As di SOFiSTiK, GenSec e un oracolo esatto devono coincidere.

### 4.5 Da φPn, φMn a valori nominali (StructurePoint)

GenSec dà valori nominali: si divide il valore StructurePoint per φ.

| Punto di controllo | φ (staffato) | φ (spirale) |
|---|---|---|
| Compressione max (Po) | 0.65 | 0.75 |
| Compressione ammessa (0.80 o 0.85 Po) | non confrontabile: troncamento non implementato | |
| fs = 0, fs = 0.5 fy, bilanciato (εt = εty) | 0.65 | 0.75 |
| Tension control (εt = εty + 0.003) | 0.90 | 0.90 |
| Flessione semplice | 0.90 se tension-controlled (controllare εt nel PDF) | |
| Trazione max | 0.90 | 0.90 |

Nei punti biassiali SP06 (φ = 0.65) e SP07 (φ = 0.75) il φ è indicato nel caso; SP05 è già nominale; SP08 ha εs1 = 0.01374 > εty + 0.003, quindi φ = 0.90.

---

## 5. Tolleranze di accettazione

| Situazione | L1 (contro il documento) | L2 (contro oracolo con modello identico) |
|---|---|---|
| Stesso modello e stesso piano (es. StructurePoint con legame Whitney, §4.1) | ≤ 0.5 % | ≤ 0.1 % |
| Stesso modello, valore letto dal dominio (§4.2) | ≤ 1 %, dopo il controllo di risoluzione | ≤ 0.3 % |
| Legame diverso (parabola-rettangolo contro stress block) | scarto spiegato, tipicamente ≤ 1.5 % in flessione; maggiore verso la compressione | ≤ 0.3 % |
| Riferimento da abachi o diagrammi (SF01–SF05) | ≤ 3 % | ≤ 0.3 % |
| DIN EN 1992-1-2 NA (casi SA) | tolleranze del DIN riportate in ogni scheda | — |
| Valori tabellati arrotondati nella fonte (es. "443", "2524") | ± mezza unità dell'ultima cifra, sommata alla tolleranza di riga | — |

Le tolleranze di L1 si fissano **prima** di eseguire il caso e si scrivono nella scheda.

---

## 6. Procedura passo-passo per un caso

1. Leggere la scheda in `casi/validanti/...` (sezione "Parametri per GenSec") e il PDF in `fonti/validanti/...`: input, figure, refusi segnalati.
   Gli input già pronti sono in `input_gensec/`, generati da `_genera_input.py`; il confronto si fa con `confronta.py <caso>` (scritto, non ancora eseguito).
2. Fissare il modello (§3): `code`, legame, `embedded`, `eps_su`, unità, coordinate, segni. Annotare ogni scelta non ovvia.
3. Scegliere la grandezza (§4) e fissare le tolleranze L1 e L2 (§5).
4. Scrivere lo YAML. Se il caso diventa un test, scriverlo come in `test_O01`: generatore `gs.rect_yaml` oppure YAML inline.
5. Eseguire:
   - CLI: `uv run gensec run caso.yaml --output-dir results/<caso>`, oppure `uv run gensec analyze caso.yaml --eta`;
   - API: `FiberSolver.integrate`, `NMDiagram.generate`, `gs.hull_m_at_n`.
6. Confrontare L1 e L2 e spiegare ogni scarto.
7. Registrare l'esito nella scheda (§7) e, se il caso è stabile, promuoverlo a test (§7.2).

---

## 7. Registrazione dei risultati

### 7.1 Sezione da aggiungere in fondo a ogni scheda

```markdown
## Risultati GenSec
- Data / commit: 2026-12-xx / <hash> (branch claude_remerge)
- Modello: code: …, legame …, embedded: …, eps_su: …, mesh/n_fibers: …
- Metodo: integrazione sul piano (§4.1) | dominio + hull (§4.2, n_points = …) | η (§4.3, metrica …)
- File: `validazione/run/<caso>/caso.yaml`, script `…`

| Grandezza | Riferimento | GenSec | Scarto L1 | Oracolo L2 | Scarto L2 | Tolleranza | Esito |
|---|---|---|---|---|---|---|---|

Note sugli scarti: …
```

### 7.2 Promozione a test

Un caso stabile diventa un test in `tests/review/suite/` con il marker `review`, come `test_O01_published_benchmarks.py`:

- docstring con fonte, pagina e input;
- assert L1 e L2 separati;
- `pytest.approx(rel=…)` pari alla tolleranza del §5.

Lanciare solo i test toccati (`uv run pytest tests/review/suite/test_O0x_….py`), non l'intera suite.

---

## 8. Esempio completo: SP01 (Wight Ex. 11-1)

**Input** (da `casi/validanti/StructurePoint/SP01_…`): 16 × 16 in, 4 #9 in alto e 4 #9 in basso a 2.5 in dal bordo, f'c = 5000 psi, fy = 60 ksi.
Modello: legame Whitney tabulato del §3.4 (β1 = 0.80), `code: custom`, `compression_pivot: none`, `embedded: true` (default), barre con `x: B/2`, `n_fibers_y: 400`.

**Script** (eseguito dalla radice del repository con `uv run python …`):

```python
import sys; sys.path.insert(0, "tests/review/oracles")
import gs
from gensec.solver import FiberSolver
IN, KIP, KFT = 25.4, 4448.2216, 1355817.95
fc, fy, Es = 5000*0.00689476, 60000*0.00689476, 29000*6.89476
H, As, e0 = 16*IN, 4*645.16, -(1-0.80)*0.003
yaml = f"""
code: custom
materials:
  c: {{type: tabulated, name: whitney, strains: [-0.003, {e0}, {e0+1e-7}, 0.0, 1.0],
       stresses: [{-0.85*fc}, {-0.85*fc}, 0.0, 0.0, 0.0], compression_pivot: none}}
  s: {{type: steel, fyk: {fy}, gamma_s: 1.0, Es: {Es}, k_hardening: 1.0, eps_su: 0.01,
       works_in_compression: true}}
section:
  B: {H}
  H: {H}
  bulk_material: c
  n_fibers_y: 400
  rebars:
    - {{y: {2.5*IN}, x: {H/2}, As: {As}, material: s}}
    - {{y: {H-2.5*IN}, x: {H/2}, As: {As}, material: s}}
demands:
  - {{name: D0, N_kN: 0, Mx_kNm: 0, My_kNm: 0}}
"""
sol = FiberSolver(gs.load(yaml)["section"])
ey = fy/Es
for name, es in [("fs=0", 0.0), ("fs=0.5fy", 0.5*ey), ("bilanciato", ey), ("tension ctrl", ey+0.003)]:
    chi = (-0.003 - es) / (H - 2.5*IN)      # fibra superiore a -0.003, barra tesa a +es
    eps0 = -0.003 - chi*(H - H/2)           # riferimento nel baricentro
    N, Mx, _ = sol.integrate(eps0, chi, 0.0)
    print(name, -N/KIP, abs(Mx)/KFT)
```

**Risultati [verificato, 2026-12-08]** (valori nominali; riferimento = φ-valore StructurePoint / φ):

| Punto | Pn rif. (kip) | Pn GenSec | Mn rif. (kip-ft) | Mn GenSec | Scarto Mn |
|---|---|---|---|---|---|
| Po (dal dominio) | 1534.0 | 1534.0 | 0 | — | 0.00 % su P |
| fs = 0 | 957.4 | 957.4 | 261.30 | 261.33 | +0.01 % |
| fs = 0.5 fy | 649.1 | 649.7 | 338.50 | 338.54 | +0.01 % |
| Bilanciato | 416.8 | 417.3 | 385.80 | 385.88 | +0.02 % |
| Tension control | 190.7 | 189.7 | 318.61 | 318.26 | −0.11 % (il riferimento arrotonda εt a 0.0051) |
| Flessione semplice (dal dominio) | 0 | 0 | 237.73 | 237.6 | −0.06 % |

Per confronto, lo stesso caso con la parabola di `example_aci318.yaml` e la lettura dal dominio dà −6.2 % a fs = 0 e −2.2 % al bilanciato. È uno scarto di modello, non un errore: è il motivo del §3.4.

---

## 9. Casi comparativi: come usarli

- Usarli **dopo** i validanti, per scoprire differenze di comportamento su temi che i validanti non coprono (duttilità, instabilità, frecce, sezioni poligonali), non per dichiarare un esito.
- Riportarli in una tabella separata con colonne Programma, Valore, GenSec, Scarto e "Causa probabile". Uno scarto grande su un comparativo è un'indicazione da indagare, non un errore di GenSec.
- Fonti di scarto tipiche: legame non dichiarato (GeoStru, AS), barre dedotte o no, definizione del coefficiente di sicurezza (§4.3), input letti da screenshot, refusi già segnalati nelle schede (GS05 "50", GS06 "d = 5.2 cm").
- Un comparativo diventa validante solo con la fonte primaria (libro o norma) che ne contiene la derivazione completa.

---

## 10. Trappole note

| Trappola | Effetto | Rimedio |
|---|---|---|
| Momento "positivo" dei libri contro Mx di GenSec | Segno opposto, oppure il lato sbagliato di una sezione asimmetrica | §3.3 |
| `n_fibers_x` omesso nella sezione legacy | Sezione biassiale: barre senza `x` rifiutate | `x` su ogni barra (§3.2) |
| Legame tabulato che finisce a ε = 0 | Dominio ridotto alla compressione pura | Ramo di trazione nullo (§3.4) |
| `code: custom` senza `compression_pivot` | Caricamento rifiutato | Dichiararlo (`none` per ACI) |
| `code` mancante | Caricamento rifiutato | Dichiararlo sempre |
| φ ACI e troncamento 0.80 Po | Non implementati: GenSec è nominale | Confrontare valori nominali (§4.5) |
| `eps_su` molto grande | Dominio rado, M sottostimato dall'inviluppo | `eps_su` realistico, §4.1 o `attained_moment` |
| `alpha_cc` contro `long_term_reduction_factor` | La documentazione (`yaml_reference.rst`) mostra `alpha_cc`, ma il loader la rifiuta | Usare `long_term_reduction_factor` |
| `code: ec2` con `compression_pivot` | Rifiutato: sotto una norma il pivot lo fissa la norma | Dichiararlo solo con `code: custom` |
| Riferimento dei momenti | GenSec usa il baricentro del poligono (netto, se ci sono fori), non quello ideale | Trasportare il momento del riferimento a quel punto (es. SF12) |
| Cerchi poligonali | Area minore di πD²/4 | `segments_per_quadrant` alto, annotare l'area |
| Unità imperiali | Es ACI 199 948 MPa, non 200 000 | Fattori del §3.1 |
| γc = 1.40 in AS01 | Diverso da EC2 e NTC (1.5) | Usare il valore del tabulato |
| Concrete EC2 "da classe" (`concrete_ec2_gen1`) | Applica l'Annesso Nazionale francese | Per i confronti usare `concrete_ec2_gen1_custom` con parametri espliciti |
