# ROADMAP GUI EDITOR 01 — editor grafico di sezione (disegno "tipo CAD") nella GUI web di GenSec

**Stato:** bozza del 2026‑12‑08, **non ratificata**. Tree di riferimento: `claude_remerge` @ `e2efcdb` (Fase 44 in corso).
**Nulla di questo documento è implementato.** Per scriverlo non è stato modificato alcun file di GenSec.
**Calendario:** come CRACK 01, questa roadmap **non è parallela** a REVIEW_02. Parte a campagna chiusa (Fase 49), perché il contratto di input (`io_yaml.py`, D3, A‑6) che l'editor deve produrre sta ancora cambiando (§2). Le fasi si chiamano **GE‑0 … GE‑11**: `G‑1…G‑4` esistono già nella campagna, `X`, `P` e `C` sono delle altre roadmap.

---

## 0. Come usare questo documento

1. Leggere §1–§5 una volta: fissano che cos'è l'editor e perché ha questa forma.
2. Ratificare le decisioni di §6 (checkpoint **CP‑G0**). Nessuna fase da GE‑1 in poi parte prima.
3. Eseguire le fasi di §7 in ordine, una sessione per fase, con i prompt di §11. Ogni fase produce ledger e recap, come `handoff/NN_0-…LEDGER` e `NN_1-…RECAP`.
4. Il programma di test (§8) fa parte di ogni fase, non è una fase a sé.
5. I checkpoint con l'utente e i casi in cui fermarsi e riferire sono in §9.

Le affermazioni marcate **[misura]** vanno riconfermate in GE‑0 sul tree di partenza: oggi sono vere a `e2efcdb`, ma la campagna può cambiarle.

---

## 1. Obiettivo, perimetro, non obiettivi

### 1.1 Obiettivo

Un ingegnere disegna la sezione nella GUI (contorno, fori, zone di materiale, barre, cavi) con mouse e tastiera, come in un CAD 2D essenziale, e ottiene **lo stesso YAML** che oggi scrive a mano. L'analisi resta quella di sempre.

In una frase: **l'editor è un altro autore del file di input, non un altro modello.**

### 1.2 Prima release (proposta, D‑G1)

| Area | Funzioni |
|---|---|
| Vista | pan/zoom, griglia, assi, origine, righello di scala, coordinate del cursore in mm, adatta alla vista, tema chiaro/scuro coerente con la GUI |
| Contorno e fori | polilinea chiusa, rettangolo, cerchio (con `segments_per_quadrant` **dichiarato**), forme parametriche esistenti (`rect`, `tee`, `inv_tee`, `h`, `box`, `single_tee`, `double_tee`, `annulus`, `circle`) inserite **come forme parametriche**, non esplose in poligono |
| Editing | selezione (singola, rettangolo, additiva), sposta, copia, cancella, modifica vertici (trascina, inserisci, elimina), specchia, ruota di angoli esatti, undo/redo illimitato nella sessione |
| Input numerico | coordinate assolute `x,y`, relative `@dx,dy`, polari `@r<θ`, pannello proprietà editabile, tabella vertici |
| Snap | griglia, vertice, punto medio, lato (proiezione), centro, intersezione, ortogonale; indicatore visivo del tipo di snap |
| Zone di materiale | disegno di `material_zones` con materiale **scelto**, nome opzionale |
| Armature | barra singola; n barre su segmento; barre lungo un lato con copriferro dichiarato; n barre su circonferenza; perimetro di barre su contorno rettangolare; ogni barra con materiale, diametro o area, `embedded` **dichiarati** |
| Cavi | cavo singolo con tutti i campi obbligatori del contratto (`eps_pe`, `bonded`, area) |
| Validazione | anteprima locale (geometria) + verdetto del loader Python via `/api/inspect`, con l'errore **collegato all'entità** che lo causa |
| File | apri YAML, salva YAML, dove l'editor modifica **solo** il blocco `section` e conserva il resto del documento con i commenti |
| Integrazione | dal disegno all'analisi senza passare dall'editor di testo; proprietà della sezione aggiornate dal vivo |

### 1.3 Seconda release (GE‑10/GE‑11, proposta)

Import DXF (contorno, fori, cerchi → barre) con mappatura dei layer dichiarata; export DXF/SVG/PNG del disegno con quote; quote associative; blocchi riutilizzabili (gabbia di armatura salvata e reinserita).

### 1.4 Non obiettivi

- **Nessun default nascosto.** L'editor non inventa materiali, diametri, copriferri, `mesh_size`, `segments_per_quadrant`, `embedded`. Un campo obbligatorio resta vuoto (e segnalato) finché l'utente non lo dichiara (principio D3 della campagna, §3.1).
- **Nessuna progettazione.** L'editor non sceglie le barre né propone "armatura minima": GenSec verifica, non progetta (come CRACK 01 §1.3).
- **Nessun editor per il resto dell'input.** Materiali, domande, combinazioni, `construction_history`, `section_ops` restano nell'editor di testo YAML che esiste già. Un editor di materiali o combinazioni è un'altra roadmap.
- Sezione legacy `B`/`H` senza `shape`: si apre **in sola lettura**, con il messaggio che spiega come convertirla (§5.6). Non viene convertita in silenzio.
- CAD 3D, vincoli parametrici tipo solutore geometrico (sketcher di Onshape/FreeCAD), collaborazione multiutente, mobile/touch.
- Qt o altre GUI native: la scelta web è stata discussa con l'utente il 2026‑12‑08 (stack già esistente, Plotly, peso dell'exe, licenze, possibile uso online).

---

## 2. Condizioni di ingresso (prerequisiti vincolanti)

| ID | Prerequisito | Dove si chiude | Perché all'editor serve |
|---|---|---|---|
| E‑G1 | Contratto di input del blocco `section` stabile: chiavi, obbligatorietà, rifiuti | Fase 44 (A‑6) e fine campagna (Fase 49) | l'editor produce esattamente quel contratto; se cambia dopo, lo schema dell'editor va riscritto |
| E‑G2 | Messaggi di rifiuto del loader con il **percorso** dell'elemento (`section.rebars[3] ('name')`, `section.material_zones[1]`) | già in gran parte vero **[misura]**: `_parse_rebars`, `_parse_tendons`, `_shape_polygon`, `_refuse_embedded_elements_outside` | serve per collegare l'errore all'entità disegnata (GE‑8) |
| E‑G3 | `api.inspect` veloce (< 200 ms per sezioni tipiche) e senza solver | già dichiarato nel docstring di `/api/inspect` **[misura]** | validazione dal vivo |
| E‑G4 | Decisione D‑X3 della roadmap EXE presa insieme a D‑G2 | X‑0 di EXE 01 | toolchain del frontend: le due roadmap non devono scegliere cose diverse |
| E‑G5 | Campagna chiusa e revisione cieca fatta, o almeno nessun S1/S2 aperto su `io_yaml.py` e `geometry/` | Fase 49 | altrimenti un round‑trip "identico" può cambiare per un bug del loader |

**Cancello per GE‑1:** E‑G1, E‑G3, E‑G4 chiusi, verificati su `main` con suite verde. E‑G2 si misura in GE‑0 (§7).

---

## 3. Principi vincolanti

### 3.1 Ereditati dalla campagna (invariati)

Nessun default, nessun fallback silenzioso, rifiuti che nominano campo, valore e motivo (D3). Misurare prima di affermare. Nessun numero di GenSec cambia (fingerprint **INERT**). Nessun push se non richiesto, e mai fra le 9:00 e le 18:00 (D10, correzione dell'utente del 2026‑12‑07).

### 3.2 Specifici dell'editor

| ID | Principio |
|---|---|
| P‑G1 | **Un solo validatore: il loader Python.** Il JavaScript controlla la geometria solo per dare feedback immediato (poligono che si autointerseca, barra fuori dal contorno). Il verdetto su "questo input è valido" lo dà `io_yaml.load_yaml` via `/api/inspect`. Se JS e Python non sono d'accordo, il bug è da trovare, non da nascondere (test incrociati §8.4). |
| P‑G2 | **Lo YAML è la fonte di verità.** Il modello dell'editor si costruisce dallo YAML e si riscrive nello YAML. Non esiste un formato di salvataggio dell'editor. Stato di sola vista (zoom, griglia, layer nascosti) non entra nello YAML. |
| P‑G3 | **Round‑trip esatto.** Aprire e salvare senza modifiche produce una sezione **identica** per il loader: stessi poligoni, stesse barre, stessi cavi, stessi numeri bit per bit (§8.3, invariante R‑1). Il testo fuori da `section` resta byte per byte uguale, commenti compresi. |
| P‑G4 | **Niente default nemmeno nell'interfaccia.** Un campo obbligatorio senza valore si mostra vuoto e rosso. Un "ultimo valore usato" si può offrire come suggerimento cliccabile, mai pre‑compilato in silenzio. |
| P‑G5 | **Le forme parametriche restano parametriche.** Un `tee` disegnato resta `shape: tee` con i suoi `params`. Esploderlo in `custom` è un comando esplicito dell'utente, mai un effetto collaterale. |
| P‑G6 | **Coordinate in mm, nel sistema di GenSec.** Il modello lavora in coordinate mondo (mm, y verso l'alto, origine e convenzioni del loader). Il ribaltamento di y dello schermo SVG vive **solo** nella trasformazione di vista. Nessuna coordinata arrotondata dallo zoom. |
| P‑G7 | **Ogni modifica è un comando.** Ogni operazione che cambia il modello passa dallo stack di comandi (undo/redo). Nessuna mutazione diretta dai componenti. |
| P‑G8 | **Il kernel non dipende dal DOM.** Geometria, snap, comandi e serializzazione sono moduli puri, testabili senza browser. I componenti React solo disegnano e inoltrano gli eventi. |
| P‑G9 | **Offline.** Nessuna risorsa esterna a runtime (coerente con X‑4 di EXE 01). |
| P‑G10 | **`src/` cambia il meno possibile.** Python cambia solo per ciò che il frontend non può fare: un endpoint di validazione con posizioni (se serve, GE‑8) e l'import DXF (GE‑10). Fingerprint INERT in ogni fase. |

---

## 4. Stato misurato (sessione 2026‑12‑08, `e2efcdb`)

### 4.1 Frontend esistente

| Fatto | Dove |
|---|---|
| React 18.3.1 **development**, ReactDOM, Babel standalone 7.29.0, js‑yaml 4.1.0 da unpkg; font Google | `web/index.html:8-10, 410-417` |
| JSX compilato nel browser a ogni apertura (`type="text/babel"`), nessun bundler, nessun `package.json` | `web/index.html:419-424` |
| 3259 righe di frontend: `app.jsx` 1215, `plotly_helpers.jsx` 515, `plots.jsx` 408, `data.jsx` 269, `panels.jsx` 206 | `web/js/` |
| Stato globale `window.GS_DATA`; parsing YAML nel browser senza HTTP (`fromYamlText`) | `web/js/data.jsx:43` |
| Editor YAML come textarea modale | `web/js/app.jsx:402` (`YamlEditor`) |
| `SectionPreview` in SVG con pan/zoom, ma disegna **solo il rettangolo B×H** e le barre: ignora contorni `custom`, fori, zone, forme parametriche, cavi | `web/js/plots.jsx:238-316` |
| Nessun test JS; il server ha `tests/test_server.py` e `tests/test_api.py` (Python) | `tests/` |

### 4.2 Backend usato dall'editor

| Endpoint | Ruolo per l'editor |
|---|---|
| `POST /api/inspect` (`yaml_text`, `compute_plastic`) | validazione + proprietà della sezione, senza solver |
| `POST /api/analyze` | analisi completa, invariata |
| `POST /api/plot/section` | figura matplotlib della sezione: **oracolo visivo** per confronto in GE‑4 |
| `GET /api/health` | smoke |

Gli errori del loader tornano come HTTP 400 con `detail` = messaggio di `ValueError` (`server.py`).

### 4.3 Contratto del blocco `section` che l'editor deve produrre

Da `io_yaml.py` **[misura]**:

| Chiave | Regola |
|---|---|
| `shape` | una di `rect, circle, annulus, tee, inv_tee, h, box, single_tee, double_tee, custom` (`_SHAPE_FACTORIES`) |
| `params` | solo le chiavi di `_SHAPE_PARAM_KEYS[shape]`; tutte positive tranne `custom`; `circle`/`annulus` richiedono `segments_per_quadrant` (rifiuto se manca; `resolution` ha messaggio di migrazione) |
| `params.exterior`, `params.holes` (custom) | lista di `[x, y]`; anello chiuso automaticamente da shapely |
| `bulk_material` | obbligatorio, deve esistere in `materials` |
| `mesh_size` | obbligatorio, positivo, minore del lato corto del bounding box |
| `mesh_method` | `grid` (assunto quando assente **[misura: `sec_spec.get("mesh_method", "grid")`]**, da verificare con A‑6) o `triangle` (D‑X4: escluso dalle build commerciali) |
| `material_zones[]` | chiavi `shape, params, material, name`; `shape` e `material` obbligatori |
| `rebars[]` | chiavi `y, x, As, diameter, n_bars, material, embedded, name`; `y` e `material` obbligatori; `As` o `diameter`; `x` obbligatorio in biassiale o con `n_bars > 1` (`_refuse_rebars_without_x`); se `embedded` deve stare dentro il contorno (`_refuse_embedded_elements_outside`, bordo incluso, tolleranza 1e‑6) |
| `tendons[]` | chiavi `y, x, material, Ap, n_strands, area_strand, eps_pe, bonded, embedded, parent, name`; obbligatori `y, material, eps_pe`, area, `bonded`; `system` ritirato |
| `prestrain` / `eps_init`, `n_fibers*`, `B`, `H` | lette dal loader; l'editor le **conserva** senza mostrarle o le mostra in sola lettura (D‑G6) |

Nota: un documento in cui `section` non ha `shape` è in **modalità legacy** `RectSection` (`B`, `H`, `n_fibers_*`), §5.6.

---

## 5. Architettura

### 5.1 Strati

```
 L5  UI React         Canvas SVG, toolbar, pannello proprietà, tabella vertici, riga di comando, barra di stato
        |               (solo disegno + inoltro eventi; nessuna logica geometrica)
 L4  Strumenti        state machine per strumento: Select, Polyline, Rect, Circle, Shape, Bar, BarLine,
        |               BarEdge, BarCircle, Tendon, Zone, Measure   (input -> comandi)
 L3  Comandi          CommandStack: do/undo/redo, merge dei trascinamenti, transazioni
        |
 L2  Kernel           geometria (punti, segmenti, poligoni, offset, intersezioni), snap, hit-test,
        |               trasformazione vista, controlli locali (P-G1)
 L1  Modello          SectionModel immutabile: outline, holes, zones, bars, tendons, extras conservati
        |
 L0  Documento YAML   parse/serialize del solo blocco 'section' dentro il documento, commenti preservati
        |
     Backend          /api/inspect (verdetto), /api/analyze, /api/plot/section, /api/import/dxf (GE-10)
```

Le dipendenze vanno solo verso il basso. L1–L4 sono JavaScript puro, senza React e senza DOM (P‑G8).

### 5.2 L1 — `SectionModel`

Struttura immutabile (aggiornamenti per copia, così undo/redo costa poco e React confronta per riferimento):

```text
SectionModel
  outline:   Shape                    # parametrica o custom
  holes:     Ring[]                   # solo se outline.kind == custom
  zones:     Zone[]                   # {id, shape: Shape, material: str|null, name: str|null}
  bars:      Bar[]                    # {id, x, y, diameter|null, As|null, n_bars|null,
                                      #  material|null, embedded: bool|null, name|null}
  tendons:   Tendon[]                 # tutti i campi del contratto, null = non dichiarato
  meta:      {bulk_material, mesh_size, mesh_method, ...}   # null = non dichiarato
  extras:    nodo YAML opaco          # chiavi di 'section' che l'editor non gestisce (§5.6)
  sourceMap: id -> percorso YAML      # 'section.rebars[3]', per collegare gli errori (GE-8)

Shape = {kind: 'custom', exterior: Point[], holes: Ring[]}
      | {kind: 'rect'|'tee'|..., params: {...}, placement: {dx, dy}}   # vedi D-G7
```

- `null` significa **non dichiarato**: si serializza **omettendo** la chiave, così è il loader a rifiutare con il suo messaggio (P‑G1, P‑G4).
- Gli `id` sono stabili nella sessione (non entrano nello YAML).
- L'ordine di barre e cavi si conserva: entra nei messaggi del loader (`rebars[3]`) e nei riferimenti per indice di `section_ops`.

### 5.3 L0 — Documento

- Libreria **`yaml` (eemeli/yaml, licenza ISC)** con l'API `Document`, che conserva commenti, ordine delle chiavi e stile dei nodi non toccati. js‑yaml non conserva i commenti, quindi va bene solo per la lettura (D‑G3).
- L'editor riscrive **solo il nodo `section`**. Dentro `section`, i nodi non modificati restano com'erano (stile flow `{y: 40, x: 40, ...}` incluso).
- Numeri: si scrivono con la rappresentazione più corta che rilegge lo stesso double (`Number.prototype.toString`), mai arrotondati a un numero fisso di decimali. Se il numero non è stato toccato, si lascia il testo originale (`490.87` resta `490.87`).
- Ancore e alias YAML (`&`, `*`) dentro `section`: se presenti, la sezione si apre in sola lettura con messaggio (raro; si misura in GE‑0 sugli esempi).

### 5.4 L2 — Kernel geometrico

| Modulo | Contenuto |
|---|---|
| `geom/vec` | operazioni su punti in double, nessuna tolleranza nascosta |
| `geom/polygon` | area con segno, orientamento, centroide, punto in poligono (bordo incluso con tolleranza esplicita uguale a quella del loader, 1e‑6 mm), autointersezione (sweep semplice, O(n log n) o O(n²) sotto le 2000 lati), contenimento anello‑in‑anello |
| `geom/offset` | offset verso l'interno di un lato o di un poligono convesso/non convesso (per "barre a copriferro") con giunzioni a spigolo vivo |
| `geom/shapes` | **porta 1:1 delle factory di `geometry/primitives.py`** (`rect_poly`, `tee_poly`, …, `circle_poly`), usata solo per l'anteprima; verificata contro Python con fixture generate (§8.4) |
| `geom/snap` | candidati di snap con priorità e raggio in pixel convertito in mm dalla vista |
| `geom/hit` | hit‑test con indice spaziale (griglia uniforme) per 1000+ entità |
| `view/transform` | mondo ↔ schermo, zoom attorno al cursore, adatta |

### 5.5 L3/L4 — Comandi e strumenti

- Comando: `{label, apply(model) -> model, invert(model) -> model}` oppure modello prima/dopo (più semplice, visto che il modello è immutabile e piccolo). D‑G5.
- I trascinamenti si fondono in un solo comando (un undo annulla l'intero trascinamento).
- Transazioni: "barre lungo un lato" crea n barre in **un** comando.
- Ogni strumento è una macchina a stati esplicita (`idle → firstPoint → nextPoint → closed`), testata come tabella di transizioni senza browser.
- `Esc` annulla lo strumento corrente, `Invio` conferma, `Ctrl+Z/Y` undo/redo, `Canc` elimina, `F8` orto, `F9` snap griglia (convenzioni AutoCAD dove non confliggono col browser).

### 5.6 Casi che l'editor non gestisce: sola lettura, mai perdita

| Caso | Comportamento |
|---|---|
| Sezione legacy `B`/`H` senza `shape` | sola lettura; il comando esplicito "converti in `shape: rect`" mostra il diff YAML e chiede conferma; `n_fibers_*` non ha equivalente in modalità generica: la conversione richiede di **dichiarare** `mesh_size` |
| Chiavi di `section` non gestite (`prestrain`, `eps_init`, future) | conservate in `extras`, mostrate in sola lettura nel pannello |
| Ancore/alias YAML in `section` | sola lettura |
| `tendons[].parent`, elementi referenziati da `section_ops` | modificabili, ma eliminare o riordinare un elemento citato per indice o nome in `section_ops` viene **bloccato** con il riferimento che si romperebbe (GE‑7) |
| YAML non parsabile | l'editor non si apre; resta l'editor di testo con l'errore |

### 5.7 Interfaccia (schema)

```
+--------------------------------------------------------------------------------+
| [Sezione: disegno | YAML | Risultati]                       ⟲ ⟳   Salva  Analizza |
+------+-------------------------------------------------------------+-----------+
| Sel  |                                                             | Proprietà |
| Poly |                     canvas SVG                              |  entità   |
| Rect |                (griglia, assi, entità, snap)                |  selezion.|
| Circ |                                                             |-----------|
| Forma|                                                             | Vertici   |
| Foro |                                                             |  (tabella)|
| Zona |                                                             |-----------|
| Barra|                                                             | Sezione   |
| Riga |                                                             |  A, xG,yG,|
| Lato |                                                             |  I (live) |
| Cerch|                                                             |-----------|
| Cavo |                                                             | Problemi  |
| Misur|                                                             |  (lista)  |
+------+-------------------------------------------------------------+-----------+
| comando> @250,0                     x=1250.0 y=340.0 mm  snap: vertice  orto:on|
+--------------------------------------------------------------------------------+
```

Il pannello "Problemi" unisce i controlli locali (icona "locale") e i rifiuti del loader (icona "GenSec"). Cliccando un problema si seleziona l'entità.

---

## 6. Decisioni da ratificare (CP‑G0)

Prima opzione = raccomandazione.

| ID | Domanda | Raccomandazione | Alternative |
|---|---|---|---|
| D‑G0 | Quando | **(a) Dopo la Fase 49**, dopo o insieme a X‑4 di EXE 01; GE‑0 (sola misura) può girare prima, fra due fasi | (b) Subito, accettando di inseguire i cambi del contratto |
| D‑G1 | Perimetro della prima release | **(a) §1.2** (GE‑1…GE‑9); DXF e quote in seconda release | (b) Ridotto: solo `custom` + barre singole + input numerico (GE‑1…GE‑6 parziale) |
| D‑G2 | Toolchain del frontend (lega D‑X3) | **(a) esbuild + `package.json` solo per lo sviluppo**: JSX precompilato in `web/dist/` (generato, non tracciato), Babel standalone eliminato, dipendenze vendorizzate in bundle. Node serve solo a chi sviluppa e al build dell'exe. Equivale a D‑X3 (b) | (b) Restare senza toolchain (Babel nel browser): con ~8000 righe in più l'avvio diventa lento e i test JS non hanno un runner. (c) Vite: più comodo in sviluppo, più dipendenze |
| D‑G3 | Libreria YAML | **(a) `yaml` (eemeli) per lettura e scrittura**, js‑yaml rimosso | (b) js‑yaml + sostituzione testuale del blocco `section`: fragile, perde i commenti interni |
| D‑G4 | Disegno | **(a) SVG + React**, con budget di prestazioni misurato in GE‑4; passaggio a canvas (react‑konva) solo se il budget fallisce | (b) react‑konva da subito |
| D‑G5 | Undo | **(a) snapshot del modello immutabile** (prima/dopo) con limite di memoria | (b) comandi invertibili (più codice, più bug) |
| D‑G6 | Chiavi di `section` non gestite | **(a) conservate e mostrate in sola lettura** | (b) nascoste |
| D‑G7 | Posizione delle forme parametriche | **(a) le forme parametriche restano dove le mette la factory** (origine fissa di `primitives.py`): niente spostamento finché il contratto non ha una chiave di posizione. Spostare una forma parametrica = esploderla in `custom`, con conferma | (b) aggiungere al contratto una chiave `origin` per forme e zone (modifica di `io_yaml.py`, nuova decisione di campagna) |
| D‑G8 | Test end‑to‑end | **(a) `pytest-playwright`** (Python, marcatore `gui`, stessa cultura pytest e xdist della suite), browser Chromium installato a parte | (b) Playwright Test in Node |
| D‑G9 | Test unitari JS | **(a) Vitest** (+ `fast-check` per le proprietà) | (b) solo e2e (lenti, diagnostica scarsa) |
| D‑G10 | Dove vive il bundle | **(a) generato al build** (`web/dist/` in `.gitignore`); il server serve `web/dist` se esiste, altrimenti si rifiuta di partire con un messaggio che dice di lanciare il build | (b) bundle tracciato in git (diff illeggibili) |
| D‑G11 | Validazione dal vivo | **(a) `/api/inspect` con debounce 300 ms e annullamento della richiesta precedente** | (b) solo al salvataggio |
| D‑G12 | Libreria DXF (GE‑10) | **(a) `ezdxf` (MIT) lato Python, extra `[gui]`**, endpoint `/api/import/dxf` | (b) parser DXF in JS (meno maturo) |

---

## 7. Fasi

Ogni fase si chiude con: suite Python verde (targeted per item, completa PRE/POST come da regola dell'utente), test JS verdi (`npm test`), e2e della fase verdi, **fingerprint INERT** (l'editor non tocca la meccanica), ledger e recap in `handoff/`.

Dimensione: S ≈ 1 sessione, M ≈ 2–3, L ≈ 4+.

### GE‑0 — Misura, inventario, decisioni (nessun codice) — S

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑0‑1 | Riconfermare §4 su `main`: righe, dipendenze CDN, `SectionPreview`, contratto `section` (chiavi, obbligatorie, rifiuti) | tabella §4 aggiornata nel ledger |
| GE‑0‑2 | Inventario degli esempi: per ognuno dei file di `examples/` (oggi 26 **[misura]**) annotare shape, n. vertici, fori, zone, barre, cavi, chiavi `extras`, ancore YAML, `section_ops` | tabella nel ledger: questi sono i casi del round‑trip (§8.3) |
| GE‑0‑3 | Misurare E‑G2: per ogni rifiuto di `section` in `io_yaml.py`, il messaggio contiene il percorso dell'elemento? | elenco dei rifiuti senza percorso (input per GE‑8‑4) |
| GE‑0‑4 | Misurare `/api/inspect` su 5 esempi (tempo medio e p95, a cache fredda e calda) | numeri nel ledger; se > 200 ms, fermarsi e riferire (D‑G11 dipende da qui) |
| GE‑0‑5 | Presentare D‑G0…D‑G12 con le misure | **STOP per CP‑G0** |

### GE‑1 — Toolchain e GUI offline, senza cambiare comportamento — M

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑1‑1 | `web/package.json` (dev), `package-lock.json` tracciato, versioni fissate; script `build`, `test`, `test:watch` | `npm ci && npm run build` da zero su macchina pulita |
| GE‑1‑2 | esbuild: entry `web/src/main.jsx`, output `web/dist/app.js` + sourcemap; React production; Plotly e `yaml` nel bundle o in `web/vendor/` con licenze e SHA256 in `SOURCES.txt` | nessun `<script src="https://…">` in `index.html` |
| GE‑1‑3 | Spostare i `.jsx` attuali in moduli ES (`import`/`export`) senza toccare la logica; `window.GS_DATA` resta (si toglie in GE‑2) | diff funzionale nullo: e2e GE‑1‑5 |
| GE‑1‑4 | Font: stack di sistema come fallback; Google Fonts rimossi o vendorizzati (licenza OFL) | nessuna richiesta esterna |
| GE‑1‑5 | `server._resolve_web_dir()` serve `web/dist` (e `sys._MEIPASS` per l'exe, F‑1 di EXE 01); rifiuto chiaro se il bundle manca | test in `tests/test_server.py` |
| GE‑1‑6 | Infrastruttura e2e: `tests/gui/conftest.py` avvia `uvicorn` su porta libera in un thread, fixture `page`; marcatore `gui` registrato in `pyproject.toml`; saltata se Chromium manca, con motivo | `pytest -m gui` verde |
| GE‑1‑7 | E2E di non regressione della GUI attuale: carica esempio, analizza, cambia tab, slider N, esporta CSV | test verdi **prima** e **dopo** la migrazione (registrati prima di GE‑1‑3) |
| GE‑1‑8 | Rete disattivata: e2e con `page.route("**/*", …)` che blocca ogni host diverso da `127.0.0.1` | nessuna richiesta bloccata |

**Chiusura:** GUI identica per l'utente, avvio più rapido (misurato: tempo al primo render prima/dopo), offline. Questa fase **chiude anche X‑4** di EXE 01 se D‑G2 = (a).

### GE‑2 — Documento e modello: round‑trip senza UI — M

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑2‑1 | `doc/yamlDocument.js`: parse con `yaml` Document, accesso e sostituzione del solo nodo `section` | test unitari |
| GE‑2‑2 | `model/fromYaml.js`: nodo `section` → `SectionModel` (§5.2), con `sourceMap` ed `extras`; classificazione legacy / alias / supportato (§5.6) | test per ogni ramo |
| GE‑2‑3 | `model/toYaml.js`: `SectionModel` → nodo `section`, riusando i nodi non modificati; numeri come in §5.3; `null` = chiave omessa | test unitari |
| GE‑2‑4 | **Round‑trip testuale:** per ogni esempio, `toYaml(fromYaml(doc))` == testo originale, byte per byte | test parametrizzato su tutti gli esempi (Vitest legge `examples/`) |
| GE‑2‑5 | **Round‑trip semantico (Python):** fixture JSON generate da uno script `tools/gui_fixtures.py` (sezione caricata da `load_yaml`: vertici, barre, cavi, zone, in double); test Python che fa caricare a `load_yaml` lo YAML riscritto da Node (passato via file) e confronta gli oggetti | uguaglianza esatta (`==` sui float) su tutti gli esempi |
| GE‑2‑6 | Proprietà (`fast-check`): modelli generati casualmente (poligoni validi, barre dentro) → `toYaml` → `fromYaml` → stesso modello | 1000 casi per run, seed registrato in caso di fallimento |
| GE‑2‑7 | `window.GS_DATA` sostituito da uno store (React context + reducer) per la parte sezione; `fromYamlText` usa il nuovo modello | e2e GE‑1‑7 verdi |

**Chiusura:** round‑trip esatto (R‑1, R‑2 di §8.3) su tutti gli esempi; nessuna UI nuova.

### GE‑3 — Kernel geometrico e anteprima delle forme — M

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑3‑1 | `geom/vec`, `geom/polygon` (§5.4) | test con oracoli a mano (quadrato, L, C, poligono con foro, autointersezione a farfalla, vertice ripetuto, lato degenere) |
| GE‑3‑2 | `geom/shapes`: porta delle 10 factory di `primitives.py` | **test incrociato**: `tools/gui_fixtures.py` esporta i vertici Python per una griglia di parametri per forma (inclusi i bordi: `tf_bot` assente, `segments_per_quadrant` 1, 2, 8, 64); i vertici JS coincidono entro 1e‑9 mm |
| GE‑3‑3 | Controlli locali (P‑G1): contorno chiuso con ≥ 3 vertici, autointersezione, foro dentro il contorno e fori disgiunti, zona dentro il contorno, barra `embedded` dentro (bordo incluso, 1e‑6), `mesh_size` < lato corto del bounding box, valori positivi | ogni controllo ha un test "accetta" e uno "rifiuta" **gemello di un rifiuto Python** (§8.4) |
| GE‑3‑4 | `geom/offset`: offset di un lato e di un poligono (per copriferro) | oracoli a mano + proprietà: distanza di ogni punto dell'offset dal lato = valore dichiarato entro 1e‑9 |
| GE‑3‑5 | `geom/snap`, `geom/hit`, indice a griglia | test per tipo di snap e priorità; hit‑test su 5000 entità < 1 ms (benchmark Vitest) |
| GE‑3‑6 | `view/transform`: mondo ↔ schermo, zoom attorno al cursore, ribaltamento y | proprietà: `toWorld(toScreen(p)) == p` entro 1e‑9 relativo; il punto sotto il cursore non si sposta con lo zoom |

**Chiusura:** kernel coperto ≥ 95 % di righe (Vitest coverage), nessuna dipendenza da DOM o React (controllo con uno script che cerca import vietati in `web/src/kernel/`).

### GE‑4 — Viewport in sola lettura — M

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑4‑1 | Componente `SectionCanvas` (SVG): contorno, fori, zone (colore per materiale, legenda), barre a scala reale (diametro vero), cavi con simbolo distinto, nomi opzionali | sostituisce `SectionPreview`; la tab "Sezione" usa il nuovo componente |
| GE‑4‑2 | Griglia adattiva (passo 1‑2‑5 × 10ⁿ secondo lo zoom), assi, origine, righello, coordinate del cursore | e2e: coordinate lette nella barra di stato su punti noti |
| GE‑4‑3 | Pan (tasto centrale, spazio+trascina), zoom (rotella attorno al cursore), adatta (doppio clic centrale, tasto `F`) | e2e |
| GE‑4‑4 | Confronto con l'oracolo matplotlib (`/api/plot/section`): stesso bounding box e stessi centri barra, confrontati **sui numeri** (coordinate esportate), non sui pixel | test per ogni esempio |
| GE‑4‑5 | Budget di prestazioni (D‑G4): sezione sintetica con 2000 vertici, 20 fori, 1000 barre; pan/zoom ≥ 50 fps su un portatile di riferimento (misurato con `performance.now()` nell'e2e) | numeri nel ledger; se fuori budget, **STOP** e D‑G4 (b) |
| GE‑4‑6 | Rendering corretto degli esempi che oggi `SectionPreview` sbaglia (`example_custom`, `example_tee`, `example_annulus`, sezioni con zone e cavi) | screenshot nel ledger per revisione dell'utente |

**Chiusura:** tutti gli esempi si vedono correttamente; l'editor non modifica ancora nulla.

### GE‑5 — Selezione, comandi, modifica numerica — L

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑5‑1 | `CommandStack` (D‑G5): do/undo/redo, merge dei trascinamenti, transazioni, limite di memoria | proprietà: sequenze casuali di comandi + undo totale → modello iniziale identico; redo totale → modello finale identico |
| GE‑5‑2 | Selezione: clic, Shift+clic, finestra (sinistra→destra: interamente dentro) e intersezione (destra→sinistra), come nei CAD | e2e |
| GE‑5‑3 | Pannello proprietà: campi del contratto per l'entità selezionata, vuoti = non dichiarati (P‑G4), unità esplicite (mm, mm²) | e2e: modificare `diameter` di una barra cambia lo YAML solo in quel nodo |
| GE‑5‑4 | Tabella vertici del contorno/foro: modifica, inserimento, eliminazione, incolla da Excel (colonne x, y separate da tab) | e2e + test unitario del parser degli appunti |
| GE‑5‑5 | Sposta/copia con punto base e destinazione (mouse o numerico), ruota di angolo esatto, specchia rispetto a una retta | test unitari dei comandi; e2e su un caso |
| GE‑5‑6 | Trascinamento dei vertici con snap; inserimento di un vertice sul lato (doppio clic), eliminazione | e2e |
| GE‑5‑7 | Riga di comando: grammatica `x,y` · `@dx,dy` · `@r<θ` · `<θ` (vincolo d'angolo) · numero = distanza lungo la direzione corrente; errori di sintassi mostrati, mai interpretati a caso | test sulla grammatica (tabella di 40+ casi, inclusi separatori decimali `,` vs `.` — D‑G13 da aggiungere in GE‑0 se serve) |
| GE‑5‑8 | Elimina: barre e cavi citati da `section_ops` o `prestress_actions` non si eliminano; il messaggio nomina chi li cita | test |

**Chiusura:** ogni operazione dell'item ha undo; e2e "modifica e salva" producono lo YAML atteso (confronto testuale con file attesi in `tests/gui/expected/`).

### GE‑6 — Strumenti di disegno — L

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑6‑1 | Polilinea chiusa → contorno `custom` (se il contorno non esiste) o foro (se esiste e il poligono è dentro); chiusura con clic sul primo vertice o `C` | macchina a stati testata come tabella; e2e |
| GE‑6‑2 | Rettangolo (due angoli o angolo + `@B,H`) → `custom` a 4 vertici | e2e |
| GE‑6‑3 | Cerchio/corona: richiede `segments_per_quadrant` **prima** di creare (dialog con il testo del messaggio del loader che spiega R(1−cos(π/n))) | e2e: senza il valore lo strumento non procede |
| GE‑6‑4 | Forma parametrica: scelta del tipo, form con i `params` di `_SHAPE_PARAM_KEYS`, anteprima dal vivo, inserimento come `shape: <tipo>` (P‑G5, D‑G7) | YAML atteso per ognuna delle 9 forme parametriche |
| GE‑6‑5 | "Esplodi in custom" esplicito, con conferma e diff YAML | test: la sezione esplosa dà a `load_yaml` lo stesso poligono (fixture Python) |
| GE‑6‑6 | Zona di materiale: disegno (polilinea, rettangolo, forma parametrica) + materiale scelto fra quelli di `materials` (lista letta dal documento) | rifiuto locale se il materiale manca; e2e |
| GE‑6‑7 | Snap completi (griglia, vertice, medio, lato, centro, intersezione, orto) con indicatore e tasti per attivarli | test kernel già in GE‑3; e2e su 3 casi |
| GE‑6‑8 | Strumento Misura (distanza, angolo, area di una selezione) senza modificare il modello | test |

**Chiusura:** si ridisegnano da zero, solo con l'editor, `example_custom.yaml` e `example_tee.yaml`, e il blocco `section` ottenuto dà a `load_yaml` la stessa sezione dell'originale (test e2e scritti come "script di disegno").

### GE‑7 — Armature e cavi — L

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑7‑1 | Barra singola: clic o coordinate; materiale, `diameter` o `As`, `embedded` richiesti (P‑G4); `n_bars` solo se dichiarato | YAML atteso |
| GE‑7‑2 | n barre su segmento (estremi + n, oppure estremi + passo dichiarato, con resto mostrato) | oracolo: posizioni equispaziate esatte |
| GE‑7‑3 | Barre lungo un lato con **copriferro dichiarato** al bordo della barra (centro a c + φ/2 dal lato); avviso se due barre si sovrappongono (interasse < φ) | oracoli a mano su rettangolo e lato inclinato |
| GE‑7‑4 | n barre su circonferenza (centro, raggio al centro barra o copriferro dal contorno circolare, angolo iniziale) | oracolo: posizioni esatte; test su `example_annulus` |
| GE‑7‑5 | Perimetro di barre per contorno rettangolare/poligonale convesso: copriferro, barre d'angolo, n o passo per lato | oracoli a mano |
| GE‑7‑6 | Cavo: tutti i campi obbligatori (`material`, `eps_pe`, `bonded`, area); `embedded: false` solo se dichiarato; il simbolo distingue aderente/non aderente | YAML atteso; rifiuto Python gemello |
| GE‑7‑7 | Rinomina con controllo di unicità; i nomi citati in `prestress_actions`/`section_ops` si aggiornano **solo** su conferma, mostrando le righe toccate fuori da `section` | test: senza conferma nulla fuori da `section` cambia (R‑2) |
| GE‑7‑8 | Nessun generatore inventa materiali o diametri: un generatore con un campo vuoto crea barre con il campo vuoto, segnalate in "Problemi" | test |

**Chiusura:** la gabbia di `example_input.yaml` e di un esempio con cavi si ridisegna da zero; `load_yaml` dà barre e cavi identici (posizioni entro 1e‑9 mm, aree esatte).

### GE‑8 — Validazione dal vivo e collegamento degli errori — M

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑8‑1 | Dopo ogni comando: controlli locali subito; `/api/inspect` con debounce e annullamento (D‑G11) | e2e: errore visibile entro 1 s |
| GE‑8‑2 | Mappatura errore → entità: dal percorso nel messaggio (`section.rebars[3]`) alla `sourceMap` | test su ogni rifiuto di `section` (tabella di GE‑0‑3) |
| GE‑8‑3 | Pannello "Problemi" (locale / GenSec), clic = selezione e zoom sull'entità | e2e |
| GE‑8‑4 | Per i rifiuti senza percorso (GE‑0‑3): aggiungere il percorso **al messaggio** in `io_yaml.py` (unica modifica Python della fase), con test che il resto del messaggio non cambi | fingerprint INERT; test dei messaggi aggiornati |
| GE‑8‑5 | Proprietà della sezione dal vivo (A, baricentro, I) da `/api/inspect`, con indicatore "non aggiornato" mentre la richiesta è in corso | e2e |
| GE‑8‑6 | Disaccordo JS/Python (P‑G1): se il controllo locale accetta e il loader rifiuta (o viceversa), il pannello lo mostra come tale e il caso diventa un test di §8.4 | test |

**Chiusura:** ogni rifiuto di `section` del loader è raggiungibile dall'editor e porta all'entità giusta.

### GE‑9 — Integrazione nella GUI, file, documentazione — M

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑9‑1 | Tab "Disegno | YAML | Risultati" con lo stesso documento: modifica in un tab = aggiornamento negli altri; conflitto (YAML di testo non valido mentre si disegna) gestito senza perdere nessuna delle due versioni | e2e |
| GE‑9‑2 | Apri/salva (File System Access API dove c'è, download altrimenti); indicatore "modificato"; avviso alla chiusura con modifiche non salvate | e2e |
| GE‑9‑3 | "Nuova sezione" da modello vuoto: documento minimo **senza valori inventati** (solo chiavi strutturali; materiali, `mesh_size` ecc. da dichiarare) | test: il documento nuovo viene rifiutato dal loader con i messaggi attesi finché non è completo |
| GE‑9‑4 | Analizza dal disegno (`/api/analyze`) senza passare dal testo | e2e |
| GE‑9‑5 | Scorciatoie da tastiera documentate (overlay `?`) | e2e |
| GE‑9‑6 | `docs/user_guide/section_editor.rst`: flusso, strumenti, input numerico, snap, regola "nessun default", limiti (§5.6) | build Sphinx senza warning |
| GE‑9‑7 | Accessibilità di base: focus da tastiera su toolbar e pannelli, contrasto, nomi ARIA | controllo axe‑core nell'e2e (nessuna violazione "serious") |

**Chiusura (fine prima release):** checkpoint **CP‑G3** con l'utente (§9): sessione di prova guidata su 3 sezioni reali scelte dall'utente.

### GE‑10 — Import DXF — M (seconda release)

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑10‑1 | `ezdxf` nell'extra `[gui]` (D‑G12); licenza in `THIRD_PARTY_LICENSES` (EXE 01 X‑5) | build exe senza warning |
| GE‑10‑2 | `POST /api/import/dxf`: file + mappatura dichiarata `{layer → ruolo (contorno, foro, zona:<materiale>, barre, ignora)}` + **unità dichiarate** (`$INSUNITS` letto e mostrato, mai assunto) | test con DXF di prova generati da `ezdxf` nei test |
| GE‑10‑3 | Entità supportate: `LWPOLYLINE`/`POLYLINE` chiuse, `CIRCLE` (→ barra con diametro = 2R), `LINE` concatenate in anelli chiusi (con tolleranza dichiarata), `ARC` approssimato con `segments_per_quadrant` dichiarato; tutto il resto elencato come "ignorato" con il conteggio | test per tipo, test "entità ignorate" |
| GE‑10‑4 | Anteprima prima dell'import, con elenco di ciò che viene creato | e2e |
| GE‑10‑5 | `Sezione.dxf` (root, tracciato in git **[misura]**) come caso reale | import riuscito, risultato rivisto dall'utente |

### GE‑11 — Export e quote — M (seconda release)

| Item | Lavoro | Chiusura |
|---|---|---|
| GE‑11‑1 | Export SVG/PNG del disegno (vettoriale, scala dichiarata) | test: SVG valido, dimensioni attese |
| GE‑11‑2 | Export DXF (via `ezdxf`, endpoint inverso): contorno, fori, zone su layer, barre come cerchi | round‑trip DXF → import → stessa sezione |
| GE‑11‑3 | Quote lineari/allineate e copriferro come **annotazioni di vista** (non nello YAML, P‑G2), salvate nel `localStorage` per file | test |
| GE‑11‑4 | Blocchi riutilizzabili (gabbia salvata come frammento YAML di `rebars`) | test |

---

## 8. Programma di test e validazione

### 8.1 Livelli

| Livello | Strumento | Dove | Quando gira |
|---|---|---|---|
| U — unitari kernel, modello, documento, comandi | Vitest | `web/src/**/*.test.js` | ogni modifica (`npm test`, < 10 s) |
| P — proprietà | `fast-check` in Vitest | idem | ogni modifica; 1000 casi; seed nel report |
| X — incrociati JS ↔ Python | fixture JSON da `tools/gui_fixtures.py` + test Vitest; YAML scritto da Node + test pytest | `web/test/fixtures/` (generate, non tracciate), `tests/test_gui_roundtrip.py` | per item che tocca forme, modello o rifiuti |
| A — API | pytest | `tests/test_server.py` esteso | come oggi |
| E — end‑to‑end | `pytest-playwright`, marcatore `gui` | `tests/gui/` | per fase; nella suite completa PRE/POST |
| V — visivi | screenshot Playwright **solo come materiale del ledger** per revisione umana, non come asserzioni (fragili fra macchine) | `handoff/` | chiusura di fase |
| F — fingerprint | `numeric_fingerprint` | come in campagna | ogni fase: INERT |

### 8.2 Fixture e dati

- **Esempi reali:** tutti i file di `examples/` (inventario GE‑0‑2).
- **Sintetici:** generatore di sezioni casuali valide (`fast-check`) e di casi limite (vertici quasi coincidenti, lati lunghissimi e corti, coordinate grandi 1e5 mm e piccole 1e‑3 mm, fori tangenti al contorno, barre sul bordo).
- **DXF di prova** (GE‑10): generati nei test con `ezdxf`, mai scaricati.
- **Stress:** sezione con 2000 vertici / 1000 barre (GE‑4‑5).

### 8.3 Invarianti (ognuno è un test)

| ID | Invariante |
|---|---|
| R‑1 | Apri + salva senza modifiche → testo identico byte per byte |
| R‑2 | Qualsiasi modifica fatta nell'editor cambia **solo** il nodo `section` (e i riferimenti di GE‑7‑7, solo su conferma) |
| R‑3 | Per ogni esempio: sezione caricata da `load_yaml` dallo YAML riscritto == sezione dall'originale (vertici, barre, cavi, zone, `==` sui float) |
| R‑4 | Undo di tutta la storia → modello iniziale; redo di tutta la storia → modello finale |
| R‑5 | Nessun campo obbligatorio compare nello YAML se l'utente non l'ha dichiarato (test: per ogni strumento, YAML prodotto con campi vuoti → chiavi assenti) |
| R‑6 | `toWorld(toScreen(p)) == p`; lo zoom non altera coordinate del modello |
| R‑7 | Anteprima JS di ogni forma parametrica == poligono Python entro 1e‑9 mm |
| R‑8 | Esplodere una forma in `custom` non cambia la sezione per il loader |
| R‑9 | Fingerprint INERT a ogni fase |
| R‑10 | Nessuna richiesta di rete verso host esterni (GE‑1‑8) |

### 8.4 Matrice dei rifiuti gemelli (JS ↔ Python)

Per ogni controllo locale esiste lo stesso caso nel loader. Il test verifica che **entrambi** rifiutino (o entrambi accettino):

| Caso | Rifiuto Python | Controllo JS |
|---|---|---|
| barra `embedded` fuori dal contorno | `_refuse_embedded_elements_outside` | `polygon.covers(p, 1e-6)` |
| barra sul bordo | accettata (bordo incluso) | accettata |
| `mesh_size` ≥ lato corto | `load_yaml` (R‑33) | stesso confronto |
| dimensione parametrica ≤ 0 | `_require_positive` | stesso |
| `circle` senza `segments_per_quadrant` | `_declared_segments_per_quadrant` | strumento bloccato |
| chiave sconosciuta in `params` | `_refuse_unknown_keys` | l'editor non può crearla; test che non la crei |
| barra senza `x` con `n_bars > 1` | `_refuse_rebars_without_x` | l'editor scrive sempre `x` (ogni barra disegnata ha una posizione) |
| materiale inesistente | `Rebar material ... not found` | lista chiusa dei materiali del documento |
| contorno autointersecante | **[da misurare in GE‑0]**: shapely accetta un poligono non valido? Se sì, è un buco del loader da riportare alla campagna, non da coprire nel JS | controllo locale |

L'ultima riga è un esempio del motivo per cui il JS non è il validatore: se il controllo locale trova qualcosa che il loader accetta, si riporta (stop‑and‑report), non si decide nell'editor.

### 8.5 Tolleranze

| Grandezza | Tolleranza | Motivo |
|---|---|---|
| Round‑trip YAML | 0 (testo) / 0 (float) | il numero non toccato non si riscrive |
| Forme JS vs Python | 1e‑9 mm assoluto | stesse formule, ordine delle operazioni può differire (`Math.cos` vs `numpy.cos`) |
| Contenimento | 1e‑6 mm, uguale al loader | stessi casi di bordo |
| Generatori (barre su lato, circonferenza) | 1e‑9 mm vs oracolo a mano | |

### 8.6 Non regressione

- La suite Python esistente resta verde a ogni fase (l'editor non tocca la meccanica).
- Gli e2e di GE‑1‑7 (GUI attuale) restano nella suite per sempre.
- `tests/test_server.py` copre il nuovo `_resolve_web_dir` e, da GE‑10, `/api/import/dxf`.

---

## 9. Checkpoint e stop‑and‑report

| Checkpoint | Quando | Cosa decide l'utente |
|---|---|---|
| CP‑G0 | fine GE‑0 | D‑G0…D‑G12 |
| CP‑G1 | fine GE‑4 | aspetto del viewport (screenshot), budget prestazioni, D‑G4 confermata o cambiata |
| CP‑G2 | fine GE‑6 | ergonomia degli strumenti di disegno su un caso reale dell'utente |
| CP‑G3 | fine GE‑9 | prima release accettata; via libera per GE‑10/11 |

**Fermarsi e riferire se:**
- il round‑trip R‑1 o R‑3 fallisce su un esempio e la causa non è nell'editor;
- un controllo locale e il loader non sono d'accordo (§8.4);
- una funzione richiede una chiave nuova nel contratto YAML (es. D‑G7 (b)): è una decisione di campagna, non dell'editor;
- serve modificare `src/` oltre a quanto previsto in P‑G10;
- il budget di prestazioni (GE‑4‑5) fallisce;
- `/api/inspect` supera 200 ms sugli esempi tipici.

---

## 10. Rischi

| Rischio | Mitigazione |
|---|---|
| Il contratto `section` cambia dopo l'avvio | partenza dopo la Fase 49 (D‑G0); test R‑3 su tutti gli esempi segnala subito la deriva |
| Doppia logica di validazione JS/Python che diverge | P‑G1: il JS dà solo feedback; matrice dei gemelli §8.4 |
| Perdita di commenti o formattazione dell'utente | libreria `yaml` Document, riscrittura del solo nodo `section`, R‑1 |
| Default che si infilano dall'interfaccia | P‑G4, R‑5, test per ogni strumento |
| SVG lento su sezioni grandi | budget misurato in GE‑4, uscita verso canvas (D‑G4 b) |
| Toolchain Node che si aggiunge a un progetto Python | Node solo per sviluppo e build; bundle generato; `package-lock.json` tracciato; build dell'exe (X‑5) chiama `npm ci && npm run build` |
| E2E fragili | selettori `data-testid`, nessuna asserzione sui pixel, attese su stato e non su tempi |
| Precisione: coordinate sporcate dallo zoom o dallo snap | P‑G6, R‑6; snap restituisce coordinate esatte del bersaglio, non del cursore |
| Peso del bundle | budget nel ledger (obiettivo indicativo ≤ 3 MB minificato senza Plotly); Plotly già presente oggi |
| Licenze delle librerie JS | `SOURCES.txt` con licenza e SHA256 per ogni pacchetto vendorizzato; solo MIT/ISC/BSD/OFL; il controllo si integra con `THIRD_PARTY_LICENSES` di EXE 01 |

---

## 11. Prompt

Formato come `handoff/PROMPT_FASE_44.md` e ROADMAP_CRACK_01 §11. Sostituire `<…>` al momento della pianificazione. Ogni prompt termina con le due righe permanenti:

> In chat: italiano, solo misure, decisioni, blocchi di codice.
> **Istruzione permanente:** quando scrivo «Continua», riprendi esattamente dal punto in cui ti eri fermato, senza riassunti né ripetizioni.

### P‑GE0 — Misura e decisioni

```
# GenSec — Phase GE-0 (section editor): measure, inventory, decisions

You are GenSec's lead developer. This phase writes NO code in src/ or web/.
Read first: roadmap/ROADMAP_GUI_EDITOR_01.md (all), roadmap/ROADMAP_EXE_01.md §1 (D-X3),
the last ledger and recap in handoff/.

Items GE-0-1 … GE-0-5 (ROADMAP_GUI_EDITOR_01 §7).
- GE-0-1: re-measure §4 on main. Every [misura] mark confirmed or corrected with file:line.
- GE-0-2: inventory every file in examples/ (shape, vertices, holes, zones, bars, tendons,
  extra section keys, YAML anchors, section_ops references). Table in the ledger.
- GE-0-3: list every refusal reachable from the 'section' block in io_yaml.py and whether its
  message carries the element path. Also: does load_yaml accept a self-intersecting custom
  outline? Measure with a 4-vertex bow-tie; if yes, stop-and-report (§8.4).
- GE-0-4: time /api/inspect on 5 examples, cold and warm cache, mean and p95.
- GE-0-5: present D-G0 … D-G12 with the measures and a recommendation each. STOP for CP-G0.

Deliverables: handoff/<NN>_0-GENSEC_LEDGER_<NN>.md, handoff/<NN>_1-…RECAP.md. No commit of
anything outside handoff/. No push.
```

### P‑GE1 — Toolchain e GUI offline

```
# GenSec — Phase GE-1 (section editor): toolchain, offline GUI, no behaviour change

Read first: ROADMAP_GUI_EDITOR_01 §2 (verify E-G1, E-G3, E-G4 on main; stop if open), §3, §4.1,
§6 as ratified, §7 GE-1. ROADMAP_EXE_01 X-4 and F-1.

Order is binding: GE-1-6 and GE-1-7 (e2e infrastructure and non-regression tests of the CURRENT
GUI) are written and green BEFORE any file of web/ is moved. Then GE-1-1 … GE-1-5, GE-1-8.
No logic change in the frontend: a diff that changes behaviour is a defect of this phase.
Measure time to first render before and after (same machine, 5 runs, median).

Closure: pytest -m gui green before and after; no external request (GE-1-8); fingerprint INERT;
suite PRE/POST full, targeted per item. Ledger + recap. No push.
```

### P‑GE2 — Documento e modello

```
# GenSec — Phase GE-2 (section editor): YAML document and SectionModel, exact round-trip

Read first: ROADMAP_GUI_EDITOR_01 §3.2 (P-G1, P-G2, P-G3, P-G4), §4.3, §5.2, §5.3, §5.6, §7 GE-2,
§8.3 (R-1, R-3), the GE-0 inventory in handoff/.
Read io_yaml.py section parsing (_build_polygon, _shape_polygon, _parse_rebars, _parse_tendons,
material_zones loop in load_yaml) before writing the model: the model mirrors the contract,
it does not reinterpret it.

Items GE-2-1 … GE-2-7. tools/gui_fixtures.py writes fixtures from load_yaml; it imports gensec
read-only and never changes a number. A round-trip failure on an example is stop-and-report
if the cause is outside web/.

Closure: R-1 and R-3 on every example; 1000 fast-check cases green; e2e of GE-1 green;
fingerprint INERT. Ledger + recap. No push.
```

### P‑GE3 — Kernel geometrico

```
# GenSec — Phase GE-3 (section editor): geometry kernel

Read first: ROADMAP_GUI_EDITOR_01 §5.4, §7 GE-3, §8.4, §8.5; src/gensec/geometry/primitives.py
(all factories), _refuse_embedded_elements_outside and the mesh_size check in io_yaml.py.

web/src/kernel/ must not import React or touch the DOM (gate script in the ledger).
geom/shapes is a 1:1 port of primitives.py: cross-test against Python fixtures over a parameter
grid including edge values; 1e-9 mm. Every local check has a twin case run through load_yaml
(§8.4); a JS/Python disagreement is stop-and-report, never resolved in JS.

Closure: kernel coverage >= 95 % lines; benchmarks of GE-3-5 in the ledger; fingerprint INERT.
```

### P‑GE4 — Viewport

```
# GenSec — Phase GE-4 (section editor): read-only viewport

Read first: ROADMAP_GUI_EDITOR_01 §5.1, §5.7, §7 GE-4, D-G4 as ratified; web/js/plots.jsx
SectionPreview (to be replaced).

Replace SectionPreview with SectionCanvas. Compare against /api/plot/section on NUMBERS
(bounding box, bar centres), not pixels. Run the GE-4-5 performance budget on the synthetic
stress section; if it fails, STOP for CP-G1 with the numbers and D-G4 (b).
Screenshots of every example go to the ledger for the user's review (CP-G1).
```

### P‑GE5 — Selezione, comandi, input numerico

```
# GenSec — Phase GE-5 (section editor): selection, command stack, numeric editing

Read first: ROADMAP_GUI_EDITOR_01 §3.2 (P-G4, P-G6, P-G7), §5.5, §7 GE-5, §8.3 (R-2, R-4, R-5).

Every model change goes through CommandStack: a component that mutates the model directly is a
defect. Command-line grammar: write the 40+ case table first (as a test), then the parser.
Deleting an element referenced by section_ops or prestress_actions is refused with the referrer
named. Expected YAML files for e2e live in tests/gui/expected/.
```

### P‑GE6 — Strumenti di disegno

```
# GenSec — Phase GE-6 (section editor): drawing tools

Read first: ROADMAP_GUI_EDITOR_01 §3.2 (P-G4, P-G5), D-G7 as ratified, §7 GE-6.

Each tool is an explicit state machine tested as a transition table without a browser.
Parametric shapes stay parametric (P-G5). Circle/annulus do not proceed without a declared
segments_per_quadrant; the dialog quotes the loader's explanation. Closure test: redraw
example_custom.yaml and example_tee.yaml from scratch with editor commands only; load_yaml gives
the same section (R-3). STOP for CP-G2 with a session on a section chosen by the user.
```

### P‑GE7 — Armature e cavi

```
# GenSec — Phase GE-7 (section editor): reinforcement and tendons

Read first: ROADMAP_GUI_EDITOR_01 §1.4 (no design), §3.2 (P-G4), §4.3 rebars/tendons rows,
§7 GE-7; io_yaml.py _parse_rebars, _parse_tendons, _refuse_rebars_without_x,
_refuse_embedded_elements_outside, _union_name_map.

No generator fills a material, diameter, area, cover, embedded or bonded the user did not
declare (R-5). Hand oracles for every generator position (1e-9 mm). Renames that touch
references outside 'section' happen only on explicit confirmation showing every line touched.
```

### P‑GE8 — Validazione dal vivo

```
# GenSec — Phase GE-8 (section editor): live validation and error-to-entity linking

Read first: ROADMAP_GUI_EDITOR_01 §3.2 (P-G1, P-G10), §7 GE-8, §8.4; the GE-0-3 refusal table.

The only src/ change allowed is GE-8-4: adding the element path to refusal messages that lack it,
without changing the rest of the message; a test per message. Fingerprint INERT, suite PRE/POST.
Every section refusal of the loader must be reachable from the editor and select the right entity.
```

### P‑GE9 — Integrazione, file, documentazione

```
# GenSec — Phase GE-9 (section editor): integration, files, docs, first-release closure

Read first: ROADMAP_GUI_EDITOR_01 §7 GE-9, §9.

"New section" creates a document with structural keys only: no invented material, mesh_size or
value of any kind (test that the loader refuses it with the expected messages until completed).
Docs in docs/user_guide/section_editor.rst; Sphinx build without warnings. axe-core: no serious
violation. STOP for CP-G3: guided session on 3 real sections chosen by the user.
```

### P‑GE10 / P‑GE11 — DXF, export, quote

```
# GenSec — Phase GE-10 (section editor): DXF import    [GE-11: export and dimensions, same shape]

Read first: ROADMAP_GUI_EDITOR_01 §7 GE-10, D-G12; ROADMAP_EXE_01 §0.4 (licences).

Units are declared by the user; $INSUNITS is shown, never assumed. Layer→role mapping is declared;
nothing is imported by guess. Unsupported entities are listed with counts. Test DXFs are generated
in the tests with ezdxf. Sezione.dxf (repo root) is the real-case check, reviewed by the user.
```

---

## 12. Appendice

### 12.1 Struttura dei file prevista

```
web/
  index.html                 # solo <script src="dist/app.js">
  package.json, package-lock.json
  build.mjs                  # esbuild
  vendor/SOURCES.txt         # licenze e SHA256
  src/
    main.jsx
    app/ …                   # componenti esistenti migrati (GE-1)
    editor/
      SectionCanvas.jsx, Toolbar.jsx, PropertyPanel.jsx, VertexTable.jsx,
      CommandLine.jsx, ProblemsPanel.jsx, StatusBar.jsx
      tools/ select.js, polyline.js, rect.js, circle.js, shape.js, zone.js,
             bar.js, barLine.js, barEdge.js, barCircle.js, tendon.js, measure.js
    kernel/                  # nessun import di React/DOM (P-G8)
      geom/ vec.js, polygon.js, offset.js, shapes.js, snap.js, hit.js
      view/ transform.js
      model/ sectionModel.js, fromYaml.js, toYaml.js
      doc/ yamlDocument.js
      commands/ commandStack.js, commands.js
      check/ localChecks.js
  test/ fixtures/ (generate)
  dist/ (generato, in .gitignore)
tools/gui_fixtures.py
tests/gui/ conftest.py, test_ge1_regression.py, test_ge4_viewport.py, …, expected/
tests/test_gui_roundtrip.py
docs/user_guide/section_editor.rst
```

### 12.2 Scheletro del ledger di fase

```
# GE-<n> — <titolo> — LEDGER

Tree: <branch> @ <sha>   Data: <yyyy-mm-dd>
Decisioni applicate: D-G…
Item | Stato | Test (file::nome) | Misure | Note
Fingerprint: PRE <hash> / POST <hash> → INERT
Suite: PRE <n passed> / POST <n passed>; npm test <n>; pytest -m gui <n>
Stop-and-report aperti: …
Prossima fase: …
```

### 12.3 Rapporto con le altre roadmap

| Roadmap | Punto di contatto |
|---|---|
| EXE 01 | GE‑1 chiude X‑4 (D‑X3 = b) e F‑1; X‑5 aggiunge `npm ci && npm run build` al build; licenze JS in `THIRD_PARTY_LICENSES`; `ezdxf` nell'exe solo se GE‑10 è fatta |
| CLEANUP 01 | nessuna sovrapposizione su `web/`; da verificare in GE‑0 |
| CRACK 01 | nessuna: l'editor non produce `sls.crack_control`. Il copriferro dei generatori di GE‑7 è solo geometria di posizionamento, non un dato normativo |
| REVIEW_02 | GE‑8‑4 tocca i messaggi di `io_yaml.py`: va fatta a campagna chiusa o concordata come modifica inerte |
