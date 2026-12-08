# ROADMAP EXE 01 — un `.exe` leggero per GenSec (Windows x64)

Bozza del 2026‑12‑07, da ratificare (§1). Tree di riferimento:
`claude_remerge` @ `62e2350`.

**Obiettivo.** Un utente Windows senza Python scarica uno zip, lo estrae e
lancia `gensec.exe run input.yaml` (e `gensec.exe gui`). Il risultato
numerico è **identico** a quello del sorgente; il pacchetto è il più
piccolo possibile senza toccare la meccanica.

**Non obiettivi.** Installer MSI, aggiornamento automatico, macOS/Linux,
riscrittura del frontend.

Questa roadmap è **parallela** alla campagna REVIEW_02 (Fasi 42–49) e non
ne riapre le decisioni. Le sue fasi si chiamano **X‑0 … X‑7** per non
collidere con la numerazione della campagna.

---

## 0. Stato misurato (sessione 2026‑12‑07)

### 0.1 Peso delle dipendenze in `.venv` (Python 3.13.13)

| Pacchetto | MB | Serve all'exe? |
|---|---:|---|
| llvmlite + numba | 103 + 19 | **No**: extra `[fast]`; `materials/concrete.py` e `steel.py` hanno già il fallback `njit` no‑op |
| scipy + scipy.libs | 96 + 20 | Sì, ma solo 4 usi (§0.2) |
| numpy + numpy.libs | 25 + 21 | Sì |
| matplotlib (+ PIL 15, fontTools 11, kiwisolver, contourpy) | 25 (+~27) | Sì (backend Agg) |
| pydantic + pydantic_core | 3.6 + 5.4 | Sì (`api.py`, dipendenza della libreria) |
| shapely (+libs), triangle | 5.7, 4.4 | Sì |
| fastapi, starlette, uvicorn | ~2.6 | Solo GUI |

Stima (da confermare in X‑1): build ingenua con numba ≈ 370 MB, senza
numba ≈ 250 MB. **Obiettivo indicativo dopo X‑3: onedir ≤ 150 MB, zip ≤
60 MB.** Il budget definitivo si fissa sui numeri di X‑1.

### 0.2 Uso di scipy (tutto il perimetro)

| Simbolo | Dove | Ruolo |
|---|---|---|
| `scipy.spatial.ConvexHull` | `solver/check.py`, `solver/capacity.py` (×3), `solver/convexity.py`, `output/plots.py` (×4) | **meccanica**: resta |
| `scipy.optimize.linprog` (HiGHS) | `solver/check.py:329` (centro di Chebyshev, D_max) | **meccanica**: resta; D1‑ii (Fase 46) aggiungerà un QP, quindi `optimize` resta comunque |
| `scipy.ndimage.median_filter`, `uniform_filter1d` | `output/plots.py:1531,1608` | solo grafici: sostituibili con numpy |
| `scipy.interpolate.interp1d(kind='linear')` | `output/plots.py:1712` | solo grafici: equivale a `np.interp` + NaN fuori intervallo |

### 0.3 Punti che si rompono una volta congelati

| # | Punto | Effetto nell'exe |
|---|---|---|
| F‑1 | `server._resolve_web_dir()` cerca `web/` via `Path(__file__).parent.parent.parent` e `cwd` | GUI senza frontend |
| F‑2 | `web/index.html` carica React **development**, Babel standalone, js‑yaml da unpkg e i font da Google | GUI vuota offline; JSX compilato nel browser a ogni apertura |
| F‑3 | `__version__` da `importlib.metadata`, fallback a `_version.py` non tracciato (`generate_version.py`) | `X.X.X` se il build dimentica il passo |
| F‑4 | `cli.py` importa matplotlib a livello di modulo | avvio lento anche per `--version`/`--help` |
| F‑5 | Due entry point (`gensec`, `gensec-gui`) | due exe o un sottocomando |
| F‑6 | `uvicorn[standard]` porta httptools, websockets, watchfiles, colorama | peso inutile per un server locale |

Nessun `multiprocessing` (solo `ThreadPoolExecutor` in `capacity.py`):
nessun problema di `freeze_support`.

### 0.4 Licenze: bloccante da leggere prima di distribuire

- **`triangle`**: il wrapper è libero, ma il codice C di J. R. Shewchuk
  che contiene **vieta l'uso commerciale senza permesso dell'autore**.
  Un exe che lo include **non può** essere venduto sotto
  `COMMERCIAL_LICENSE.md` senza quel permesso. Per una distribuzione AGPL
  gratuita va verificato il testo esatto. → D‑X4 (esito: solo nella
  versione non commerciale, escluso da ogni vendita).
  Uso nel codice: solo `geometry.py::_mesh_triangular`, import locale con
  errore esplicito se manca; nessun esempio in `examples/` lo usa
  (lo usano solo le probe di R‑5 in `tests/review/`).
- **GEOS** (in shapely) è LGPL‑2.1: va bene con il collegamento dinamico
  (onedir lascia la DLL sostituibile), ma va dichiarato.
- AGPL: lo zip deve contenere o indicare il **sorgente corrispondente**
  (tag git del build) e `THIRD_PARTY_LICENSES.txt` (numpy, scipy, OpenBLAS,
  Qhull, HiGHS, matplotlib, Pillow, shapely/GEOS, triangle, pydantic,
  fastapi/starlette/uvicorn, PyYAML, Python).

---

## 1. Decisioni

### 1.0 Esito (utente, 2026‑12‑07)

| ID | Esito |
|---|---|
| D‑X1 | **(a) Ratificata**: PyInstaller, modalità `onedir` (una cartella), zip come artefatto. |
| D‑X2 | Aperta. |
| D‑X3 | Aperta. |
| D‑X4 | **`triangle` è escluso da qualsiasi vendita, in modo permanente.** Il mesher è opzionale (`mesh_method: triangle`; default `grid`) e non vitale, quindi esiste solo nella versione non commerciale (AGPL), con la licenza di Triangle nel pacchetto. Qualsiasi build commerciale si fa **senza** `triangle`: `mesh_method: triangle` viene rifiutato con un messaggio che nomina il mesher e il motivo, mai sostituito in silenzio da `grid`. Nessun permesso da chiedere a Shewchuk. |
| D‑X5 | **Tardi**: tutta la roadmap, X‑1 compresa, parte quando le funzionalità previste sono dentro (non prima della fine della Fase 49). Una misura fatta oggi sarebbe da rifare. |
| D‑X6 | Aperta (spiegazione data all'utente; raccomandazione: nessuna firma). |

### 1.1 Proposte originali

Prima opzione = raccomandazione.

| ID | Domanda | Raccomandazione | Alternative |
|---|---|---|---|
| D‑X1 | Strumento | **(a) PyInstaller ≥ 6, modalità `onedir`**, zip come artefatto. Avvio rapido (nessuna estrazione in `%TEMP%` a ogni lancio), meno falsi positivi antivirus, DLL LGPL sostituibili. | (b) `onefile`: un solo file ma 2–5 s di estrazione a ogni avvio e più falsi positivi. (c) Nuitka: forse più veloce, build lunghi e fragili con scipy; solo come esperimento in X‑7. |
| D‑X2 | Un exe o due | **(a) Un solo `gensec.exe` con sottocomando `gui`**, che richiama `server.serve`. `gensec-gui` resta per `uv run`. | (b) Due exe nello stesso onedir (`MERGE` di PyInstaller). |
| D‑X3 | GUI offline | **(a) Vendorizzare** React/ReactDOM **production**, js‑yaml e Babel standalone in `web/vendor/`; font di sistema come fallback. Nessuna toolchain Node. | (b) Precompilare il JSX (esbuild) e togliere Babel (−3 MB, avvio GUI più rapido), aggiungendo una toolchain. (c) Lasciare la GUI online. |
| D‑X4 | `triangle` | **(a) Leggere la licenza di Triangle e decidere prima di X‑5**: se l'exe sarà venduto, o permesso scritto di Shewchuk o build senza `triangle` (il mesher `triangle` viene rifiutato con un messaggio che lo nomina, mai sostituito in silenzio: principio "nessun default"). | (b) Exe solo AGPL gratuito, `triangle` incluso, con la licenza nel pacchetto. |
| D‑X5 | Quando | **(a) X‑0/X‑1 subito** (solo misura, nessun file in `src/`); X‑2…X‑4 **fra due fasi della campagna**, con `numeric_fingerprint` **INERT**; primo zip pubblico **dopo la Fase 49**. | (b) Tutto dopo la Fase 49. |
| D‑X6 | Firma del codice | **(a) Nessuna firma per ora**: si documenta l'avviso SmartScreen e si pubblica lo SHA256. | (b) Certificato OV/EV (costo annuo). |

---

## 2. Fasi

Ogni fase si chiude con: suite verde (`pytest tests -q`), e per le fasi
che toccano `src/` `numeric_fingerprint` **INERT** contro la fotografia
presa all'inizio della fase.

### X‑0 — Ratifica
Ratificare D‑X1 … D‑X6. Leggere la licenza di Triangle (D‑X4).
**Chiusura:** tabella §1 con gli esiti, come in REVIEW_02 §1.0.

### X‑1 — Build ingenua e misura (nessuna modifica a `src/`)
1. `pyinstaller` nel gruppo `dev` (versione fissata in `uv.lock`).
2. `gensec.spec` minimo, `onedir`, entry `src/gensec/__main__.py`,
   `generate_version.py` lanciato prima.
3. Misurare e registrare in `roadmap/EXE_LEDGER.md`:
   dimensione onedir e zip; MB per pacchetto (`du` su `_internal/`);
   tempo di `gensec.exe --version` e di `run` su 3 esempi (freddo/caldo);
   esito su tutti i 19 `examples/`.
4. Confronto output exe vs sorgente sugli esempi (stesso `n_points`,
   stessa cartella di tolleranze): JSON/CSV identici.

**Chiusura:** ledger con la baseline; budget di X‑3 fissato sui numeri.
Se un esempio diverge, la divergenza si spiega prima di proseguire.

### X‑2 — Correttezza da congelato (tocca `src/`, meccanica inerte)
1. **F‑1**: `_resolve_web_dir()` cerca prima `Path(sys._MEIPASS) / "web"`
   quando `getattr(sys, "frozen", False)`; test con `monkeypatch` di
   `sys.frozen`/`sys._MEIPASS`.
2. **F‑3**: il build fallisce se `_version.py` manca o vale `X.X.X`;
   `gensec.exe --version` stampa la versione git. Estendere
   `tests/test_phase42_version.py` invece di aggiungere un file.
3. **F‑4**: in `cli.py` import di matplotlib (e di `output`) spostato nei
   rami che disegnano; `matplotlib.use('Agg')` resta prima del primo
   `pyplot`. Test: `python -X importtime -m gensec --version` non carica
   `matplotlib`.
4. **F‑5** (se D‑X2 = a): sottocomando `gui` in `cli.py` che chiama
   `server.serve` con import locale di fastapi; messaggio chiaro se le
   dipendenze GUI mancano.

**Chiusura:** fingerprint INERT; `gensec --version` sotto 1 s dal
sorgente.

### X‑3 — Dieta delle dipendenze
1. Escludere nello spec: `numba`, `llvmlite`, `tkinter`, `IPython`,
   `pytest`, `setuptools`, `setuptools_scm` (serve solo a build time:
   spostarlo da `dependencies` al build‑system, verificando che nessun
   modulo lo importi a runtime), backend matplotlib non Agg.
2. **F‑6**: `uvicorn` senza `[standard]` nel build dell'exe.
3. Sostituire in `output/plots.py` `median_filter`, `uniform_filter1d` e
   `interp1d` con numpy (helper privati in `output/`). Test di
   equivalenza numerica sugli array, non sulle immagini, con i bordi
   (`mode` di ndimage) riprodotti esattamente.
4. Escludere i sottopacchetti scipy non importati (`io`, `signal`,
   `stats`, `fft`, `integrate`, `ndimage`, `interpolate`, …) **solo dopo**
   aver letto l'albero di import reale di `scipy.spatial` +
   `scipy.optimize` (`-X importtime` o `modulegraph` di PyInstaller): un
   escluso che serve rompe a runtime, non al build.
5. Niente UPX su DLL di numpy/scipy/OpenBLAS (si rompono e aumentano i
   falsi positivi).
6. Rimisurare e aggiornare il ledger.

**Chiusura:** dentro il budget di X‑1; output exe identico al sorgente
sui 19 esempi; fingerprint INERT.

### X‑4 — GUI offline (se D‑X3 = a/b)
1. Copiare in `web/vendor/` le build **production** di React 18.3.1,
   ReactDOM, js‑yaml 4.1.0, Babel 7.29.0 (versioni identiche a oggi), con
   le loro licenze e gli SHA256 in `web/vendor/SOURCES.txt`.
2. `index.html` punta a `vendor/`; font: stack di sistema come fallback.
3. Smoke test: `gensec.exe gui --no-browser`, `GET /` = 200, `GET` di
   un'API = 200, nessuna richiesta esterna (log del server).

**Chiusura:** GUI funzionante a rete disattivata.

### X‑5 — Build riproducibile e pacchetto
1. `tools/build_exe.ps1`: `uv sync --frozen` → `generate_version.py` →
   `pyinstaller gensec.spec --clean` → zip
   `dist/gensec-<versione>-win64.zip` + `.sha256`.
2. `gensec.spec` tracciato; `build/`, `dist/` in `.gitignore`.
3. Nello zip: `LICENSE`, `NOTICE`, `THIRD_PARTY_LICENSES.txt` (raccolte
   dallo script dai metadati dei pacchetti, non scritte a mano),
   `README_EXE.txt` (uso, avviso SmartScreen, SHA256, tag del sorgente
   corrispondente), `examples/`.
4. Icona e metadati di versione Windows (`version_file`) generati dalla
   stessa versione git.

**Chiusura:** due build dallo stesso commit danno lo stesso elenco di file
e la stessa versione; nessuna licenza mancante rispetto ai pacchetti
presenti in `_internal/`.

### X‑6 — Suite sull'exe
`tests/frozen/`, marcatore `frozen`, saltata se `dist/` manca:
- `--version` coerente con `git describe`;
- i 19 esempi: output identico al sorgente (riuso dei confronti di X‑1);
- un input con errore di dichiarazione: stesso messaggio e stesso codice
  di uscita del sorgente (i rifiuti della campagna devono sopravvivere al
  congelamento);
- smoke GUI di X‑4;
- budget: dimensione onedir e tempo di `--version` sotto le soglie del
  ledger (falliscono se si sfora: la leggerezza è un requisito, non un
  auspicio).

**Chiusura:** `pytest -m frozen` verde sul build di X‑5.

### X‑7 — Distribuzione
1. `docs/user_guide/installation.rst`: sezione "Eseguibile Windows".
2. Prova su una macchina Windows pulita (o Windows Sandbox) senza Python.
3. Controllo antivirus: **lo decide l'utente** (caricare l'exe su un
   servizio esterno lo pubblica).
4. Release: lo fa l'utente, solo fuori dall'orario 9–18 (D10); Claude prepara solo zip,
   SHA256 e note.
5. Facoltativo: esperimento Nuitka sullo stesso spec logico, confronto di
   dimensione e avvio nel ledger; si adotta solo se migliora entrambi.

---

## 3. Rischi

| Rischio | Mitigazione |
|---|---|
| Un sottopacchetto scipy escluso serve a runtime | X‑3.4 legge l'albero di import reale; X‑6 esegue tutti gli esempi |
| Output dell'exe diverso dal sorgente (BLAS diversa, numba assente) | Confronto identico in X‑1 e X‑6; numba è già opzionale e la fingerprint di riferimento va presa **senza** numba |
| Falsi positivi antivirus | onedir, niente UPX, SHA256 pubblicato; firma rinviata (D‑X6) |
| Licenza Triangle incompatibile con la vendita | D‑X4 prima di X‑5 |
| Conflitti con la campagna REVIEW_02 | Solo modifiche meccanicamente inerti, fra due fasi, fingerprint INERT |
