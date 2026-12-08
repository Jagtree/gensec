# ROADMAP CLEANUP 01 — pulizia della struttura del repository

Bozza del 2026‑12‑07, da ratificare (§1). Tree di riferimento:
`claude_remerge` @ `62e2350`.

**Obiettivo.** Una radice leggibile (solo ciò che un visitatore di GitHub
si aspetta), nessun output generato in git, un solo changelog, script di
sviluppo raccolti, benchmark numba funzionante e onesto.

**Non obiettivi.** Riscrivere la storia git; toccare `src/` oltre a
docstring; rinumerare test o tool usati dalla campagna REVIEW_02.

Parallela a REVIEW_02 (Fasi 42–49) e a EXE 01 (X‑0…X‑7); non ne riapre
le decisioni. Fasi **P‑0 … P‑7**. Nessuna fase tocca la meccanica:
`numeric_fingerprint` deve restare **INERT** dopo ogni fase.

---

## 0. Stato misurato (sessione 2026‑12‑07)

### 0.1 Radice

~35 file tracciati in radice, di cui una dozzina pertinenti
(`README.md`, `LICENSE`, `NOTICE`, `CLA.md`, `COMMERCIAL_LICENSE.md`,
`CONTRIBUTING.md`, `pyproject.toml`, `uv.lock`, `.gitignore`,
`.coveragerc`, `gensec.code-workspace`). Il resto:

| Elemento | Stato | Riferimenti |
|---|---|---|
| `CHANGELOG_v0_2_0.md`, `_v0_3_0`, `_v0_3_2`, `_v0_3_3` | 4 file per release; l'ultimo è 0.3.3 ma esiste il tag `v0.4.0` | `README.md:324`, `docs/changelog.rst:8`, docstring di `tests/test_v030_regressions.py:11` |
| `docs/changelog.rst` | sezione "Unreleased" ferma alla Fase 8 Task 3 | — |
| `gensec_audit_20261028.zip` (2,2 MB) | consegna una tantum | nessuno |
| `gensec_state_plots_boundary_files.tar.gz`, `state_plots_boundary.patch` | patch già applicata (`tests/test_state_plots_boundary.py` esiste) | nessuno |
| `tree_output.txt` + `gettree.py` | fotografia del 2026‑08‑29, cita ancora `gensec_phase24.bundle` | `tools/completion_marker.py:156` (`EXEMPT`) |
| `Sezione.dxf` | nessun riferimento nel codice, nei test o negli esempi | — |
| `lazy_all_examples.ps1`, `lazy_preparefor_git.ps1`, `lazy_run_prestress_tests_outofpytest.ps1`, `benchmark_numba_lazy_all_examples.ps1`, `profile_gensec.py`, `cloc.ps1`, `setup_licensing.py`, `generate_version.py` | script di sviluppo sparsi | `generate_version.py` è usato da EXE 01 X‑1 e da `lazy_preparefor_git.ps1`: **non** rimuoverlo |
| `validazione/Dati_AS.docx` | unico file nella cartella | — |
| `gensec_phase38.bundle` (11 MB) | ignorato, solo locale | — |

### 0.2 `results/` — 52 MB di output generato in git

234 file tracciati (`Pannello_187x30`, `Pannello_30x187`,
`section_trave_getto2`), per lo più CSV di fibra da 844 KB e PNG fino a
944 KB. Nessun test e nessun tool li legge (verificato con grep su
`tests/`, `src/`, `tools/`); solo un commento di `cloc.ps1` li chiama
"golden outputs". I riferimenti di confronto reali sono i fingerprint di
`tools/`.

### 0.3 `tests/`

~100 `test_*.py` raccolti da pytest, più 18 script `run_*_validation.py`
/ `*_falsification.py` nella stessa cartella, non raccolti e lanciati a
mano (`lazy_run_prestress_tests_outofpytest.ps1`).
`tests/review/` (probes, suite, oracles, baseline) è già ordinato.

### 0.4 `tools/`

17 `make_phase{19..38}_patcher.py`. **Non rimovibili**: unica sorgente
tracciata di `patchers/` (ignorata), usati da `test_phase17_tools`,
`test_phase19_hull`, `test_phase31_task_zero` e `selfcheck_inventory`
(verifica di REVIEW_02, nota "today‑add 2026‑12‑07").

### 0.5 Cartelle solo locali (ignorate)

`handoff/` (129 documenti), `claude/` (45 `Iter N`), `claude_scratch/`,
`patchers/`, `.fingerprints/` (60+ fotografie), `htmlcov/`,
`__pycache__/` in radice, `norms/`. Non inquinano GitHub ma rendono
disordinato il worktree.

### 0.6 Documentazione in deriva

- `REPO_MAP.md`: "25 file", "49 documenti", "ripartire da 12_10", P3
  ancora da fare. Già in REVIEW_02 O‑8.
- `docs/user_guide/examples.rst`: `uv run gensec examples/...` senza
  sottocomando `run`. Già in REVIEW_02 R‑57 / O‑6.
- Roadmap in due case: `audit/20261117/ROADMAP_POST_REVIEW_02.md` e
  `roadmap/` (non tracciata).

### 0.7 Numba

Solo i kernel di `Concrete`/`Steel` integrati usano numba
(`_HAS_NUMBA` in `materials/concrete.py` e `materials/steel.py`);
extra `fast = ["numba>=0.58"]`. In `.venv`: numba 0.65.0, llvmlite
0.47.0, Python 3.13.13.

**`benchmark_numba_lazy_all_examples.ps1` è rotto oggi:**
- cita `examples/example_v2.1.yaml`, il file è `example_v2_1.yaml`;
- il warm‑up `Concrete()` senza argomenti quasi certamente fallisce con i
  costruttori attuali;
- lancia `uv sync` due volte: disinstalla e reinstalla numba nel venv
  come effetto collaterale;
- misura il run CLI intero (plot e I/O inclusi), diluendo l'effetto.

**Misura della sessione** (`gensec run`, numba bloccato con
`sys.modules["numba"] = None`, stesso processo, n_points di default):

| Esempio | con numba | senza numba |
|---|---|---|
| `example_tee` | 14,5 s · 14,7 s | 16,1 s · 13,9 s |
| `example_biaxial_column` | 124,4 s · 162,3 s | 231,0 s (un solo run) |
| `example_composite_timeline` | — | — |

Esito: nessuna differenza misurabile sulla sezione uniassiale piccola;
~1,4–1,9× sul biassiale. Dispersione del 30 % fra due run identici:
indicativo, non preciso. 5 dei 12 run (secondo "senza" sul biassiale,
tutti e 4 su `example_composite_timeline`) non hanno stampato nulla:
causa non indagata. Le docstring dichiarano "~2–3×": cifra precedente
alle ottimizzazioni di v0.3.3 (active set, `n_scan` disaccoppiato), oggi
non confermata.

---

## 1. Decisioni

| Id | Domanda | Proposta |
|---|---|---|
| D‑P1 | `results/` | Togliere dal tracking (`git rm -r --cached`), ignorare. **Niente** riscrittura della storia (`git filter-repo`): repo pubblico con tag e workflow CLA; i 52 MB restano solo nella storia. |
| D‑P2 | Changelog | Un solo `CHANGELOG.md` in radice, dal più recente; `docs/changelog.rst` lo include (MyST o `literalinclude`). |
| D‑P3 | Script di sviluppo | Cartella `scripts/`. |
| D‑P4 | Runner di validazione fuori pytest | `tests/validation/`; convertire in test quelli ancora utili, gli altri restano script. |
| D‑P5 | Cartelle locali | Un'unica `_local/` ignorata (`handoff`, `claude`, `claude_scratch`, `.fingerprints`, `patchers`)? **Attenzione**: test e tool leggono `patchers/` e `.fingerprints/` per percorso. Alternativa: lasciarle dove sono. |
| D‑P6 | Casa delle roadmap | `roadmap/` tracciata per le roadmap trasversali; quelle di campagna restano accanto alla loro review in `audit/`. |
| D‑P7 | Numba | Resta extra opzionale (utile sui casi biassiali); docstring corrette; benchmark riscritto. Pesa su EXE 01 X‑3. |

---

## 2. Fasi

Ogni fase: un commit, suite verde, `numeric_fingerprint` INERT. Push solo
dall'utente, nell'orario 9–18.

### P‑0 — Ratifica
Esiti di D‑P1 … D‑P7 nella tabella §1.

### P‑1 — `results/` fuori da git
```powershell
git rm -r --cached results
Add-Content .gitignore "`n# Generated run output`nresults/"
git add .gitignore
git commit -m "Untrack results/: generated output, not source"
```
Aggiornare il commento di `cloc.ps1` ("golden outputs").
**Chiusura:** `git ls-files results` vuoto; cartella locale intatta.

### P‑2 — Avanzi in radice
Eliminare da git: `gensec_audit_20261028.zip` (o spostarlo in
`audit/20261031/` se va conservato), `gensec_state_plots_boundary_files.tar.gz`,
`state_plots_boundary.patch`, `tree_output.txt`, `gettree.py`.
Togliere `"tree_output.txt"` da `EXEMPT` in `tools/completion_marker.py`.
`Sezione.dxf` → `examples/` se è un input, altrimenti eliminato.
`validazione/Dati_AS.docx` → `tests/data/` o `docs/`.
Localmente: eliminare `gensec_phase38.bundle`.
**Chiusura:** `test_*completion*` e `selfcheck_inventory` verdi.

### P‑3 — `scripts/`
Spostare i `.ps1` e `profile_gensec.py`, `setup_licensing.py`,
`generate_version.py`, `cloc.ps1`; correggere i percorsi interni (sono
relativi alla radice: aggiungere `Set-Location (Split-Path $PSScriptRoot)`
o equivalente). Aggiornare EXE 01 X‑1 (cita `generate_version.py`).
**Chiusura:** ogni script lanciato una volta dalla nuova posizione.

### P‑4 — Un solo changelog
Fondere i 4 `CHANGELOG_v0_X_Y.md` in `CHANGELOG.md`; aggiungere la voce
`v0.4.0` (manca); svuotare la sezione "Unreleased" stantia di
`docs/changelog.rst` e farla includere il file. Correggere
`README.md:324` e la docstring di `tests/test_v030_regressions.py`.
**Chiusura:** `sphinx-build` senza warning nuovi; grep `CHANGELOG_v0` vuoto.

### P‑5 — `tests/validation/`
Spostare i 18 runner; aggiornare
`lazy_run_prestress_tests_outofpytest.ps1` (ora in `scripts/`) e
qualsiasi import relativo. Per ciascuno: convertito in test / tenuto
come script / eliminato, con motivo.
**Chiusura:** `pytest tests` raccoglie lo stesso numero di test di prima
più quelli convertiti.

### P‑6 — Benchmark numba
Sostituire `benchmark_numba_lazy_all_examples.ps1` con
`scripts/bench_numba.py`:
- nessun `uv sync`: numba disattivato nel processo con
  `sys.modules["numba"] = None` prima dell'import di `gensec`;
- misurare separatamente kernel di materiale, generazione del dominio e
  run CLI completo;
- ≥ 3 ripetizioni per configurazione, mediana e dispersione;
- esempi: uniassiale piccolo, biassiale, timeline;
- indagare i 5 run muti di §0.7.

Poi correggere le docstring di `concrete.py`, `steel.py` e
`docs/architecture/architecture_solver.rst`,
`docs/theory/constitutive_laws.rst`, `docs/user_guide/installation.rst`
con la cifra misurata ("dipende dalla sezione: ~1× … ~N×").
**Chiusura:** tabella dei risultati registrata qui; input per EXE 01 X‑3.

### P‑7 — Cartelle locali e mappa
Secondo D‑P5. Riscrivere `REPO_MAP.md` sul tree finale (coordinare con
REVIEW_02 O‑8 per non farlo due volte). Tracciare `roadmap/` (D‑P6).
**Chiusura:** `git status --ignored` in radice ridotto a `.venv`,
`norms`, `_local` (o equivalente), cache.

---

## 3. Rischi

- **Percorsi cablati.** Script, test e tool usano percorsi relativi alla
  radice (`patchers/`, `.fingerprints/`, `tests/run_*`): ogni spostamento
  va seguito da grep e da un run.
- **Marker di completamento.** `tools/completion_marker.py` e
  `archive_currency` possono segnalare file spostati come modificati:
  ri‑timbrare dopo ogni fase, come in Fase 42.
- **Storia git.** Togliere un file dal tracking non lo toglie dalla
  storia; la scelta di non riscriverla è deliberata (D‑P1).
