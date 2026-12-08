# ROADMAP post REVIEW_02 (review cieca) — decisioni ratificate il 2026‑11‑26

Fonti: `REVIEW_GenSec.md` (12 passate, 61 finding R‑0 … R‑60) e
`review_GenSec.zip` (`findings/`, `TRACKER.csv`, `tests/` = 84 riproduttori
+ 122 oracoli, `oracles/`, `probes/`, `baseline/closure/`).

Tree di riferimento: `claude_remerge` @ `afc2ae3` (fine Fase 41).
**Verificato in sessione:** lo snapshot cieco `handoff/gensec_review_blind.zip`
(SHA256 `8253576b…`, lo stesso citato dalla review) ha `src/`, `tests/`,
`examples/`, `tools/` identici a HEAD file per file (differiscono solo
pycache, egg‑info e immagini non tracciate). Il `0.4.1.dev19` citato dalla
review viene dal `_version.py` tracciato (R‑13), non dalla distanza git
(`v0.4.0-67`).

Misura PRE della suite della review su un export pulito di HEAD: vedi §7.

Ogni voce si chiude quando **il suo riproduttore passa** (marcatore
`xfail(strict=True)` tolto) e il criterio *Falsification* del finding è
soddisfatto; gli oracoli restano verdi per tutta la campagna e non si
modificano mai per inseguire il codice.

---

## 0. Rapporto con la roadmap 01

La review è di fatto l'**AUDIT_ENG_02** che la Fase 5 della roadmap 01
prevedeva *dopo* le Fasi 2bis–5; è arrivata prima, e ne misura gran parte.
Questa roadmap **sostituisce le Fasi 2bis–5** della roadmap 01 e ne
riassorbe le voci:

| Roadmap 01 | Voce | Finding della review che la coprono | Dove va qui |
|---|---|---|---|
| Fase 2bis | dominio non convesso, attained in 3‑D | R‑12, R‑37, R‑52 | Fase 45 |
| Fase 3 | E‑2 (η, eta_norm esterno) | R‑1, R‑2, R‑7, R‑41 | Fase 46 |
| Fase 3 | E‑3 (non calcolabile = non verificato) | R‑6, R‑40, R‑47, R‑52 | Fasi 42 (fermo), 46 |
| Fase 3 | J‑1 (colori/marker utilizzo) | R‑46.3 | Fase 48 |
| Fase 3 | J‑2/J‑3 (cavi nei grafici, stage) | known item, R‑45.2 | Fase 48 |
| Fase 3 | J‑5 (`My_kNm` in `n_my_domain.csv`) | R‑45.1 | Fase 48 |
| Fase 3 | C‑2 (risoluzione dichiarata, via `n_angles=36`) | R‑49.4, §2 della review (campionamento angolare −2.7 %), R‑33 | Fasi 43, 46 |
| Fase 3 | K‑1 (intestazione di tracciabilità) | §6.11 della review | Fase 48 |
| Fase 4 | I‑2 (`material_assumption_inventory` cieco ai default dei dataclass) | R‑9, R‑50, R‑58 | Fase 43 |
| Fase 4 | I‑3 (isolamento norme) | R‑42, R‑9 (costanti `EC2_LUMP_*` nel solver) | Fasi 43, 44 |
| Fase 5 | residuo R‑1 (SLS fessurato) | R‑22 | Fase 47 |
| Fase 5 | residuo R‑2 (perdite AAEM in forma chiusa) | R‑20, R‑23 (O‑06, O‑12, O‑22 già verdi) | Fase 47 |
| Fase 5 | residuo R‑3 (retrofit) | R‑21 | Fase 47 |
| Fase 5 | residuo R‑4 (percorso `ntc18`) | R‑4 | Fasi 42 (fermo), 44 |
| Fase 5 | residuo R‑5 (materiali misti) | R‑10, R‑28 | Fasi 43, 44 |
| Fase 5 | residuo R‑6 (bordo di schiacciamento multi‑zona) | R‑54 (indiretto) | Fase 44 |
| Fase 5 | benchmark esterni | O‑01 (ECP 6.1, Mosley 4.2) già verdi | Fase 49 |

Le decisioni ratificate della roadmap 01 (D0‑1 … D0‑5, F‑1) **non si
riaprono**; dove la review propone altro lo segnalo in §1 come conflitto da
decidere.

Le voci di Fase 41 ancora sospese: **M‑11** (avanzamento di `main`) attende
la ratifica di G5 (ledger 41 §12). Proposta in §1, D‑10.

---

## 1. Decisioni (Fase 0‑bis)

### 1.0 Esito della ratifica (utente, 2026‑11‑26)

| ID | Decisione ratificata |
|---|---|
| D1 | (i) **Verdetto separato da η**: un'unica funzione, `verified = risolto ∧ η finito ∧ inside ∧ attained (se disponibile)`, per CLI, API, inviluppi, staged, timeline. (ii) `eta_norm`/`eta_norm_beta` esterni = **distanza esatta dal politopo** (piccolo problema quadratico per domanda), non il massimo sui semipiani violati. (iii) Metriche a raggio con base fuori dal dominio = **non calcolabile** (quindi non verificato). (iv) η dallo stato di riferimento dichiarato: **rinviato**, registrato in §6‑bis. |
| D2 | (a) Modulo norma unico fornitore dei fattori. |
| D3 | (a) Nessun default: omissione → rifiuto che nomina la chiave. |
| D3‑bis | (a) Fibre ritagliate sul poligono di zona (aree esatte). |
| D4 | (a) Legge di trazione dichiarata in ogni verifica SLS, memoria della fessurazione, rifiuto se assente. |
| D5a | (a) `sequence: listed \| simultaneous` obbligatoria per eventi `stress` con più cavi. |
| D5b | (a) `analyze` rifiuta le combinazioni ancorate (Fase 42), poi rigioca la storia (Fase 47). |
| D5c | (a) Disattivare cambia solo l'insieme attivo; `release` obbligatoria e documentata per i cavi. |
| D6 | (a) Intervallo chiuso, stessa tolleranza per legge e ammissibilità, definita in un solo punto. |
| D7 | (a) Guardia F‑1 cumulativa; annullamento con `ref` ammesso solo come annullamento esatto della propria azione precedente. **Eccezione esplicita alla lettera di F‑1, ratificata.** |
| D8 | (a) ACI rifiutato in Fase 42, implementato in Fase 44. **Principio nuovo, vincolante:** GenSec deve poter ospitare *qualsiasi* norma, attuale o futura, nota o sconosciuta. Quindi il modulo norma è un'interfaccia a slot generici (fattori costanti, fattori dipendenti dallo stato applicati per punto prima dell'inviluppo, tagli del dominio, parametri di legge, γ, tabelle), **non** una serie di rami per norma. ACI è il primo cliente dell'interfaccia, non un caso speciale; la generalità si prova con una norma fittizia dichiarata in un test. |
| D9 | I PDF delle norme verranno messi dall'utente in una cartella dedicata (non ancora fornita). Fino ad allora: nessun valore normativo cambiato su fonte non letta; R‑4, R‑30, R‑36, R‑42 e l'oracolo ACI di R‑3 restano in attesa (fermi attivi). Registrato in §6‑bis. |
| D10 | (b) Ratifica di G5 della Fase 41 (lettura fisica); `main` avanza per fast‑forward **a fine Fase 42**, con i fermi dentro. **Vincolo:** nessun push **dentro** l'orario 9:00–18:00: i push si fanno solo fuori da quella fascia (correzione dell'utente, 2026‑12‑07). |
| D11 | Suite della review in `tests/review/`, riproduttori `xfail(strict=True)`, marcatore `review`, `TRACKER.csv` vivo in `audit/20261117/`. |

### 1.1 Proposte originali (per riferimento)

Prima opzione = raccomandazione. Le decisioni D1–D6 sono quelle della
review §7.4, riconciliate con le decisioni già ratificate; D7–D11 sono
nuove.

| ID | Domanda | Finding | Raccomandazione | Nota di riconciliazione |
|---|---|---|---|---|
| D1 | Definizione di η e del verdetto | R‑1, R‑2, R‑7, R‑37, R‑41 | **(a) D0‑4 resta**: tutti gli indici restano, ognuno documentato con la domanda a cui risponde. In più: (i) **un'unica funzione emette i verdetti**: `verified = solved ∧ finite ∧ inside ∧ attained`, mai da η arrotondato; (ii) η esterno di `eta_norm`/`eta_norm_beta` = distanza dall'inviluppo (già deciso in D0‑4), non dal piano più vicino; (iii) metriche a raggio con base fuori dal dominio = **non calcolabile** (estende E‑3); (iv) `eta_norm` documentato come indice di profondità, non rapporto domanda/capacità (R‑41). | L'opzione (a) della review ("raggio da uno stato di riferimento dichiarato") è un η **nuovo**: lo propongo come evoluzione dopo la campagna, non come sostituto. |
| D2 | Dove vivono i fattori normativi | R‑3, R‑4, R‑11, R‑36, R‑42 | **(a)** il modulo norma fornisce φ, α_cc, γ_c, γ_s, γ_P, pivot C, tabelle; il kernel non nomina norme; `custom` chiede ogni valore. | Coerente con D0‑2 (pivot C dal modulo norma): è la sua estensione. |
| D3 | Politica dei default | R‑9, R‑33, R‑54 | **(a)** nessun default: il loader rifiuta l'omissione, nominando la chiave. Vale anche per `mesh_size`/`mesh_method` (R‑33) e per i default in codice senza chiamante (R‑50, R‑58). | È il principio 2 già vincolante: si ratifica solo l'estensione alla mesh. |
| D4 | Modello di servizio | R‑22 | **(a)** legge di trazione del calcestruzzo dichiarata in ogni verifica SLS (`none` / `brittle` + `fct_eff` + `source`), memoria della fessurazione fra stage, rifiuto se assente (review §7.4.1). | Nuova grammatica YAML (`sls.concrete_tension`). |
| D5a | Tesatura simultanea | R‑32 | **(a)** chiave dichiarata obbligatoria quando un evento `stress` nomina più cavi (`sequence: listed \| simultaneous`); l'ordine usato è stampato. | — |
| D5b | `gensec analyze` su combinazioni ancorate | R‑38 | **(a)** rifiuto subito (fermo, Fase 42), poi replay della storia (Fase 47). | — |
| D5c | Semantica della disattivazione | R‑39 | **(a)** disattivare cambia solo l'insieme attivo: l'equilibrio successivo, a domanda esterna invariata, ridistribuisce da sé. Un'azione di rilascio esiste solo se l'utente la dichiara (per i cavi: `release` obbligatoria e documentata). | **Incoerenza della review da notare:** il testo di D5(a) in §7.4 dice "deactivation releases the element force as an action", che è il comportamento difettoso di R‑39; §6.3 e R‑39 dicono il contrario. Seguo §6.3. |
| D6 | Semantica del limite di deformazione | R‑55, R‑11 | **(a)** intervallo chiuso: σ(ε_lim) = valore della legge; rottura solo oltre ε_lim·(1+tol) con **la stessa** tol dell'ammissibilità. | Coerente con D0‑2 (fisica nel nucleo). Muove i domini: fingerprint da spiegare. |
| D7 | Doppio conteggio fra stage (raw staged) | R‑56 | **(a)** la guardia F‑1 diventa **cumulativa**: rifiuta un'azione di uno stage precedente ancora nella domanda cumulativa quando un cavo riceve la sua pre‑deformazione; l'annullamento esplicito con `ref` diventa ammesso **solo** come annullamento della propria azione precedente (stesso cavo, stessa forza). (b) annullamento automatico, come fa il ledger della timeline. | Tocca la lettera di F‑1 (rifiuto di `ref` su cavo aderente pre‑deformato): serve ratifica esplicita. |
| D8 | ACI 318‑19 | R‑3 | **(a)** rifiuto del verdetto sotto `aci318-19` subito (Fase 42); poi `capacity_envelope` (φ(ε_t) per punto della nuvola **prima** dell'inviluppo, cap 0.80/0.85 P_o) in Fase 44, con un esempio pubblicato ACI come oracolo. (b) ACI fuori scope, rifiuto permanente e documentato. | Domanda aperta n. 1 della review. |
| D9 | Fonti da leggere in sessione (principio 7) | R‑4, R‑11, R‑30, R‑36, R‑42 | Servono i testi: NTC 2018 §4.1.2.1.1.1 (α_cc) e §4.1.2.1 (γ_P se presente); EN 1992‑1‑1 3.2.7 e 2.4.2.2; EN 10025‑2 Tab. 7; l'edizione di prEN 10138‑3 di riferimento; ACI 318‑19 §21.2.2, §22.4.2.1. Senza testo: voce in attesa, valore non cambiato. | R‑36 è `[Likely]`: la review ha letto solo schede di produttori. |
| D10 | `main` | — | Ratificare G5 della Fase 41 (lettura fisica) e **avanzare `main` a fine Fase 42**, quando i fermi di sicurezza sono dentro: `main` oggi (Fase 12) ha tutti questi difetti e quelli già corretti in 39–41. | M‑11 resta "nessun push": lo fa l'utente. |
| D11 | Collocazione e costo della suite della review | — | Copiata in `tests/review/` (oracoli + riproduttori, `oracles/` come helper), probe e baseline restano nello zip dell'audit. Marcatore `review` per poterla lanciare a parte (~16 min). | Le prove usano percorsi relativi alla radice e `/tmp`: adattarle a Windows (`--basetemp` su D:). |

### Risposte proposte alle domande aperte della review (§5)

| # | Domanda | Risposta proposta |
|---|---|---|
| 1 | ACI deve emettere verdetti in questa build? | No (fermo); sì dopo D8 in Fase 44. |
| 2 | Sotto `ntc18` esiste una dichiarazione con α_cc = 0.85 su un calcestruzzo per classe? | No oggi: è il difetto R‑4. |
| 3 | Una sezione `triangle` va verificata biassialmente? | Sì: la biassialità dipende dalla geometria, non dal mesher. |
| 4 | η > 1 proporzionale al superamento? | Sì per le metriche a raggio; per `eta_norm` la doc va corretta (D1‑iv). |
| 5 | `eps_su` è ε_ud? | Sì: si documenta, e il ramo incrudente si disegna fino a ε_uk (nuovo parametro dichiarato), tagliato a ε_ud (R‑11). |
| 6 | Un cavo senza `eps_pe` è lecito? | Sì solo se dichiarato esplicitamente (`eps_pe: 0.0` o cavo comandato dalla timeline); l'omissione è rifiutata (R‑8). |
| 7 | I cavi di un evento `stress` sono in sequenza di lista? | Oggi sì, in silenzio; dopo D5a lo dichiara l'utente. |
| 8 | `n_points` di riferimento per un verdetto? | Nessun default (D3): dichiarato nell'input e stampato (C‑2). |
| 9 | Attained check in 3‑D prima di verificare sezioni precompresse biassiali? | Sì: è la Fase 45 (ex 2bis), prerequisito della Fase 47. |
| 10 | Il cavo pre‑esistente di un `retrofit` porta anche `eps_pe`? | No: una sola dichiarazione (`sigma_pe` nell'evento) e lo stato lo costruisce il motore; due dichiarazioni discordi → rifiuto (R‑21). |

---

## 2. Fasi

Ordine per dipendenze (input → leggi → dominio → verdetti → storia →
output), S1 per primi dentro ogni fase. Protocollo invariato rispetto alle
Fasi 39–41: una voce per commit, misura PRE/POST, fingerprint dopo ogni
voce che può muovere numeri, gate tool EXIT 0, suite completa prima di
chiudere, ledger + recap + zip con bundle.

### Fase 42 — Banco di prova e fermi di sicurezza  *(prossima)*

Obiettivo: nessun percorso S1 termina in "verified" in silenzio; la review
diventa parte della suite.

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| H‑1 | — | Suite della review in `tests/review/` (D11): oracoli verdi, riproduttori `xfail(strict=True, reason="R‑n")`; `TRACKER.csv` della review copiato in `audit/20261117/` come registro di stato vivo | 122 oracoli verdi, 84 `xfail`, 0 `xpass` |
| H‑2 | R‑0 | I 4 validatori stantii: aggiornati all'API corrente **con** la nuova misura scritta accanto, oppure ritirati dicendo cosa verificavano e dove è ora coperto (principio 6). V3 checksum: rigenerati solo dopo aver spiegato il diff | 19/19 validatori EXIT 0 |
| H‑4 | W‑1 (nuovo, §7) | `gensec analyze` con stdout non UTF‑8 (Windows, output rediretto): `UnicodeEncodeError` su η/ε/χ, EXIT 1. Stessa configurazione dello stdout per tutti i sotto‑comandi (`run` è già immune); test con `PYTHONIOENCODING=cp1252` | `analyze` rediretto su file → EXIT 0; oracolo O‑42 verde su Windows |
| H‑3 | R‑13 (parte) | `_version.py` fuori dall'indice (oggi `uv sync` sporca il tree e fa saltare `test_phase31`) | `uv sync` → `git status --porcelain` vuoto |
| S‑1 | **R‑1**, R‑40, R‑47 | Verdetto unico: `verified = solved ∧ finite ∧ inside ∧ (attained se disponibile)` per domande, inviluppi, combinazioni staged, `governing_point`, sommario; η `None`/NaN = non verificato; inviluppo vuoto rifiutato al caricamento; η non arrotondato prima del confronto | `test_R01_*` (4), `test_R47_*` (2), `test_R37_R45_pass6::R40` verdi |
| S‑2 | **R‑17** | Le combinazioni ancorate entrano in `verification_summary.json`, `verification_statistics.json`, blocco "ALL VERIFIED" ed exit code con la stessa regola delle altre | `test_R17_*` verde; `example_staged_injection` → `all_verified: false` |
| S‑3 | **R‑3** | `code: aci318-19`: rifiuto di emettere verdetti, con messaggio (φ e cap assiale non applicati). `example_aci318.yaml` diventa un esempio di rifiuto atteso o viene sospeso, dichiarato | nessun "ALL VERIFIED" sotto ACI; riproduttore R‑3 resta `xfail` (voce `mitigated`) |
| S‑4 | **R‑4** | Coppia (`ntc18`, `concrete_ec2_gen1` con `NA ∈ {EC2, French}`) rifiutata | sonda `p02_materials` → rifiuto |
| S‑5 | **R‑5** | Domanda con My ≠ 0 su un dominio 2‑D (triangle, sezione a una colonna) rifiutata, non troncata | `test_R05_*` del messaggio verde; fix vero in Fase 45 |
| S‑6 | **R‑38** | `gensec analyze` rifiuta le combinazioni ancorate (D5b) | sonda `v04` → rifiuto |
| S‑7 | **R‑56** | D7(a): guardia F‑1 cumulativa; annullamento con `ref` ammesso solo se annulla esattamente la propria azione di uno stage precedente (eccezione a F‑1 ratificata) | `test_R56_*` verde; casi A rifiutato, B accettato, C e R invariati (sonda `c17`) |
| S‑8 | **R‑39** | Rifiuto di `deactivate` di un elemento passivo carico con il rilascio implicito, finché la Fase 47 non lo corregge (D5c) | sonda `v06` → rifiuto |
| S‑9 | **R‑14**, **R‑21** | Punti SLS dopo un `grout` e `retrofit` con cavo pre‑esistente a `eps_pe: 0` e `sigma_pe > 0`: rifiuto con motivo (stato non in equilibrio) finché la Fase 47 non chiude la consegna dello stato | sonde `p28`, `q06` → rifiuto |
| S‑10 | **R‑22** | SLS lineare non fessurato: ogni verifica SLS stampa "analisi lineare non fessurata, trazione del calcestruzzo illimitata" e la massima trazione del calcestruzzo trovata. Un rifiuto oltre f_ct,eff non è possibile oggi, perché la grammatica non ha una chiave per dichiararla (il default sarebbe normativo): arriva con D4 in Fase 47 | flag e trazione massima stampati negli esempi con `sls` |
| C‑1 | — | Consegna su `main` (D10): ratifica di G5 della Fase 41 registrata; se G1–G5 della Fase 42 verdi, `git merge --ff-only` locale e tag `phase42`. **Nessun push** (lo fa l'utente, solo fuori dalla fascia 9:00–18:00) | `main` = HEAD, tag `phase42` |

Fingerprint: S‑1…S‑10 sono rifiuti o flag; i numeri dei domini non devono
muoversi (un diff è stop‑and‑report). Cambiano solo esiti di verdetto, da
elencare.

### Fase 43 — Contratto di input (I1)

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| I‑1 | R‑8 | `_refuse_unknown_keys` su barre e cavi; `eps_pe`, `bonded`, `embedded`, `N_kN`/`Mx_kNm`/`My_kNm` obbligatori; `As` negativo rifiutato | `test_R08_*` (5) |
| I‑2 | R‑9 | `RH`, `cement_class`, `relaxation_class`, `chi`, `relaxation_reduction`, `n_steps` obbligatori; costanti `EC2_LUMP_*` fuori da `solver/` (vanno nel modulo EC2) | `test_R09_*` (4); `grep EC2_LUMP src/gensec/solver` vuoto |
| I‑3 | R‑10 | `type: tabulated` caricabile (setter di `name` o costruzione con nome) | `test_R10_*` |
| I‑4 | R‑31 | Barre fuori dal contorno rifiutate (salvo `embedded: false`), dimensioni ≤ 0 rifiutate, documento non‑mappa → messaggio, HTTP 400 | `test_R31_*` (2) |
| I‑5 | R‑33 | `mesh_size`/`mesh_method` obbligatori (D3); limite superiore dichiarato rispetto alla dimensione della sezione | `test_R33_*` |
| I‑6 | R‑47 (resto) | Ogni numero non finito rifiutato al caricamento (fattori, azioni, coordinate, datum); zona fuori dal contorno rifiutata | sonde `x12` |
| I‑7 | R‑48 | `declared:` — nome fuori vocabolario rifiutato; `phi`, `E_c` instradati attraverso la guardia (`_stated`) e il loro `_domain` verificato | `test_R48_*` (2) |
| I‑8 | R‑51 | Chiavi sconosciute negli eventi della timeline rifiutate; `history_factors` su un nome che non è un carico rifiutato (come dice il docstring); booleani tipizzati (`'false'` stringa → rifiuto); `sigma_p0` ≤ 0 o > f_pk rifiutato; `prestrain` NaN, `parent` su barra, chiavi ignote in `params`, poligoni disgiunti scartati → rifiuto | `test_R51_*` (4); **sweep di 1120 documenti: solo rifiuti con nome** |
| I‑9 | R‑53 | `n_levels_values` ammesso dal loader | `test_R53_*` |
| I‑10 | R‑58 | Le 6 vie di libreria che restituiscono zero o un default: rifiuto (o flag consumato a valle) | sonde `c01`, `c03`, `c11`, `c14` |
| I‑11 | R‑59 | Errori Python non gestiti → `ValueError` con chiave; `api.inspect` su un calcestruzzo senza `Ec` → avviso in `InspectResult`, non HTTP 500 | `test_R59_*` |
| I‑12 | R‑42 (parte input), R‑50 (default) | `gamma_P` per parola chiave solo con un provider della norma; `NA='EC2'` di `delta_sigma_p_uls`, `cement_class='N'` di `EC2Code.rheological_model`, fallback silenzioso di `EC2ReferenceModulus` eliminati | `grep` dei default; test di rifiuto |
| I‑13 | (ex I‑2 roadmap 01) | `material_assumption_inventory` vede i default dei dataclass; un default in baseline non passa il gate | gate rosso su un default iniettato di prova |
| I‑14 | R‑32 (dichiarazione) | Chiave `sequence` obbligatoria per eventi `stress` con più cavi (D5a); `listed` = comportamento attuale; `simultaneous` rifiutato finché la Fase 47 non lo implementa | sonda `t02` → rifiuto senza chiave |
| I‑15 | W‑4 *(today-add 2026‑12‑07)* | `io_yaml.load_yaml` apre il file con `open(filepath, 'r')` senza `encoding` (`io_yaml.py:777`): su Windows (Python 3.13, cp1252) un file UTF‑8 con un commento `# Sezione — Á` → `UnicodeDecodeError` (byte 0x81, verificato 2026‑12‑07); nomi con è/η letti come mojibake. Fix: `encoding='utf-8-sig'` (accetta anche il BOM di Notepad). Solo la CLI: l'API legge già in UTF‑8 | file UTF‑8 con `—`, `Á`, `è`, `η` e file con BOM caricati, nomi intatti |

Fingerprint: inerte sui numeri; cambiano gli esempi che si appoggiavano a
default (R‑9: `example_composite_losses`, `rheo_topping` senza
`relaxation_reduction`), ogni riga di diff dichiarata.

### Fase 44 — Leggi, tabelle, norme, mesh (I2, I3)

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| L‑1 | **R‑55** | D6: ammissibilità e legge usano lo stesso limite chiuso con la stessa tolleranza; nessun piano tenuto con un elemento integrato a σ = 0 | `test_R55_*`; sonda `c12`: 0 piani tenuti con ε > ε_max; l'origine fuori dal dominio della sezione y = 40 |
| L‑2 | **R‑11** | Ramo incrudente fino a (ε_uk, k·f_yk/γ_s), tagliato a ε_ud: nuovo parametro dichiarato `eps_uk`; doc di `k_hardening`/`eps_su` corretta | `test_R11_*`: 443.97 MPa a ε_ud |
| L‑3 | **R‑3** | D8(a): **interfaccia generica del modulo norma**, a slot: fattori costanti; fattori dipendenti dallo stato applicati per punto della nuvola prima dell'inviluppo; tagli del dominio (es. cap assiale); parametri di legge; γ; tabelle. Il kernel interroga gli slot, mai il nome della norma. ACI 318‑19 è il primo cliente: φ(ε_t), cap 0.80/0.85·P_o con tipo di staffatura dichiarato. Generalità provata da una **norma fittizia** dichiarata in un test, che usa ogni slot senza toccare il kernel. Oracolo ACI da un esempio pubblicato letto in sessione (D9: in attesa del PDF) | `test_R03_*` (3); test della norma fittizia; `grep` di nomi di norma in `solver/` vuoto |
| L‑4 | **R‑4** | Annesso NTC 2018 in `_ANNEXES` con α_cc = 0.85 e fonte letta (D9), oppure il fermo S‑4 resta | `test_R04_*` (2) |
| L‑5 | R‑42 | γ_P servito dal modulo norma (D2); `custom` chiede il numero; EN: 1.3 vs 1.2 (2.4.2.2(2)/(3)) letto e dichiarato | test sotto `custom` → rifiuto della parola chiave |
| L‑6 | R‑28 | Range di deformazioni del generatore dai limiti di **tutti** i materiali (zone comprese, non solo barre/cavi) | `test_R28_*` (2): +532.5 kN, 85.9 kNm |
| L‑7 | R‑30 | EN 10025‑2: S235 16–40 mm = 225 MPa; intervallo di t chiuso correttamente a 3 mm; `young` senza default | `test_R30_*` |
| L‑8 | R‑36 | Tabella dei trefoli contro l'edizione di prEN 10138‑3 dichiarata (D9); se non letta, resta e si dichiara la fonte | voce `[Likely]`: prima confermare |
| L‑9 | R‑54 | D3‑bis(a): fibre ritagliate sul poligono di zona, area e baricentro della parte ritagliata; costo misurato PRE/POST sui kernel numba | `test_R54_*`; area integrata di ogni zona = area del poligono (errore di macchina) |
| L‑10 | (ex R‑6 roadmap 01) | Bordo di schiacciamento con più zone bulk: misurato, corretto se diverge | sonda su `section_trave_getto*` |

Fingerprint: **si muovono** (R‑55, R‑11, R‑4, R‑54, R‑28): i valori attesi
dei test di progetto presi da GenSec stesso vanno ri‑derivati da un
riferimento, mai ri‑registrati dall'output (review §7.7).

### Fase 45 — Dominio (I4)  *(ex Fase 2bis)*

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| G‑1 | **R‑5** | Biassialità decisa dalla geometria (non da `n_fibers_x/y`): `triangle` produce il dominio 3‑D; sezione davvero a una colonna → My rifiutato (resta S‑5) | `test_R05_*` (2); sonda `y04` |
| G‑2 | **R‑12** | Controllo "attained" esteso ai domini 3‑D; rappresentazione non convessa per fette di N (decisione D0‑3(c) già ratificata) | `test_R12_*`; concavità di AUD‑D‑4 e D‑2 senza sovrastima |
| G‑3 | **R‑37** | `slice_mx_my_at_N` sostituito dalla fetta esatta (`_hull_slice_at_N`, già usata dal grafico 3‑D) o da `generate_mx_my` | `test_R37_*`: rapporto ≤ 1.02 a N = −2400 kN |
| G‑4 | R‑6 | Campionamento della curvatura di `generate_mx_my` che parte da 0 (non da (1/n_chi)^0.7); contorno vuoto = non calcolabile, non `None` silenzioso | `test_R06_*` |
| G‑5 | R‑24, R‑26 | Limite superiore della curvatura dalla geometria reale (posizione dell'armatura / nessun limite in trazione), non da (ε_su − ε_cu)/altezza | `test_R24_*`, `test_R26_*` |
| G‑6 | R‑29 | Punto ultimo interpolato sul limite, non il campione successivo | `test_R29_*` |
| G‑7 | R‑52 | `eta_demand` e curvatura polare fuori dal dominio in N → non calcolabile | `test_R52_*` |
| G‑8 | (ex ledger 41 §11.3) | `DomainChecker` e il dict N‑My di `generate(direction='y')` | `KeyError 'Mx'` sparito |

### Fase 46 — η e verdetti (I5)  *(ex Fase 3, parte η)*

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| E‑1 | **R‑2** | D1(ii): `eta_norm`/`eta_norm_beta` esterni = distanza esatta dal politopo (problema quadratico per domanda), monotoni lungo un raggio; costo misurato | `test_R02_*`; `test_R01_*::exterior_demand_reports_eta_above_one`; oracolo sull'ellissoide analitico di `v01` |
| E‑2 | **R‑7** | Metriche a raggio con base fuori dal dominio → non calcolabile (D1‑iii) | `test_R07_*` (2); sonda `v01`: niente 53509 |
| E‑3 | R‑41 | Doc di `eta_norm` come indice di profondità; nessun verdetto derivato da esso | testo in doc + output |
| E‑4 | R‑27 | `strains_within_limits` coerente con `admissible_batch` (trazione nel calcestruzzo senza resistenza a trazione non è violazione); `compute_eta` di `analyze` | `test_R27_*` (2): η ≈ 0.67 |
| E‑5 | R‑35 | `VerificationRow` espone gli η che il motore produce | sonda `u01`: η numerico |
| E‑6 | R‑1, R‑17, R‑40 (fix definitivo) | Il verdetto unico di S‑1 consolidato, anche per CLI/API/server | `mitigated` → `fixed` |
| E‑7 | (ex C‑2) | Risoluzione del dominio dichiarata (n_points, n_angles) e stampata; via `n_angles=36` fisso e il `n_points=400` dell'API (R‑49.4) | stessa risoluzione CLI/API |
| E‑8 | W‑3 *(today-add 2026‑12‑07)* | API: `run_timeline(data, n_points=n_points, biaxial=False)` (`api.py:517`, dal commit `8f5de36`, prima della review): le combinazioni ancorate di una sezione biassiale sono verificate sul diagramma N‑Mx piatto, My ignorato; la CLI passa `biaxial=(nm_3d is not None)`. Misurato 2026‑12‑07 su `example_composite_timeline` (n_points 400): η `ULS_composite` 1.0004 (API) / 1.0001 (CLI), `SLS_char` 0.9884 / 0.9947 (API meno conservativa); esito uguale su questo esempio, ribaltamento non dimostrato. Fix: `biaxial=verify_biaxial`. Tocca un verdetto: anticipabile | test di parità: `api.analyze` e `run_timeline(biaxial=None)` sullo stesso file → stesso `verified` e stesso η per ogni combinazione ancorata |

### Fase 47 — Storia costruttiva e SLS (I6, I7, I8)

Obiettivo: **un solo oggetto di stato** fra motori (review §6.1) e un test
invariante dopo ogni evento di ogni esempio: `integrate(stato, piano) =
domanda esterna cumulativa`.

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| T‑0 | — | Invariante di equilibrio dopo ogni evento (cast, stress, grout, interval, retrofit, deactivate) su tutti gli esempi e sui 19 casi a mano delle passate 2–4: scritto per primo, `xfail` dove oggi fallisce | test parametrizzato |
| T‑1 | **R‑15** | Filtro `eff_only … and j not in schedule` (correzione già confermata dall'autore) + test di accettazione nella vista lineare del datum, solo sul cavo che si inietta (riserve della review) | `test_R15_*` (2): 6.860 / 7.113 / 7.306 ‰ |
| T‑2 | R‑19 | Driver: cavo aderente prima del martinetto successivo con `eps_init = σ_p/E_p − piano` (causa tracciata dalla review) | `test_R19_*` (2) |
| T‑3 | **R‑18** | Azione equivalente dello stage aggiornata a `sigma_p_after` del driver, non a σ_p0 | `test_R18_*`: G1 − 5615 kN |
| T‑4 | **R‑14** | Al `grout` la forza del cavo resta sul calcestruzzo: niente salto dello stato | `test_R14_*` (3): −11.12 MPa, 1000 MPa |
| T‑5 | **R‑21** | `retrofit`: una sola dichiarazione (`sigma_pe`) costruisce lo stato del cavo esistente; dichiarazioni discordi rifiutate | `test_R21_*` (3) |
| T‑6 | **R‑16** | Datum `auto` calcolato con gli stessi moduli della passeggiata SLS | `test_R16_*` (4) |
| T‑7 | R‑23 | Lo stato dopo un `interval` riproduce la perdita calcolata (sollievo χ·φ·Δσ/E incluso) | `test_R23_*`: 1112.83 MPa |
| T‑8 | R‑20 | Tensione che induce viscosità dallo stato, non E_cm·ε della legge non lineare; anche per i carichi fra intervalli | `test_R20_*` (2) |
| T‑9 | R‑25 | Geometria di essiccamento della zona 0 dal proprio poligono | φ = 1.2519 |
| T‑10 | **R‑39** | D5c: disattivazione = solo insieme attivo | sonda `v06`: −2100 kN, non verificato |
| T‑11 | **R‑56** | D7 consolidato (fermo S‑7 → fix) | `test_R56_*` |
| T‑12 | **R‑38** | `gensec analyze` rigioca la storia delle combinazioni ancorate | `ULS_composite`: N = −405 kN, Mx = −930 kNm |
| T‑13 | **R‑22** | D4: `sls.concrete_tension` dichiarato, ramo fessurato, memoria della fessurazione, output dello stato | `test_R22_*`: σ_s = 193.6 MPa (`brittle`), ≈ 195.4 (`none`) |
| T‑14 | R‑32 | `sequence: simultaneous` implementato | sonda `t02`: 1300 / 1300 MPa, curvatura nulla |
| T‑15 | R‑34 | Dump: tensione del cavo a ogni passo, perdite, unità | `test_R34_*` |
| T‑16 | R‑44 | Convenzione di segno di `activate_bulk.datum` e `bulk_eps` scritta nel riferimento YAML (una sola convenzione per ogni "deformazione all'installazione") | frase in `yaml_reference.rst` |

Ordine interno: T‑0, poi la famiglia dello stato **insieme** (T‑1…T‑8: la
review avverte che correggerne uno solo sposta il difetto su un altro
output), poi T‑9…T‑16.

### Fase 48 — Output, API, CLI, documentazione (I9)  *(ex Fase 3 output + Fase 4)*

| Voce | Finding | Intervento | Chiusura |
|---|---|---|---|
| O‑1 | R‑45 | `n_my_domain.csv` → `My_kNm` (J‑5); figure con σ lorda o titolo "netta"; campioni M–χ oltre la rottura segnati | `test_R45_*` |
| O‑2 | R‑46 | Polare: si disegna il dato (nessun filtro di mediana); superficie M–χ senza taglio del picco; utilizzo: η mancante ≠ barra zero (J‑1) | `test_R46_*` (3) |
| O‑3 | R‑49 | API: grafico polare, superficie 3‑D, righe delle combinazioni ancorate, YAML rotto → 400 | `test_R49_*` |
| O‑4 | R‑43 | Proprietà ideali con cavi aderenti ed elementi non inglobati, come dice la doc | sonda `v19` |
| O‑5 | R‑50 | Ogni routine senza chiamante: collegata o rimossa (dicendolo); `scheme='coupled'` inerte dove deve esserlo o tolto; `en2pr` su float; `assert_single_side()` senza `bonded_at` | lista vuota o motivata |
| O‑6 | R‑57 | `gensec file.yaml` funzionante o doc corretta; **ogni comando di `docs/user_guide/*.rst` eseguito in CI** | `test_R57_*` |
| O‑7 | R‑60 | Etichette `no_tension_in_range`/`below_threshold`, titolo "Homogenized", versione `X.X.X`, `n_fibers_x: 1` | sonde `c04`, `c18`, `c21` |
| O‑8 | R‑13 | Doc contro codice: `include_pivot_a`, α_cc EN, README (Python, `triangle`, input minimo), `REPO_MAP.md`, default inesistenti in `yaml_reference.rst`. *(today-add 2026‑12‑07)* README: Python "≥ 3.10" (righe 56, 119) contro `requires-python = ">=3.13.13,<3.14"`; endpoint `/api/run` inesistente (riga 47): quelli reali sono `health`, `inspect`, `analyze`, `contour`, `verify-point`, `plot/{kind}` | grep delle 5 frasi + `/api/run` assente |
| O‑9 | (J‑2, J‑3, K‑1) | Cavi nei grafici e nei CSV di fibra; immagini per stage; intestazione di tracciabilità (versione, HEAD, norma, leggi, risoluzione, convenzioni) | known item chiuso |
| O‑10 | W‑5 *(today-add 2026‑12‑07)* | Pipeline duplicata: `cli._run` e `api._Session.build` (docstring: "Mirrors the pipeline in `gensec.cli._run`"). La deriva ha prodotto W‑3 e R‑49.2; i fermi S‑3, S‑8, S‑9 della Fase 42 sono stati scritti due volte. Passi comuni (caricamento, rifiuti, dominio, motore, timeline) in una funzione che restituisce un dict; la CLI aggiunge stampa e file, l'API la cache. Nota: il criterio di biassialità *del verdetto* coincide già (`verify_biaxial` = fibre in x e in y); l'`is_biaxial` dell'API (solo x) sceglie soltanto i grafici | CLI e API chiamano la stessa pipeline; test di parità di E‑8 verde |

### Fase 49 — Chiusura della campagna

- 84 riproduttori verdi, nessun `xfail` residuo; 122 oracoli verdi.
- I1–I9 coperti ciascuno da un test di proprietà su più di una sezione.
- Copertura: eseguito + irraggiungibile dimostrato = 100 % (base:
  `baseline/closure/CLOSURE.md` della review); copertura dei rami misurata.
- Sweep di mutazione: solo rifiuti nominati.
- **A‑6 chiuso** (in Fase 44; qui solo la verifica): nessuna chiave fisica o normativa opzionale nel
  contratto di input né default di libreria corrispondente; input della
  review aggiornati a dichiarare tutto (adattamenti elencati); il gate
  I‑13 senza voci DEBT.
- Benchmark esterni della roadmap 01 Fase 5 (classi > C50, precompresso da
  letteratura, software indipendente su biassiale asimmetrica).
- Poi una nuova review cieca con le stesse sonde (AUDIT_ENG_03).

---

## 3. Copertura completa: finding → fase

| Finding | Sev. | Fermo (F42) | Fix | | Finding | Sev. | Fermo (F42) | Fix |
|---|---|---|---|---|---|---|---|---|
| R‑0 | S3 | H‑2 | F42 | | R‑31 | S3 | — | F43 I‑4 |
| R‑1 | S1 | S‑1 | F46 E‑6 | | R‑32 | S3 | — | F43 I‑14, F47 T‑14 |
| R‑2 | S1 | (S‑1) | F46 E‑1 | | R‑33 | S3 | — | F43 I‑5 |
| R‑3 | S1 | S‑3 | F44 L‑3 | | R‑34 | S4 | — | F47 T‑15 |
| R‑4 | S1 | S‑4 | F44 L‑4 | | R‑35 | S4 | — | F46 E‑5 |
| R‑5 | S1 | S‑5 | F45 G‑1 | | R‑36 | S4 | — | F44 L‑8 |
| R‑6 | S3 | (S‑1) | F45 G‑4 | | R‑37 | S1 | — | F45 G‑3 |
| R‑7 | S1 | — | F46 E‑2 | | R‑38 | S1 | S‑6 | F47 T‑12 |
| R‑8 | S3 | — | F43 I‑1 | | R‑39 | S1 | S‑8 | F47 T‑10 |
| R‑9 | S3 | — | F43 I‑2 | | R‑40 | S3 | S‑1 | F46 E‑6 |
| R‑10 | S3 | — | F43 I‑3 | | R‑41 | S4 | — | F46 E‑3 |
| R‑11 | S1 | — | F44 L‑2 | | R‑42 | S4 | — | F43 I‑12, F44 L‑5 |
| R‑12 | S1 | — | F45 G‑2 | | R‑43 | S4 | — | F48 O‑4 |
| R‑13 | S4 | H‑3 | F48 O‑8 | | R‑44 | S4 | — | F47 T‑16 |
| R‑14 | S1 | S‑9 | F47 T‑4 | | R‑45 | S4 | — | F48 O‑1 |
| R‑15 | S1 | — | F47 T‑1 | | R‑46 | S3 | — | F48 O‑2 |
| R‑16 | S1 | — | F47 T‑6 | | R‑47 | S3 | S‑1 | F43 I‑6 |
| R‑17 | S3 | S‑2 | F46 E‑6 | | R‑48 | S3 | — | F43 I‑7 |
| R‑18 | S1 | — | F47 T‑3 | | R‑49 | S3 | — | F46 E‑7, F48 O‑3 |
| R‑19 | S2 | — | F47 T‑2 | | R‑50 | S4 | — | F43 I‑12, F48 O‑5 |
| R‑20 | S2 | — | F47 T‑8 | | R‑51 | S3 | — | F43 I‑8 |
| R‑21 | S1 | S‑9 | F47 T‑5 | | R‑52 | S3 | — | F45 G‑7 |
| R‑22 | S1 | S‑10 | F47 T‑13 | | R‑53 | S4 | — | F43 I‑9 |
| R‑23 | S2 | — | F47 T‑7 | | R‑54 | S3 | — | F44 L‑9 |
| R‑24 | S2 | — | F45 G‑5 | | R‑55 | S1 | — | F44 L‑1 |
| R‑25 | S4 | — | F47 T‑9 | | R‑56 | S1 | S‑7 | F47 T‑11 |
| R‑26 | S2 | — | F45 G‑5 | | R‑57 | S4 | — | F48 O‑6 |
| R‑27 | S2 | — | F46 E‑4 | | R‑58 | S3 | — | F43 I‑10 |
| R‑28 | S2 | — | F44 L‑6 | | R‑59 | S3 | — | F43 I‑11 |
| R‑29 | S2 | — | F45 G‑6 | | R‑60 | S4 | — | F48 O‑7 |
| R‑30 | S2 | — | F44 L‑7 | | | | | |

Finding trovato in sessione, fuori dalla review: **W‑1** (S3, solo Windows,
`gensec analyze` con stdout non UTF‑8) → F42 H‑4.

*(today-add 2026‑12‑07)* Trovati da un rapporto esterno del 2026‑12‑07 e verificati in sessione, fuori dalla review: **W‑3** (S2, API: timeline biassiale sul dominio N‑Mx) → F46 E‑8; **W‑4** (S3, solo Windows, YAML letto in cp1252) → F43 I‑15; **W‑5** (S4, pipeline CLI/API duplicata) → F48 O‑10. Non registrato perché smentito dalla verifica: rimozione di `tools/make_phase*_patcher.py` (sono l'unica sorgente tracciata di `patchers/`, ignorata da git e usata da `test_phase17_tools`, `test_phase19_hull`, `test_phase31_task_zero` e `selfcheck_inventory`).

S1 senza fermo in Fase 42 (restano aperti fino al fix): R‑7, R‑11, R‑12,
R‑15, R‑16, R‑18, R‑37, R‑55. Motivo: non hanno un rifiuto economico che
non sia già il fix. Le più urgenti fra queste (R‑55: origine nel dominio di
sezioni sovra‑precompresse; R‑7 quando `eta_2D` è l'unica metrica attiva)
possono anticipare nella Fase 42 se D6 e D1 sono ratificate subito.

---

## 4. Voci `[Likely]` da confermare prima di correggere

| Finding | Cosa è ipotesi | Come chiuderla |
|---|---|---|
| R‑12 | sovrastima oltre 0.5 % | casi AUD‑D‑2/D‑4 della roadmap 01 su mesh a griglia |
| R‑36 | valori di prEN 10138‑3 | testo dell'edizione dichiarata (D9) |
| R‑39 | nessuna lettura di "release" giustifica +99.64 kN per una barra | decisione D5c |
| R‑42 | valori NTC/ACI diversi da 1.0/1.3 | testi (D9) |
| R‑55 | ogni sezione il cui dominio esclude l'origine è colpita | batteria su sezioni eccentriche dopo L‑1 |
| R‑58.4 | il verdetto fallisce comunque se la rimozione non converge | caso con iniezione di guasto |
| R‑50 | "nessun chiamante" (ricerca statica) | coverage dinamica della Fase 49 |

---

## 5. Accoppiamenti e trappole

- **Famiglie da correggere insieme** (review §7.7): η (R‑1, R‑2, R‑7, R‑41,
  R‑52, R‑35) → Fase 46; stato (R‑14, R‑15, R‑18, R‑19, R‑23, R‑21) →
  Fase 47 T‑1…T‑8; dominio (R‑12, R‑37, R‑55, R‑5) → Fasi 44–45; input
  (R‑8, R‑9, R‑51, R‑59) → Fase 43.
- **I numeri si muovono** in Fase 44 (R‑55, R‑11, R‑4, R‑54, R‑28) e in
  Fase 47 (tutta la famiglia dello stato): ogni valore atteso preso da
  GenSec stesso si ri‑deriva da un riferimento.
- **R‑15 da solo non basta**: la review mostra che dopo la correzione i
  cavi precedenti differiscono dal ledger dello 0.45 % / 0.26 % perché è il
  driver a sbagliare (R‑19). T‑1 e T‑2 nello stesso giro.
- **Il sottocampionamento è un known item**: tolleranze dei test di dominio
  legate a `n_points` (≤ 0.2 % uniassiale a 200, ≈ 1 % biassiale).
- **Tempo**: la suite della review (~16 min) si somma alla suite di
  progetto (~1 h) e alle catture dei fingerprint; in background con attesa
  su condizione, come nelle Fasi 40–41.
- **Fine riga e encoding**: tree LF, Markdown non ASCII scritto con
  l'editor (lezioni delle Fasi 40–41).

---

## 6. Prima azione

1. ~~Ratifica di D1–D11~~ — fatta il 2026‑11‑26 (§1.0). Le risposte alle
   domande aperte della review (§1.1) seguono le decisioni ratificate.
2. Prompt della Fase 42 (`handoff/PROMPT_FASE_42.md`) nel formato delle
   Fasi 40–41, con H‑1…H‑3, S‑1…S‑10, C‑1 e i gate G1–G6.

## 6‑bis. Azioni registrate (da non perdere)

| # | Azione | Origine | Quando |
|---|---|---|---|
| A‑1 | η dallo stato di riferimento dichiarato (raggio dallo stato dei carichi permanenti, verificato interno; "nessun riferimento interno" = rifiuto), come η aggiuntivo accanto a quelli di D0‑4 | D1(iv) | dopo la Fase 49 |
| A‑2 | Cartella dei PDF normativi: **`norms/`** (fornita dall'utente il 2026‑12‑06; ignorata da git, `4ea0fed`: testi protetti, repository pubblico). Presenti: NTC 2018 coordinata con la circolare (`norms/NTC18/`), annessi nazionali EN 1992‑1‑1 prima generazione secondo Scia Engineer (`norms/EN2_1st_version/SciaEngineer/`); **da implementare** (utente). Mancano: EN 10025‑2, prEN 10138‑3, ACI 318‑19. Una fonte si cita solo dopo averla letta in sessione. Voci: NTC 2018 §4.1.2.1.1.1 (R‑4), EN 1992‑1‑1 2.4.2.2 (R‑42) e 3.2.7 (R‑11), EN 10025‑2 Tab. 7 (R‑30), edizione di prEN 10138‑3 (R‑36), ACI 318‑19 §21.2.2, §22.4.2.1 + esempio svolto (R‑3). Fino ad allora i valori non cambiano e i fermi restano | D9 | prima della Fase 44 |
| A‑3 | Principio di generalità normativa (D8) da aggiungere ai principi vincolanti del prompt di ogni fase: "GenSec deve poter ospitare qualsiasi norma, attuale o futura, nota o sconosciuta; il kernel interroga slot, mai nomi di norma" | D8 | dal prompt della Fase 42 |
| A‑4 | Vincolo sui push: solo **fuori** dalla fascia 9:00–18:00 (formulazione corretta dall'utente il 2026‑12‑07; prima era scritta al contrario); eseguiti dall'utente o da Claude su sua richiesta | D10 | sempre |
| A‑5 | Nome della cartella: era `audit/20271117` (anno errato, la review è del 2026). **Fatto**: rinominata `audit/20261117` su decisione dell'utente (2026‑12‑06); riferimenti aggiornati nei file tracciati. I documenti di handoff non tracciati (es. `PROMPT_FASE_42.md`) restano col nome storico | — | fatto (Fase 42) |
| A‑6 | **Debito a scadenza del contratto di input** (ratifica dell'utente, 2026‑12‑07: "non possiamo avere queste incoerenze"). Gli scostamenti della Fase 43 (ledger 43 §8) sono **debito, non convenzioni**: `Mx_kNm`/`My_kNm` (oggi assenti = zero), `embedded` di barre e cavi, `mesh_method`, `relaxation_class`, `n_steps` diventano **obbligatori**; i default di libreria registrati come DEBT nel gate I‑13 (`EC2RheologicalModel`, `fbpren`, `Tendon`, `GenericSection`, `EC2Code.rheological_model`) vengono tolti. Gli input della suite della review (`gs.rect_yaml`, sonde) si aggiornano **dichiarando esplicitamente il valore che oggi è implicito**: è un adattamento degli input, non delle attese, e va dichiarato riga per riga come gli adattamenti d'ambiente (principio 7). Restano invariati: inviluppo vuoto = non verificato (criterio di R‑47, D0‑4); riproduttore R‑10 (da rivedere: deve dichiarare `compression_pivot`, D0‑2); `gamma_P` per parola chiave sotto `ntc18` rifiutato finché NTC non è letto (D9, F44 L‑5) | ledger 43 §8 | **Fase 44** (decisione dell'utente, 2026‑12‑07: anticipato dalla Fase 49). **Chiuso** in Fase 44: `8c0d6a2` (A6‑1…A6‑6), `678e269` (A6‑7, R‑10), `7353e42` (documentazione); fingerprint INERT |

---

## 7. Misura PRE in sessione

Suite della review (`review_GenSec.zip` → `review/tests`) su un export
pulito di HEAD (`git archive afc2ae3`) in una cartella temporanea, Windows 10,
Python 3.13.13 del `.venv` di progetto, `PYTHONPATH=src`, `MPLBACKEND=Agg`,
`-o addopts=""`, `--timeout=900`; exit code letto dal processo:

| | Review (Linux, 2 core) | In sessione (Windows) |
|---|---|---|
| falliti / passati | 84 / 122 | **86 / 120**, EXIT 1 |
| durata | 16 min 16 s | 35 min 09 s |

- Gli 84 riproduttori falliscono tutti, come nella review.
- I due oracoli in più rossi sono ambientali, nessuno è un difetto di
  fisica:
  - **O‑61** `UnicodeDecodeError`: il test apre `CLOSURE.md` con la codifica
    di sistema (cp1252). Adattamento del test: `encoding="utf-8"` (D11).
  - **O‑42** risultato vuoto: è un **difetto di GenSec visibile solo su
    Windows**, registrato come **W‑1** (S3) e affidato a H‑4.
    `gensec analyze` con stdout rediretto (cp1252) termina con
    `ERROR: 'charmap' codec can't encode characters` ed EXIT 1, perché
    stampa η/ε/χ (es. `cli.py:791`). Con `PYTHONIOENCODING=utf-8`: EXIT 0.
    `gensec run` rediretto: EXIT 0.

Base attesa dopo H‑1 e H‑4: 84 `xfail`, 122 oracoli verdi.
