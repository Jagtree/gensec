# DCE-EN22 — Rilassamento acciaio da precompressione (EN 1992-1-1) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en22.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en22.pdf), SOFiSTiK Verification Manual 2026.

## Norma
EN 1992-1-1:2004 §3.3.2, eq. (3.29), classe 2.

## Materiali
C35/45; Y1770

## Geometria / input
Come SF12: Ap = 28.5 cm², Np = −3653.0 kN, Mg = 1250 kNm; t = 1000 h

## Ipotesi
—

## Risultati
| Grandezza | AQB | Rif. |
|---|---|---|
| Δσpr,tot (MPa) | 14.37 | 14.37 |
| ΔPpr (kN) | 41.0 | 40.95 |
| ΔPpr/P0 | 1.1 % | 1.12 % |

## Parametri per GenSec

- Confronto a livello di materiale: `EC2RheologicalModel(...).with_steel(f_pk=1770, relaxation_class=2).relaxation(t=1000/24 d, mu=0.724155)`.
- Y1770, classe 2, rho_1000 = 2.5 %, sigma_p0 = 1281.755 MPa (mu = 0.724155), t = 1000 h.
- Riferimento diretto: Delta sigma_pr = 15.388 MPa (eq. 3.29, PDF p. 6). Il valore 14.37 MPa della tabella include la riduzione per interazione con la sezione (DIN 1045-1 8.7.3): non confrontato.
- Input: nessuno YAML; confronto: `input_gensec/confronta.py SF16`.
