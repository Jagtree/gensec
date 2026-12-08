# DCE-EN1 — Progetto soletta a flessione — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica). Nota: riferimento da abachi (approssimato, il documento dichiara scarti attesi).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en1.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en1.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale.

## Materiali
C25/30; B500A

## Geometria / input
Soletta b = 1.0 m, h = 200 mm, d = 170 mm; m_Ed = 25 kNm/m

## Ipotesi
Riferimento: abachi Holschemacher et al. (General chart, ω-table, kd-table).

## Risultati
| | SOFiSTiK | General chart | ω-table | kd-table |
|---|---|---|---|---|
| as1 (cm²/m) | 3.334 | 3.328 | 3.334 | 3.333 |

## Parametri per GenSec

- Norma nel modello: `code: ec2` con i valori del PDF (DIN EN 1992-1-1/NA): alpha_cc = 0.85 (`long_term_reduction_factor`), gamma_c = 1.5, gamma_s = 1.15; parabola-rettangolo n = 2, eps_c2 = -0.002, eps_cu2 = -0.0035, fct = 0.
- Problema di progetto invertito (GUIDA 4.4): armatura = As di SOFiSTiK, atteso M_Ed/M_Rd ~ 1.00; con l'As degli abachi lo scarto atteso e' entro il 3 %.
- `embedded`: il PDF non lo dice; default true, ripetere con false e riportarlo.
- B500A con ramo INCLINATO (PDF Fig. 3): fyk = 500, ftk,cal = 525 MPa a eps_ud = 0.025, cioe' `k_hardening: 1.05`, `eps_su: 0.025`.
- fck = 25. b = 1000, h = 200, barra a y = 30 (d = 170), as = 333.4 mm2/m (abachi 332.8-333.4). m_Ed = 25 kNm/m, lembo inferiore teso: Mx = -25.
- Input: `input_gensec/SF01.yaml`; confronto: `input_gensec/confronta.py SF01`.
