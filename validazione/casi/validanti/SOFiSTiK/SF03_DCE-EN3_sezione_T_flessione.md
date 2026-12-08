# DCE-EN3 — Progetto sezione a T a flessione — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica). Nota: riferimento da abachi (approssimato).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en3.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en3.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale.

## Materiali
C20/25; B500A

## Geometria / input
Sezione a T: h = 650 mm, d = 600 mm, d1 = 50 mm, bw = 300 mm, beff = 2580 mm, hf = 180 mm; M_Ed = 425 kNm

## Ipotesi
Abachi ω- e kd-table.

## Risultati
| | SOFiSTiK | ω-table | kd-table |
|---|---|---|---|
| As1 (cm²) | 15.90 | 15.74 | 15.85 |

## Parametri per GenSec

- Norma nel modello: `code: ec2` con i valori del PDF (DIN EN 1992-1-1/NA): alpha_cc = 0.85 (`long_term_reduction_factor`), gamma_c = 1.5, gamma_s = 1.15; parabola-rettangolo n = 2, eps_c2 = -0.002, eps_cu2 = -0.0035, fct = 0.
- Problema di progetto invertito (GUIDA 4.4): armatura = As di SOFiSTiK, atteso M_Ed/M_Rd ~ 1.00; con l'As degli abachi lo scarto atteso e' entro il 3 %.
- `embedded`: il PDF non lo dice; default true, ripetere con false e riportarlo.
- B500A con ramo INCLINATO (PDF Fig. 3): fyk = 500, ftk,cal = 525 MPa a eps_ud = 0.025, cioe' `k_hardening: 1.05`, `eps_su: 0.025`.
- fck = 20. T con `shape: tee`: bf = 2580, hf = 180, bw = 300, hw = 470 (h = 650); As1 = 1590 mm2 a y = 50 (d = 600). M_Ed = 425 kNm, ala compressa: Mx = -425.
- Input: `input_gensec/SF03.yaml`; confronto: `input_gensec/confronta.py SF03`.
