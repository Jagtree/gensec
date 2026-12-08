# DCE-EN4 — Progetto sezione rettangolare a pressoflessione — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica). Nota: riferimento da diagramma μ-ν (approssimato).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en4.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en4.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale. fcd = 17.0 MPa, fyd = 434.78 MPa.

## Materiali
C30/37; B500A

## Geometria / input
b × h = 300 × 500 mm, d = 450 mm, d1 = d2 = 50 mm, armatura simmetrica; M_Ed = 382 kNm, N_Ed = −1785 kN (compressione)

## Ipotesi
Riferimento: diagramma di interazione μ-ν (Holschemacher Tab. 9.6, d1/h = 0.10): μ = 0.30, ν = −0.70 → ωtot = 0.60.

## Risultati
| | SOFiSTiK | Diagramma μ-ν |
|---|---|---|
| As,tot (cm²) | 35.03 | 35.19 (As1 = As2 = 17.6) |

## Parametri per GenSec

- Norma nel modello: `code: ec2` con i valori del PDF (DIN EN 1992-1-1/NA): alpha_cc = 0.85 (`long_term_reduction_factor`), gamma_c = 1.5, gamma_s = 1.15; parabola-rettangolo n = 2, eps_c2 = -0.002, eps_cu2 = -0.0035, fct = 0.
- Problema di progetto invertito (GUIDA 4.4): armatura = As di SOFiSTiK, atteso M_Ed/M_Rd ~ 1.00; con l'As degli abachi lo scarto atteso e' entro il 3 %.
- `embedded`: il PDF non lo dice; default true, ripetere con false e riportarlo.
- B500A con ramo ORIZZONTALE (PDF Fig. 3): `k_hardening: 1.0`, `eps_su: 0.025`.
- fck = 30. 300 x 500; As1 = As2 = 1751.5 mm2 a y = 50 e 450 (As,tot SOFiSTiK 35.03 cm2; abaco 35.19). N_Ed = -1785 kN, M_Ed = 382 kNm.
- Input: `input_gensec/SF04.yaml`; confronto: `input_gensec/confronta.py SF04`.
