# DCE-EN5 — Progetto sezione rettangolare a pressoflessione deviata — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica). Nota: riferimento da diagramma di interazione (approssimato, scarto 2.5 %).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en5.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en5.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale.

## Materiali
C35/45; B500A

## Geometria / input
b × h = 400 × 500 mm, copriferri b1 = b2 = d1 = d2 = 50 mm, armatura agli spigoli (simmetrica); M_Edy = 500 kNm, M_Edz = 450 kNm, N_Ed = −1600 kN

## Ipotesi
Riferimento: diagramma di interazione per flessione deviata (abaco).

## Risultati
| | SOFiSTiK | Diagramma di interazione |
|---|---|---|
| As,tot (cm²) | 115.9 | 113.1 |

## Parametri per GenSec

- Norma nel modello: `code: ec2` con i valori del PDF (DIN EN 1992-1-1/NA): alpha_cc = 0.85 (`long_term_reduction_factor`), gamma_c = 1.5, gamma_s = 1.15; parabola-rettangolo n = 2, eps_c2 = -0.002, eps_cu2 = -0.0035, fct = 0.
- Problema di progetto invertito (GUIDA 4.4): armatura = As di SOFiSTiK, atteso M_Ed/M_Rd ~ 1.00; con l'As degli abachi lo scarto atteso e' entro il 3 %.
- `embedded`: il PDF non lo dice; default true, ripetere con false e riportarlo.
- B500A con ramo INCLINATO (PDF Fig. 3): fyk = 500, ftk,cal = 525 MPa a eps_ud = 0.025, cioe' `k_hardening: 1.05`, `eps_su: 0.025`.
- fck = 35 (il PDF scrive "fck = 30" ma calcola con 35: refuso). 400 (x) x 500 (y); 4 barre da 2897.5 mm2 agli spigoli (50, 50) ... (350, 450) (As,tot SOFiSTiK 115.9 cm2; abaco 113.1).
- N_Ed = -1600 kN; M_Edy = 500 kNm (asse orizzontale, leva su h = 500) diventa Mx; M_Edz = 450 kNm diventa My. Segni ininfluenti (sezione bisimmetrica).
- Confronto: `gensec run` e `eta_2D` (raggio nel piano Mx-My a N costante); atteso ~1.00.
- Input: `input_gensec/SF05.yaml`; confronto: `uv run gensec run validazione/input_gensec/SF05.yaml`.
