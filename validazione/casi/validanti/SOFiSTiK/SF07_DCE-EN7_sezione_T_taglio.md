# DCE-EN7 — Progetto a taglio sezione a T — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en7.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en7.pdf), SOFiSTiK Verification Manual 2026.

## Norma
EN 1992-1-1:2004 (valori raccomandati), cotθ ≤ 2.5.

## Materiali
C30/37; B500A

## Geometria / input
T: h = 600 mm, d = 530 mm, d1 = 70 mm, bw = 300 mm, beff = 1800 mm, hf = 150 mm, As1 = 15 cm²; V_Ed = 450 kN

## Ipotesi
Verificati anche i valori intermedi.

## Risultati
| Grandezza | SOFiSTiK | Rif. |
|---|---|---|
| V_Rd,c (kN) | 62.52 | 62.52 |
| V_Rd,max cotθ = 1.0 (kN) | 755.57 | 755.57 |
| V_Ed limite per cotθ = 2.5 (kN) | 521.08 | 521.08 |
| asw,req (cm²/m) | 8.68 | 8.679 |
| asw,min (cm²/m) | 2.63 | 2.629 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha taglio. Nessun input.
