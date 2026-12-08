# DCE-EN6 — Progetto a taglio sezione rettangolare — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en6.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en6.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale. Confronto anche con EN 1992-1-1 raccomandato (θ fisso, cotθ = 1.60).

## Materiali
C30/37; B500A

## Geometria / input
b × h = 300 × 500 mm, d = 450 mm, As,tot = 38.67 cm²; V_Ed = 343.25 kN

## Ipotesi
Con cotθ libero (EN): cotθ = 2.5 → asw = 7.80 cm²/m. V_Rd,max (DIN) = 734.4 kN: V_Ed = 734.3 progettabile, 734.4 → 'no shear design possible'.

## Risultati
| asw (cm²/m) | SOFiSTiK | Rif. |
|---|---|---|
| DIN EN | 12.84 | 12.84 |
| EN (cotθ = 1.60) | 12.18 | 12.18 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha taglio. Nessun input.
