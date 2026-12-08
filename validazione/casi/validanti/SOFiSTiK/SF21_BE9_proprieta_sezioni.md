# BE9 — Proprietà geometriche di sezioni (I, IT) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/be9.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/be9.pdf), SOFiSTiK Verification Manual 2026.

## Norma
Teoria della trave; torsione di St. Venant (FEM per sezioni spesse).

## Materiali
E = 30 MPa, ν = 0.3

## Geometria / input
Quadrato 100×100; rettangolo; cerchio D = 100; tubo D = 100, t = 10; T, I, cassone (b = h = 100, t = 10 mm), modellati in vari modi (srec, scit, tube, poly, plat, weld)

## Ipotesi
—

## Risultati
| Sezione | Iy SOF. (cm⁴) | Iy Rif. | IT SOF. (cm⁴) | IT Rif. |
|---|---|---|---|---|
| Quadrato | 833.33 | 833.33 | 1405.78 | 1400.00 |
| Rettangolo | 0.83 | 0.83 | 3.12 | 3.13 |
| Cerchio | 490.87 | 490.87 | 981.75 | 981.75 |
| Tubo | 289.81 | 289.81 | 579.62 | 579.62 |
| T (poly) | 180.00 | 180.00 | 6.37 | 6.33 |
| I (poly) | 449.33 | 449.33 | 9.67 | 9.33 |
| Cassone (poly) | 492.00 | 492.00 | 796.78 | 729.00 |

Altre varianti (plat, weld) nel PDF.

## Parametri per GenSec

Non applicabile oggi: GenSec non ha proprieta' torsionali (IT); per Iy basta la proprieta' lorda, non serve un input di validazione. Nessun input.
