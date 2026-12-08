# DCE-EN12 — Fessurazione trave rettangolare (armatura minima, limitazione σs, wk) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en12.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en12.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale. §7.3.2 (armatura minima), §7.3.3 (senza calcolo diretto), §7.3.4 (wk).

## Materiali
C25/30; B500A

## Geometria / input
b × h = 300 × 1000 mm, d = 960 mm; As = 24.50 cm² (Ø25), A's = 2.26 cm² (Ø12); wk,lim = 0.3 mm; M_Ed = 562.5 kNm; N_Ed = 0 / +300 / −300 kN

## Ipotesi
Casi I–III: armatura minima con N = 0, +300 (trazione), −300 kN; IV–V: limitazione σs / diametro (As = 24.50 e 12.0 cm²); VI: calcolo diretto wk.

## Risultati
| Caso | Grandezza | SOFiSTiK | Rif. |
|---|---|---|---|
| I (N = 0) | As,min (cm²) | 6.93 | 6.93 |
| I | σs (MPa) | 207.85 | 207.85 |
| II (N = +300) | As,min (cm²) | 10.39 | 10.39 |
| III (N = −300) | As,min (cm²) | 4.04 | 4.04 |
| IV (As = 24.50) | σs (MPa) | 440.57 | 440.53 — verificato |
| V (As = 12.0) | non verificato → As nuovo 14.54 cm², σs (MPa) | 436.30 | 436.28 |
| VI (As = 24.50) | wk (mm) | 0.13 | 0.13 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha ampiezza delle fessure. Nessun input.
