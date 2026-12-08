# DCE-EN13 — Sezione in acciaio HEA 200 a flessione e taglio — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en13.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en13.pdf), SOFiSTiK Verification Manual 2026.

## Norma
EN 1993-1-1:2005, resistenze plastiche, γM0 = 1.0.

## Materiali
S235

## Geometria / input
HEA 200: b = 200, h = 190, tf = 10, tw = 6.5, r = 18 mm; Mz = 20 kNm; Vy = 200 kN (caso 1) o 300 kN (caso 2)

## Ipotesi
Risultati con tabelle EC3 e con sezione FEM.

## Risultati
| Grandezza | SOF. (tabelle EC3) | SOF. (FEM) | Rif. |
|---|---|---|---|
| Vpl,Rd,y (kN) | 542.71 | 611.42 | 542.71 |
| Vpl,Rd,z (kN) | 245.32 | 228.67 | 245.32 |
| Utilizzo Vy (200 kN) | 0.369 | 0.327 | 0.369 |
| Utilizzo Mz | 0.418 | 0.418 | 0.418 |
| Utilizzo Vy (300 kN) | 0.553 | 0.491 | 0.553 |
| Utilizzo Mz | 0.418 | 0.418 | 0.418 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha taglio (il solo Mz plastico senza V non e' il risultato del benchmark). Nessun input.
