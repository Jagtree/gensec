# BE33 — Legami σ-ε in incendio per acciaio e calcestruzzo — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/be33.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/be33.pdf), SOFiSTiK Verification Manual 2026.

## Norma
EN 1993-1-2 (acciaio), EN 1992-1-2 (calcestruzzo), legami a temperatura uniforme.

## Materiali
S355 (fyk = 355 MPa); C20/25 (fck = 20 MPa)

## Geometria / input
Asta acciaio 10 × 10 mm, L = 100 mm; asta cls 31.6 × 31.6 mm, L = 100 mm. Temperatura uniforme Θ = 20/200/400/600/800 °C; carico σ/f(Θ) = 0.2, 0.6, 0.9. Output: allungamento Δl (dilatazione termica + meccanica).

## Ipotesi
Elemento FIBER (TALPA); tolleranza ±3 %.

## Risultati
Acciaio (Δl in mm, Rif. / SOF.):

| Θ | 0.2 | 0.6 | 0.9 |
|---|---|---|---|
| 20 | 0.034 / 0.034 | 0.101 / 0.101 | 0.152 / 0.152 |
| 200 | −0.194 / −0.194 | −0.119 / −0.119 | 0.159 / 0.156 |
| 400 | −0.472 / −0.472 | −0.293 / −0.294 | 0.451 / 0.449 |
| 600 | −0.789 / −0.789 | −0.581 / −0.581 | 0.162 / 0.160 |
| 800 | −1.059 / −1.059 | −0.914 / −0.914 | — (vedi PDF) |

Calcestruzzo (Δl in mm, Rif. / SOF.):

| Θ | 0.2 | 0.6 | 0.9 |
|---|---|---|---|
| 20 | 0.0334 / 0.0334 | 0.104 / 0.1036 | 0.176 / 0.1763 |
| 200 | −0.107 / −0.1070 | 0.0474 / 0.0474 | 0.2075 / 0.2075 |
| 400 | −0.356 / −0.3557 | −0.075 / −0.0750 | 0.216 / 0.2160 |
| 600 | −0.685 / −0.6850 | 0.0167 / 0.0167 | 0.744 / 0.7442 |
| 800 | −1.066 / −1.0662 | −0.365 / −0.3645 | 0.363 / 0.363 |

Segno: + allungamento (dalle tabelle; la convenzione esatta è nel PDF).

## Parametri per GenSec

Non applicabile oggi: GenSec non ha legami in temperatura. Nessun input.
