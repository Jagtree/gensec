# BE34 — Resistenza assiale ultima in incendio (acciaio e calcestruzzo) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/be34.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/be34.pdf), SOFiSTiK Verification Manual 2026.

## Norma
EN 1993-1-2, EN 1992-1-2.

## Materiali
S355; C20/25

## Geometria / input
Come SF22 (acciaio 10×10 mm, cls 31.6×31.6 mm ≈ 1000 mm²), temperatura uniforme

## Ipotesi
FIBER (TALPA) e QUAD (ASE); tolleranza ±3 % e ±0.5 kN.

## Risultati
| Θ (°C) | N_R,fi,k acciaio Rif. (kN) | SOF. | N_R,fi,k cls Rif. (kN) | SOF. |
|---|---|---|---|---|
| 20 | −35.5 | −35.5 | −20.0 | −20.0 |
| 200 | −35.5 | −35.5 | −19.0 | −19.0 |
| 400 | −35.5 | −35.5 | −15.0 | −15.0 |
| 600 | −16.7 | −16.7 | −9.0 | −9.0 |
| 800 | −3.9 | −3.9 | −3.0 | −3.0 |

(= A·ky,Θ·fyk e A·kc,Θ·fck)

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura. Nessun input.
