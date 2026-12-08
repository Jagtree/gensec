# DCE-EN19 — Fatica sezione in c.a. (cassone) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en19.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en19.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale. §6.8.

## Materiali
C35/45; S500

## Geometria / input
Cassone h = 2000 mm, b = 6000 mm, t = 4000 mm (vedi PDF), L = 20 m; As1 = As2 = 60 cm²; in x = 5 m: LC911 Vz = 610 kN, My = 4575 kNm, Mt = −0.19; LC912 Vz = 660, My = 4950, Mt = −50.20; LC913 Vz = 710, My = 5325, Mt = 99.78

## Ipotesi
Metodo del danno equivalente (Δσs,equ) e verifica cls compresso.

## Risultati
| Grandezza | SOF. (FEM) | Rif. |
|---|---|---|
| Δσs,equ(N*) (MPa) | 74.04 | 76.98 |
| fcd,fat (MPa) | 17.06 | 17.0567 |
| σcd,max,equ TOP (MPa) | ≤ 14.33 | ≤ 14.33 |
| σcd,max,equ (taglio) (MPa) | ≤ 10.39 | ≤ 10.35 |
| ΔσRsk(N*)/γs,fat (MPa) | 152.17 | 152.2 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha fatica. Nessun input.
