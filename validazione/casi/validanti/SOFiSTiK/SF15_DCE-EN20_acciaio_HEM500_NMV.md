# DCE-EN20 — Sezione in acciaio HEM 500 a N + My + Vz — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en20.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en20.pdf), SOFiSTiK Verification Manual 2026.

## Norma
EN 1993-1-1:2005 §6.2.8–6.2.9, γM0 = 1.0, classe 1.

## Materiali
S235

## Geometria / input
HEM 500: b = 306, h = 524, tf = 40, tw = 21, r = 27 mm, A = 344.298 cm²; N = −5000 kN, My = 450 kNm, Vz = 1400 kN

## Ipotesi
Interazione plastica con riduzione per taglio.

## Risultati
| Grandezza | SOFiSTiK | Rif. |
|---|---|---|
| Utilizzo N | 0.618 | 0.618 |
| N_Ed/N_V,Rd | 0.712 | 0.712 |
| Utilizzo Vz | 0.797 | 0.797 |
| Utilizzo My | 0.270 | 0.270 |
| Utilizzo totale My,red | 0.952 | 0.846 (differenza dichiarata: SOFiSTiK più conservativo) |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha interazione N-M con riduzione per taglio; inoltre i raccordi r = 27 mm richiedono un poligono (`h_section` non ha raccordi). Nessun input.
