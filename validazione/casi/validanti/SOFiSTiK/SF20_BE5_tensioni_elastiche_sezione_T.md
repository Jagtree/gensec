# BE5 — Tensioni elastiche in trave a T — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/be5.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/be5.pdf), SOFiSTiK Verification Manual 2026.

## Norma
Elasticità lineare (Navier).

## Materiali
E = 30 000 MPa

## Geometria / input
T: h = 200 mm (h1 = 60 sopra, h2 = 140 sotto il baricentro), b ala = 90 mm, t ala = 40 mm, t anima = 15 mm, Iz = 2000 cm⁴; L = 1 m; Mz = 100 kNm

## Ipotesi
—

## Risultati
| Grandezza | FEABENCH | ASE | Rif. |
|---|---|---|---|
| σmax (MPa) | 300 | 300 | 300 |
| σmin (MPa) | −700 | −700 | −700 |

## Parametri per GenSec

- `code: custom`, legame lineare E = 30 000 MPa (tabulato simmetrico), `compression_pivot: none`.
- `shape: tee`: bf = 90, hf = 40, bw = 15, hw = 160 (baricentro a 60 mm dal lembo superiore, I = 2000 cm4: verificato).
- M = 100 kNm che tende l'ala: Mx = +100, N = 0. Atteso +300 MPa al lembo superiore e -700 MPa a quello inferiore, estrapolati dal piano (`confronta.py`).
- Input: `input_gensec/SF20.yaml`; confronto: `input_gensec/confronta.py SF20`.
