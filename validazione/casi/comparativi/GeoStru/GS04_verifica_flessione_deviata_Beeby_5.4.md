# GS04 — Verifica a pressoflessione deviata + taglio biassiale (Beeby & Narayanan Ex. 5.4) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/04_biaxial_bending_check.pdf` (https://help.geostru.eu/rcsec/en/biaxial_bending_check.htm).
Riferimento: Beeby & Narayanan, *Designers' Guide to EN 1992-1-1*, Ex. 5.4.

## Norma
EN 1992-1-1, αcc = 0.85, γc = 1.5, γs = 1.15; taglio con valori EC2 raccomandati, cotθ max 2.5.

## Materiali
- C50/60: fcd = 0.85·50/1.5 = 28.3 MPa
- B500C: fyd = 434.8 MPa

## Geometria / input
- Rettangolo b × h = 300 (x) × 400 (y) mm
- 4 Ø32 agli spigoli: x = ±90 mm (copriferro 60 mm sul lato b), y = ±150 mm (copriferro 50 mm sul lato h)
- Sollecitazioni: N = 2000 kN (compr.), Mx = 234 kNm, My = 100 kNm; Vx = 420 kN, Vy = 180 kN

## Risultati — flessione (RC-SEC, N costante)
| Comb. | N | Mx | My | Mx,ult | My,ult | S.F. |
|---|---|---|---|---|---|---|
| 1 biassiale | 2000 | 234 | 100 | 233.79 | 99.90 | 0.999 |
| 2 solo Mx | 2000 | 234 | 0 | 335.24 | 0 | 1.433 |
| 3 solo My | 2000 | 0 | 100 | 0 | 219.72 | 2.197 |

Deformazioni comb. 1: εc,max = 0.0035, εs,max = 0.00260 (compr.), εs,min = −0.00134.
Il riferimento dichiara che l'armatura è la soluzione "esatta" per (2000, 234, 100) → S.F. ≈ 1.

## Risultati — taglio
| Caso | Asw necessaria (cm²/m) |
|---|---|
| Biassiale (Vx=420, Vy=180) | 38.5 (staffa 2 bracci Ø10/4 cm) |
| Uniassiale y | 20.5 |
| Uniassiale x | 9.3 |
