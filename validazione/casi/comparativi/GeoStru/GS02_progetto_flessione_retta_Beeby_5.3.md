# GS02 — Progetto armatura a pressoflessione retta + taglio (Beeby & Narayanan Ex. 5.3) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/02_uniaxial_bending_design.pdf` (https://help.geostru.eu/rcsec/en/uniaxial_bending_design.htm).
Riferimento originale: Beeby & Narayanan, *Designers' Guide to EN 1992-1-1*, Thomas Telford 2005, Ex. 5.3.

## Norma
EN 1992-1-1, αcc = 0.85, γc = 1.5, γs = 1.15, cotθ max = 2.5.

## Materiali
- C30/37: fcd = 17.0 MPa
- Acciaio: testo "S500C" ma calcolo con fyk = 450 → fyd = 391.3 MPa (incoerenza nella fonte)

## Geometria / input
- Rettangolo b × h = 300 × 500 mm, d = 450 mm, d' = 50 mm
- Armatura simmetrica su due soli livelli As = A's (A'/A = 1), barre Ø14/Ø16, staffe Ø8/Ø10
- Sollecitazioni SLU: N = 1875 kN (compressione), Mx = 280 kNm; V_Ed = 300 kN

## Ipotesi
- Riferimento: armatura da abaco; RC-SEC: progetto a fibre parabola-rettangolo

## Risultati
| Grandezza | Riferimento | RC-SEC |
|---|---|---|
| As,tot (cm²) | 23.45 (abaco) | 24.13 (6+6 Ø16) |
| M_Rd con armatura progettata (kNm) | — | 287.2 (≥ 280) |
| Staffe a taglio | — | 2 bracci Ø8/9 cm |

**Uso per GenSec:** con 6+6 Ø16 (As = A's = 12.06 cm²) a N = 1875 kN verificare M_Rd ≈ 287 kNm.
