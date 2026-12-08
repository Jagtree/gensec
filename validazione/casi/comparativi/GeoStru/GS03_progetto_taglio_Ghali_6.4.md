# GS03 — Progetto staffe a taglio (Ghali & Favre Ex. 6.4) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/03_uniaxial_shear_design.pdf` (https://help.geostru.eu/rcsec/en/uniaxial_shear_design.htm).
Riferimento: A. Ghali, R. Favre, *Concrete Structures: Stresses and Deformations*, 1986, Ex. 6.4.

## Norma
EN 1992-1-1 §6.2.3 (puntone inclinato variabile), αcc = 0.85, cotθ ≤ 2.5.

## Materiali
- C30/37: fcd = 17.0 MPa; ν1 = 0.616 (imposto, ≠ valore EC2 0.6(1−fck/250) = 0.528)
- Staffe B450C: fywd = 391.3 MPa

## Geometria / input
- Trave rettangolare b × h = 200 × 800 mm, d = 750 mm, d' = 50 mm
- Braccio z = 675 mm (armatura longitudinale scelta per ottenere z)
- V_Ed = 600 kN; staffe Ø12 a 2 bracci

## Risultati
| Grandezza | Riferimento | RC-SEC |
|---|---|---|
| Staffe | 2 bracci Ø12/17.0 cm | 2 bracci Ø12/17.8 cm |
| θ puntoni | 29.0° | 29.04° |
