# GS06 — Ampiezza fessure SLE (ECP Example 7.3) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/06_crack_width_check.pdf` (https://help.geostru.eu/rcsec/en/crack_width_check.htm).
Riferimento: European Concrete Platform, *Eurocode 2 Worked Examples* (2008), Ex. 7.3.

## Norma
EN 1992-1-1 §7.3.4, metodo "n" con αe = Es/Ec = 15.

## Materiali
- C30/37; B450C

## Geometria / input
- Trave b × h = 400 × 600 mm
- As (teso) = 6 Ø24, d = 552 mm (la figura riporta "d = 5.2 cm": refuso); A's = 4 Ø14, d' = 46 mm
- M_frequente = 300 kNm (SLE); ULS fittizio Mx = 450 kNm
- k1 = 0.8, k2 = 0.5, k3 = 3.4, k4 = 0.425, kt = 0.4 (lungo termine)

## Risultati (RC-SEC)
| Grandezza | Valore |
|---|---|
| σc,max | 11.64 MPa |
| σs,min (teso) | −233.1 MPa |
| hc,eff | 12.2 cm |
| Ac,eff | 487 cm² |
| ρ_eff | 0.056 |
| εsm − εcm | 0.000879 (min 0.000700) |
| sr,max | 209 mm |
| **wk** | **0.184 mm** (riferimento 0.184; sezione generica 0.183) |
| M_cr | 106.86 kNm |
