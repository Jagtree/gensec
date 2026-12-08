# GS07 — Freccia trave appoggiata (ECP Example 7.6) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/07_deflection_check.pdf` (https://help.geostru.eu/rcsec/en/deflection_check.htm).
Riferimento: European Concrete Platform, *Eurocode 2 Worked Examples* (2008), Ex. 7.6.

## Norma
EN 1992-1-1 §7.4.3 (interpolazione ζ), αe = 15 equivalente a φ = 1.463 (Ecm = 32837 MPa, Ec,eff = Es/15), χ = 1 (EM), ritiro nullo.

## Materiali
- C30/37 (Ecm = 32837 MPa); B450C, Es = 200 GPa

## Geometria / input
- Sezione b × h = 500 × 700 mm, d = 650 mm, As = 7 Ø24 (solo inferiore)
- Trave su due appoggi, L = 10.00 m, carico q = 40 kN/m (g+q)
- Discretizzazione 20 cm

## Risultati
| Grandezza | ECP | RC-SEC |
|---|---|---|
| Freccia a breve termine (cm) | 2.164 | 2.703 |
| Freccia a lungo termine (cm) | 3.571 | 3.657 |
| σc,max AAEM | — | 13.62 MPa (> 13.50 limite) |
| σc,max metodo n (αe=15) | — | 12.94 MPa |

Differenza attribuita al metodo semplificato dell'ECP.
