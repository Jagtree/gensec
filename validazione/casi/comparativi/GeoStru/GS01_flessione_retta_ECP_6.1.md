# GS01 — Verifica a flessione retta (ECP Example 6.1) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/01_esempio_1.pdf` (https://help.geostru.eu/rcsec/en/esempio_1.htm),
riferimento originale: European Concrete Platform, *Eurocode 2 Worked Examples* (2008), Ex. 6.1.

## Norma
EN 1992-1-1:2004, αcc = 0.85, γc = 1.5, γs = 1.15. Classe di duttilità DCL (no EC8).

## Materiali
- Calcestruzzo C30/37: fcd = 0.85·30/1.5 = 17.0 MPa
- Acciaio B450C: fyd = 450/1.15 = 391.3 MPa

## Geometria / input
- Sezione rettangolare b × h = 500 × 1000 mm, copriferro (baricentro barre) 50 mm
- As = A's = 5000 mm² (6+6 barre Ø 32.573 mm fittizio)
- Percorso di carico: N costante; M assegnato fittizio (300 kNm) solo per ottenere M ultimo

## Ipotesi
- ECP: metodo semplificato (stress block); RC-SEC: legame parabola-rettangolo a fibre
- Area di cls occupata dalle barre non dedotta (GenSec: `embedded: false`)

## Risultati
| N_Ed (kN) | M_Rd ECP (kNm) | Mx ult RC-SEC (kNm) | GenSec (test_O01) |
|---|---|---|---|
| 600 | 2031 | 2035 | 2035.4 |
| 2000 | 2524 | 2519 | 2519.0 |
| 5000 | 2606 | 2582 | 2582.1 |
| 10000 | 1000 | 986 | 991.8 |
