# GS08 — Instabilità colonna a mensola, curvatura nominale (AICAP) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/08_example_instability.pdf` (https://help.geostru.eu/rcsec/en/example_instability.htm).
Riferimento: AICAP, *Guida all'uso dell'Eurocodice 2*, Vol. I.

## Norma
EN 1992-1-1 §5.8.8 (curvatura nominale), eq. (5.31)–(5.37); l0 = 2·l (fig. 5.7 g).

## Materiali
- C40/50; B450C

## Geometria / input
- Quadrato 700 × 700 mm, 10+10 Ø24 sui due lati opposti (1 per spigolo + 8 di parete in direzione Y); d = 65.0 cm
- l = 12.00 m, l0 = 24.00 m; λ = 118.8; λ_lim = 39.8
- N_d = 1000 kN, F_d = 40 kN in testa, e0 = 0.40 m → M0d = 1000·0.40 + 40·12 = 880 kNm; ei = 0 (già in e0)

## Risultati
| Grandezza | AICAP | RC-SEC eq. (5.34) | RC-SEC M-χ biassiale |
|---|---|---|---|
| Kr / Kφ | — | 1.00 / 1.00 | φef = 2.50, Kφ = 1.00 |
| 1/r (1/cm) | — | 0.0000669 | 0.0000485 |
| e2 (cm) | — | 38.53 | — |
| M2 (kNm) | 390 | 385.28 | 279.63 |
| M_Ed = M0 + M2 (kNm) | — | 1265.28 | 1159.63 |
| M_Rd (kNm) | — | 1361.07 | 1287.23 |
| Spostamento max (cm) | — | — | 27.96 |
| εc / εs alla curvatura | — | — | 0.0012 / −0.0020 |
