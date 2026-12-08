# GS05 — Resistenza e duttilità di curvatura pilastro DCM (EC8) — GeoStru RC-SEC

**Classificazione:** comparativo — pagina del fornitore: confronta l'output RC-SEC con i soli valori finali del libro (ECP, Beeby, Ghali, AICAP), senza derivazione; input in parte letti da screenshot. Diventa validante solo con il testo originale del libro.

Fonte: `fonti/comparativi/01_GeoStru_RC-SEC/05_ductility_check4.pdf` (https://help.geostru.eu/rcsec/en/ductility_check4.htm). Esempio interno GeoStru (nessun riferimento esterno).

## Norma
EN 1992-1-1 + EN 1998-1 (DCM), §5.2.3.4(3) e eq. (5.15)–(5.17) EC8; αcc = 1.00.

## Materiali
- C30/37: fcd = 1.00·30/1.5 = 20.0 MPa (la fonte scrive "50" nel calcolo: refuso)
- B450C: fyd = 391.3 MPa

## Geometria / input
- Quadrato 350 × 350 mm, copriferro baricentrico 40 mm (barre a ±135 mm)
- 8 Ø18 (4 spigoli + 4 a metà lato); staffe Ø6/12 cm + legature (2/Ø6)
- Comb. 1 (uniassiale): N = 400 kN, Mx = 100, My = 0, Vy = 150, Vx = 0
- Comb. 2 (45°): N = 400 kN, Mx = My = 70.71 kNm, Vx = Vy = 106 kN
- Duttilità di curvatura richiesta μφ = 6.8

## Risultati — flessione
| Comb. | N_ult | Mx,ult | My,ult | S.F. | εs,max | εs,min |
|---|---|---|---|---|---|---|
| 1 | 400.20 | 159.16 | 0.00 | 1.592 | 0.00218 | −0.00676 |
| 2 | 400.16 | 99.67 | 99.67 | 1.410 | 0.00254 | −0.00392 |

## Risultati — taglio / confinamento
| Comb. | V_Ed | V_Rd,max | V_Rd,s | θ | ω_wd |
|---|---|---|---|---|---|
| 1 | 150.00 | 323.10 | 185.12 | 21.80° | 0.047 (min 0.047) |
| 2 | 149.91 | 295.27 | 173.59 | 21.80° | 0.049 (min 0.047) |

α = αn·αs = 0.719·0.633 = 0.455.

## Duttilità
- Verifica (5.15) EC8: positiva per entrambe le combinazioni
- Diagramma momento-curvatura diretto, comb. 2 biassiale: μφ = 4.6 < 6.8 → **non verificata**
