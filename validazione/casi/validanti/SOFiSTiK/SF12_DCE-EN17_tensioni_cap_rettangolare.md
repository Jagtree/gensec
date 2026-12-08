# DCE-EN17 — Tensioni in sezione rettangolare precompressa (post-tesa) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en17.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en17.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale. §5.10 (forza di tesatura).

## Materiali
C35/45 (Ecm = 34 000 MPa); Y1770 (fp0.1k = 1520 MPa, Ep = 195 000 MPa)

## Geometria / input
Trave appoggiata L = 20 m, sezione 1000 × 1000 mm, d = 950 mm; cavo BBV L19 (19 × 150 mm² = 28.5 cm²), guaina Ø97 mm; αE,p = 5.74, Ac,netta = 0.9926 m², Ac,ideale = 1.013 m². In mezzeria: Mg = 1250 kNm, Np = −3651.1 kN.
Pm,max = 3898.8 kN (σ = 1368 MPa), Pm0 = 3682.2 kN (σ = 1292 MPa).

## Ipotesi
Tensioni al lembo inferiore σc,b = N/A + N·zp/W + M/W su sezione netta (prima dell'iniezione) e ideale (dopo); 4 casi (vedi PDF Tab. 2).

## Risultati
| Caso | σc,b SOF. (MPa) | σc,b Rif. | My SOF. (kNm) | My Rif. |
|---|---|---|---|---|
| 1 | −12.47 | −12.47 | −1435.88 | −1435.91 |
| 2 | −4.82 | −4.82 | −185.88 | −185.91 |
| 3 | −11.76 | −11.76 | −1406.08 | −1406.11 |
| 4 | −4.51 | −4.51 | −156.08 | −156.11 |

## Parametri per GenSec

- Calcolo elastico: cls lineare Ecm = 34 000 MPa (tabulato), `code: custom`, `compression_pivot: none`.
- Cavo in mezzeria a z_cp = 390.1 mm sotto il baricentro lordo, cioe' y = 109.9 mm (PDF p. 6; la d = 950 mm della Tab. 1 non e' la posizione in mezzeria).
- Fase 0 (casi I-II): sezione netta 1000 x 1000 con foro Phi 97 al livello del cavo, nessuna barra. Np = -3653.0 kN, Mx = +1435.91 (I) e +185.91 kNm (II), riferiti al baricentro netto (riferimento GenSec). Baricentro netto: 2.90 mm sopra quello lordo in GenSec, 2.978 mm nel PDF (effetto sul momento circa 0.3 kNm).
- Fase 1 (casi III-IV): sezione lorda + barra elastica Ep = 195 000 MPa, Ap = 2850 mm2, `embedded: true`, che da' (alpha_E - 1) Ap come Ade = 1.013 m2 del PDF. Mx = Np z_cp = +1425.04 (III) e +175.04 kNm (IV), riferiti al baricentro lordo: equivalenti ai -1406.11 e -156.11 kNm di SOFiSTiK riferiti al baricentro ideale.
- Grandezza: sigma al lembo inferiore, estrapolata dal piano risolto (`confronta.py`). Attesi -12.47, -4.82, -11.76, -4.51 MPa.
- Input: `input_gensec/SF12_cs0.yaml` e `SF12_cs1.yaml`; confronto: `input_gensec/confronta.py SF12`.
