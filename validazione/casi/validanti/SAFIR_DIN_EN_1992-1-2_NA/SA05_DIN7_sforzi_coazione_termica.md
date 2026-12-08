# Esempio 7 — Sforzi di coazione in trave incastrata (temperatura uniforme e gradiente) — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1993-1-2 (legame e dilatazione).

## Materiali
Acciaio fittizio fy(20 °C) = 650 MPa (per restare elastico), Ea = 210 000 MPa, proprietà termo-meccaniche EN 1993-1-2

## Geometria / input
Trave incastrata-incastrata l = 1000 mm, sezione 100 × 100 mm. Caso A: Θ = 120 °C uniforme. Caso B: Θ superiore 20 °C, inferiore 220 °C (lineare). Output: N, M e σ al lembo inferiore.

## Ipotesi
SAFIR: 20 fibre da 5 mm (T al centro fibra: 25 → 215 °C), 1 BEAM 2D. Tolleranza ±1 % (N, M), ±5 % (σ).

## Risultati
| Caso | Grandezza | Rif. | SAFIR |
|---|---|---|---|
| 120/120 | N (kN) | −2585 | −2584.8 |
| 120/120 | M (kNm) | 0 | 0 |
| 120/120 | σ inf (MPa) | −258.5 | −258 |
| 20/220 | N (kN) | −2511 | −2510.6 |
| 20/220 | M (kNm) | −40.3 | −40.207 |
| 20/220 | σ inf (MPa) | −479 | −469 (478 con 200 fibre) |

Caso test diretto per un integratore a fibre con deformazioni termiche imposte.

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
