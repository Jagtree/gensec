# Esempio 11 — Colonna composta acciaio-cls (profilo parzialmente rivestito) in incendio — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC. Nota: valori DIN ottenuti con programmi "approvati".

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1994-1-2; ISO 834 su 4 lati.

## Materiali
C25/30 (3 % umidità); B500 (fyk = 500 MPa); profilo S235 (fak = 235 MPa)

## Geometria / input
Colonna l = 4000 mm, sezione 300 × 300 mm (profilo in acciaio parzialmente rivestito, tipo nel rapporto Fig. 76; ef = 19 mm, ew = 11 mm, barre con us = 50 mm); estremi incastrati alla rotazione, imperfezione geometrica; N_E,fi = −1700 kN.

## Ipotesi
SAFIR: STEELEC2EN (barre), SILCONC_EN, STEELEC3EN (profilo); rottura = ultimo passo convergente.

## Risultati
| Grandezza | Rif. | SAFIR | Limite |
|---|---|---|---|
| Tempo di rottura (min) | 92 | 91 | ±5 % |
| T barre a 90 min (°C) | 535 | 518 | — |
| T profilo a 90 min (°C) | 447 | 460 | — |
| Spostamento a metà altezza 30 min (mm) | 4.4 | 4.45 | ±5 % |
| Spostamento a metà altezza 60 min (mm) | 5.5 | 6.18 | ±5 % (fuori) |

InfoGraph: 523 °C barre, 469 °C profilo.

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
