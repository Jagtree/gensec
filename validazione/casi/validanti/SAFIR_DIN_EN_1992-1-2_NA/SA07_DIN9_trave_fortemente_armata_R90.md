# Esempio 9 — Trave fortemente armata, area di armatura per R90 — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
Come SA06.

## Materiali
Come SA06 (C20/25, B500)

## Geometria / input
Trave l = 3000 mm, b × h = 200 × 380 mm; 6 barre su due strati: distanze assi a1,2,3 = 70 mm, a4,5,6 = 40 mm (vedi Fig. 61 del rapporto); q_E,fi = 62.9 kN/m; ISO 834 su 3 lati, αc = 25, εm = 0.7.

## Ipotesi
La rottura dipende dal criterio: ultimo passo convergente vs criteri EN 1363-1 (freccia limite e velocità di freccia).

## Risultati
| Grandezza | Rif. DIN | SAFIR | Limite |
|---|---|---|---|
| T barre d'angolo a 90 min (°C) | 656 | 629 | — |
| As necessaria (cm²) | 9.76 | 8.21 (ultimo passo) | ±10 % (−15.9 %, fuori) |

Con il criterio EN 1363-1 l'area cade entro i limiti (articolo SiF 2018, Fig. 2, As = 8.84 cm²).

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
