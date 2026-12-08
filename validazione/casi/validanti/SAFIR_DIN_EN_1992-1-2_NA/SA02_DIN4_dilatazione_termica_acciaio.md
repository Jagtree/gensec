# Esempio 4 — Dilatazione termica libera di un'asta in acciaio — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1993-1-2 §3.4.1.1 (εth(Θ)).

## Materiali
S355 (fyk = 355 MPa), legame e dilatazione EN 1993-1-2

## Geometria / input
Asta 100 × 100 × 100 mm (l, h, b), scarica, T iniziale 20 °C, temperatura uniforme Θ = 100/300/500/600/700/900 °C; output Δl all'estremo libero.

## Ipotesi
Elementi BEAM 2D/3D, TRUSS, SHELL, SOLID (tutti stessi risultati). Tolleranza ±0.05 mm (Θ ≤ 300 °C), ±1 % oltre.

## Risultati
| Θ (°C) | Δl Rif. (mm) | SAFIR BEAM 2D | SAFIR SOLID |
|---|---|---|---|
| 100 | 0.09984 | 0.0998 | 0.0998 |
| 300 | 0.37184 | 0.371 | 0.372 |
| 500 | 0.67584 | 0.674 | 0.676 |
| 600 | 0.83984 | 0.836 | 0.84 |
| 700 | 1.01184 | 1.01 | 1.01 |
| 900 | 1.18000 | 1.17 | 1.18 |

(= l·εth(Θ) EN 1993-1-2; in tabella SOLID del rapporto il valore a 100 °C è stampato 0.00984: refuso)

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
