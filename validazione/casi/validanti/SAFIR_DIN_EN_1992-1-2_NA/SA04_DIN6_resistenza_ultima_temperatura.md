# Esempio 6 — Resistenza assiale ultima a temperatura uniforme — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1993-1-2 (ky,Θ), EN 1992-1-2 (kc,Θ, silicico).

## Materiali
S355; C20/25

## Geometria / input
Stesse aste di SA03 (acciaio 10 × 10 mm, cls 31.6 × 31.6 mm); riscaldamento senza carico poi carico crescente fino a rottura; instabilità esclusa. Stessi dati in SOFiSTiK BE34 (SF23).

## Ipotesi
Tolleranza ±0.5 kN e ±3 %.

## Risultati
| Θ (°C) | N_R,fi acciaio Rif. (kN) | SAFIR | N_R,fi cls Rif. (kN) | SAFIR |
|---|---|---|---|---|
| 20 | −35.5 | −35.5 | −20 | −20.0 |
| 200 | −35.5 | −35.5 | −19 | −19.0 |
| 400 | −35.5 | −35.5 | −15 | −15.0 |
| 600 | −16.7 | −16.7 | −9 | −9.0 |
| 800 | −3.9 | −3.9 | −3 | −3.0 |


## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
