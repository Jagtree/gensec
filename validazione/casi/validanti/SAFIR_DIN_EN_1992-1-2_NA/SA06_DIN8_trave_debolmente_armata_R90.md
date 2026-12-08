# Esempio 8 — Trave debolmente armata, area di armatura per R90 — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1992-1-2 metodi avanzati; ISO 834 su 3 lati (EN 1991-1-2).

## Materiali
C20/25 silicico (fc = 20 MPa, umidità 3 %, ρ = 2400 kg/m³), λ limite superiore EN 1992-1-2 §3.3.3; B500 classe N laminato a caldo (fy = 500 MPa); proprietà termiche acciaio EN 1994-1-2

## Geometria / input
Trave appoggiata l = 3000 mm, b × h = 200 × 380 mm, 2 barre inferiori, a = 45 mm (asse dal fondo), as = 55 mm (asse dal lato); q_E,fi = 29 kN/m; αc = 25 W/m²K, εm = 0.7.

## Ipotesi
Si cerca As tale che t_rottura = 90 min. SAFIR: 20 BEAM 2D, dinamico, rottura = ultimo passo convergente; acciaio duttilità classe B.

## Risultati
| Grandezza | Rif. DIN | SAFIR | Limite |
|---|---|---|---|
| T barre a 90 min (°C) | 562 | 544 | — |
| As necessaria (cm²) | 3.56 | 3.29 (2 Ø14.47) | ±10 % (−7.61 %) |
| Freccia a rottura | — | 106 mm (l/28.3) | — |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
