# Esempio 5 — Legami σ-ε dipendenti dalla temperatura (acciaio e calcestruzzo) — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1993-1-2 §3.2 (acciaio), EN 1992-1-2 §3.2.2 (calcestruzzo silicico) + dilatazione termica.

## Materiali
Acciaio S355 (fy = 355 MPa); calcestruzzo C20/25 silicico (fc = 20 MPa)

## Geometria / input
Acciaio: asta l = 100, sezione 10 × 10 mm (A = 100 mm²). Calcestruzzo: l = 100, sezione 31.6 × 31.6 mm (A ≈ 998.6 mm²). Temperatura uniforme 20/200/400/600/800 °C; carico di compressione σ/f(Θ) = 0.2/0.6/0.9; output Δl (termico + meccanico). Stessi dati in SOFiSTiK BE33 (SF22).

## Ipotesi
1 BEAM 2D, instabilità esclusa; carico applicato dopo il riscaldamento. Tolleranza ±3 %.

## Risultati
Acciaio (F in N, Δl in mm; negativo = accorciamento):

| Θ | σ/fy | ky,Θ | F | Δl Rif. | Δl SAFIR |
|---|---|---|---|---|---|
| 20 | 0.2 / 0.6 / 0.9 | 1 | −7100 / −21300 / −31950 | −0.034 / −0.101 / −0.152 | −0.0338 / −0.101 / −0.152 |
| 200 | 0.2 / 0.6 / 0.9 | 1 | idem | 0.194 / 0.119 / −0.159 | 0.194 / 0.119 / −0.159 |
| 400 | 0.2 / 0.6 / 0.9 | 1 | idem | 0.472 / 0.293 / −0.451 | 0.472 / 0.293 / −0.451 |
| 600 | 0.2 / 0.6 / 0.9 | 0.47 | −3337 / −10011 / −15017 | 0.789 / 0.581 / −0.162 | 0.789 / 0.581 / −0.162 |
| 800 | 0.2 / 0.6 / 0.9 | 0.11 | −781 / −2343 / −3515 | 1.059 / 0.914 / 0.170 | 1.06 / 0.915 / 0.171 |

Calcestruzzo:

| Θ | σ/fc | kc,Θ | F (N) | Δl Rif. | Δl SAFIR |
|---|---|---|---|---|---|
| 20 | 0.2 / 0.6 / 0.9 | 1 | −3994 / −11983 / −17974 | −0.0334 / −0.104 / −0.176 | idem |
| 200 | 0.2 / 0.6 / 0.9 | 0.95 | −3795 / −11384 / −17075 | 0.107 / −0.0474 / −0.2075 | 0.107 / −0.0474 / −0.207 |
| 400 | 0.2 / 0.6 / 0.9 | 0.75 | −2996 / −8987 / −13481 | 0.356 / 0.075 / −0.216 | idem |
| 600 | 0.2 / 0.6 / 0.9 | 0.45 | −1797 / −5392 / −8088 | 0.685 / −0.0167 / −0.744 | idem |
| 800 | 0.2 / 0.6 / 0.9 | 0.15 | −599 / −1797 / −2696 | 1.066 / 0.365 / −0.363 | 1.07 / 0.365 / −0.363 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
