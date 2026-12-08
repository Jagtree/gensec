# Esempi 1–3 — Trasmissione del calore (raffreddamento, riscaldamento, sezione multistrato) — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC.

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
DIN EN 1992-1-2 NA Anhang CC, esempi 1–3 (verifica di funzioni specifiche).

## Materiali
Es. 1: λ = 1 W/mK, cp = 1 J/kgK, ρ = 1000 kg/m³ (costanti).
Es. 2: λ(Θ) lineare a tratti: 1.5 (0 °C), 0.7 (200 °C), 0.5 (1000 °C) W/mK; cp = 1000 J/kgK; ρ = 2400 kg/m³ (≈ calcestruzzo).
Es. 3: lamiera acciaio t = 0.5 mm (proprietà EN 1993-1-2) + riempimento λ = 0.05, cp = 1000, ρ = 50.

## Geometria / input
Es. 1: quadrato 1 × 1 m, T iniziale 1000 °C, un lato esposto a gas 0 °C (solo convezione αc = 1 W/m²K, ε = 0), altri lati adiabatici; T al centro del lato opposto.
Es. 2: quadrato 200 × 200 mm, T iniziale 0 °C, gas 1000 °C su 4 lati, αc = 10, ε = 0.8; T al centro, 0–180 min.
Es. 3: scatolare 201 × 201 mm t = 0.5 mm riempito, gas 1000 °C su 4 lati, αc = 10, ε = 0.8; T al centro.

## Ipotesi
SAFIR: Es. 1 mesh 2 × 50 quadrilateri, Δt = 1 s; Es. 2 mesh 24 × 24, Δt = 10 s; Es. 3 mesh 24 × 24 + 1 elemento nello spessore, Δt = 10 s.

## Risultati
Es. 1 (T al punto X, °C):

| t (s) | Rif. | SAFIR |
|---|---|---|
| 0 | 1000 | 1000 |
| 60 | 999.3 | 999.20 |
| 300 | 891.8 | 891.80 |
| 600 | 717.7 | 717.78 |
| 900 | 574.9 | 574.99 |
| 1200 | 460.4 | 460.52 |
| 1500 | 368.7 | 368.84 |
| 1800 | 295.3 | 295.42 |

Es. 2 (T al centro, °C; tolleranza ±5 K fino a 60 min, ±3 % oltre):

| t (min) | Rif. | SAFIR |
|---|---|---|
| 30 | 36.9 | 32.18 |
| 60 | 137.4 | 132.40 |
| 90 | 244.6 | 241.67 |
| 120 | 361.1 | 362.75 |
| 150 | 466.2 | 469.83 |
| 180 | 554.8 | 559.93 |

Es. 3 (T al centro, °C; tolleranza ±5 K / ±1 %):

| t (min) | Rif. | SAFIR |
|---|---|---|
| 30 | 340.5 | 338.89 |
| 60 | 717.1 | 721.97 |
| 90 | 881.6 | 885.24 |
| 120 | 950.6 | 952.66 |
| 150 | 979.3 | 980.47 |
| 180 | 991.7 | 991.95 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
