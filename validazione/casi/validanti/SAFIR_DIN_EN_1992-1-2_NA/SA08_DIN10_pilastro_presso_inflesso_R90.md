# Esempio 10 — Pilastro in c.a. presso-inflesso in incendio — SAFIR vs DIN EN 1992-1-2 NA

**Classificazione:** validante — riferimento normativo: valori e tolleranze prescritti da DIN EN 1992-1-2/NA Anhang CC. Nota: valori DIN ottenuti con programmi "approvati" (Ansys, STABA-F).

Fonte: `fonti/validanti/05_SAFIR/Ferreira2017_Validation_SAFIR_DIN_EN_1992-1-2_NA.pdf` (J. Ferreira, J.-M. Franssen, T. Gernay, A. Gamba, *Validation of SAFIR through the DIN EN 1992-1-2 NA*, ULiège 2017/2018, http://hdl.handle.net/2268/208197). Sintesi e discussione: `fonti/validanti/05_SAFIR/2018SiF-Ferreira_et_al-SAFIR-validation.pdf`.
Riferimento originale: DIN EN 1992-1-2/NA:2010, Anhang CC (esempi di prova per metodi di calcolo avanzati); valori di riferimento da Hosser et al. (1999), programmi "approvati" Ansys / STABA-F. Gli stessi casi sono validati anche da InfoGraph, FRILO, mbAEC.

## Norma
EN 1992-1-2 metodi avanzati; ISO 834 su 4 lati.

## Materiali
C20/25 silicico (3 % umidità); B500 classe N

## Geometria / input
Pilastro l = 7000 mm, sezione 360 × 360 mm, a = 55 mm; 6 barre (3 compresse + 3 tese, nessuna in asse neutro); N_E,fi = 79 kN con eccentricità e1 = 35 mm, carico orizzontale distribuito w = 1.74 kN/m; vincoli come Fig. 68 del rapporto.

## Ipotesi
SAFIR: 3566 triangoli termici, 20 BEAM; caso B con temperature calcolate su sezione di solo calcestruzzo (barre non modellate termicamente).

## Risultati
| Grandezza | Rif. | SAFIR (barre nel modello termico) | SAFIR (solo cls) | Limite |
|---|---|---|---|---|
| Tempo di rottura (min) | 93 | 103 | 95 | ±3 % |
| T barre d'angolo a 90 min (°C) | 502 | 477 | 484 | — |
| T barre intermedie (°C) | 319 | 302 | 303 | — |
| Spostamento orizzontale in testa (mm) | 381 | 288 | 337 | ±15 % |
| Momento alla base (kNm) | 75.5 | 67.9 | 71.7 | ±5 % |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
