# DL01 — Pilastro in c.a., verifica al fuoco con metodo semplificato A (EC2-1-2 §5.3.2) — Dlubal RFEM 6

**Classificazione:** validante — riferimento indipendente: soluzione analitica derivata nel documento (EN 1992-1-2 §5.3.2). Nota: dimensioni e materiali solo nel PDF/riferimento DBV.

Fonte: `fonti/validanti/10_Dlubal/VE_001026.pdf` (pagina stampata da https://www.dlubal.com/en/downloads-and-information/examples-and-tutorials/verification-examples/001026).
Riferimento: DBV, *Beispiele zur Bemessung nach Eurocode 2, Band 1: Hochbau*, Ernst & Sohn 2012.

## Norma
DIN EN 1992-1-1 + DIN EN 1992-1-2 §5.3.2 (metodo A, Tab. 5.2a, eq. 5.7); ηfi = 0.61; β (lunghezza libera in incendio) = 0.5.

## Materiali
Vedi PDF (figure del modello); dati geometrici e materiali non presenti nel testo estraibile — riportati nel riferimento DBV.

## Geometria / input
- Pilastro, l0 = 4.20 m (k = 1.0), raggio d'inerzia i = 57.7 mm (→ sezione quadrata ≈ 200 mm), λ ≈ 73
- Combinazione governante 1.35·LC1 + 0.75·LC2 + 1.5·LC3 → N_Ed = 738 kN
- Classe edificio 4 → requisito R60

## Ipotesi
Fire resistance R da eq. (5.7) con μfi ricalcolato (il riferimento assume μfi = ηfi).

## Risultati
| Grandezza | RFEM | Analitico |
|---|---|---|
| N_Ed (kN) | 737.55 | 738.0 |
| λ | 72.746 | 73.0 |
| n (forza normale relativa) | 0.930 | 0.932 |
| As,min (cm²) | 2.540 | 2.540 |
| As,req (cm²) | 12.480 | 12.400 |
| N_Ed,fi (kN) | 452.856 | 453.0 |
| N_Rd (kN) | 798.835 | 800.0 |
| μfi | 0.570 | 0.566 |
| b_min richiesto (mm) | 216.7 | 217.0 |
| a richiesto (mm) | 39.3 | 39.3 |
| ω | 0.689 | 0.690 |
| Rηfi | 35.948 | 35.69 |
| Ra / Rl / Rb / Rn | 16.0 / 27.84 / 18.0 / 0 | 16.0 / 27.8 / 18.0 / 0 |
| R (min) | 83 | 82 |

## Parametri per GenSec

Non applicabile oggi: GenSec non ha analisi termica e legami in temperatura (futuro motore termico). Nessun input.
