# SP05 — Punto della superficie P-Mx-My, pilastro rettangolare (Pincheira Ex. 10.20.1) — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Biaxial-Bending-Interaction-Diagrams-for-Rectangular-Reinforced-Concrete-Column-Design-ACI-318-19.pdf`.
Riferimento: Pincheira et al., *Reinforced Concrete Design*, 9th ed. 2021, Ex. 10.20.1.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 6000 psi (41.4 MPa, β1 = 0.75); fy = 60 000 psi

## Geometria / input
- Sezione 16 (x) × 20 (y) in (406 × 508 mm); copriferro al baricentro barre 2.5 in
- 10 #8 (0.79 in²): 3 per lato corto (x = −5.5, 0, +5.5 in a y = ±7.5 in) + 2 intermedie per lato lungo (x = ±5.5, y = ±2.5 in) — disposizione dedotta da Fig. 2
- Asse neutro imposto: c = 12.50 in, α = 43.9°

## Risultati (valori nominali)
| Parametro | Riferimento | Mano | spColumn |
|---|---|---|---|
| c (in) | 12.50 | 12.50 | 12.44 |
| d1 (in) | 21.97 | 21.97 | 21.97 |
| εs1 | 0.00227 | 0.00227 | 0.00228 |
| Pn (kip) | 426.0 | 425.37 | 426.64 |
| Mnx (kip-ft) | 321.0 | 321.28 | 320.84 |
| Mny (kip-ft) | 201.0 | 200.64 | 200.92 |

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 6000 psi, beta1 = 0.75; fy = 60 ksi. Riferimento gia' nominale (mano: Pn 425.37, Mnx 321.28, Mny 200.64).
- 16 (x) x 20 (y) in; 10 #8 con coordinate dalla Tabella 1 del PDF: x = -5.5 (y = -7.5, -2.5, 2.5, 7.5), x = 0 (y = +-7.5), x = +5.5 (y = -7.5, -2.5, 2.5, 7.5) in dal baricentro.
- Piano: c = 12.50 in, normale verso la compressione n = (sin 43.9, cos 43.9); verificato sulle d delle barre del PDF.
- Input: `input_gensec/SP05.yaml`; confronto: `input_gensec/confronta.py SP05`.
