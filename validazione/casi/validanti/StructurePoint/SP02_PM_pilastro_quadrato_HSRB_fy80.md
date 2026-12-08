# SP02 — Diagramma P-M pilastro staffato con barre ad alta resistenza (fy = 80 ksi) — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Interaction-Diagram-Tied-Reinforced-Concrete-Column-with-High-Strength-Reinforcing-Bars-ACI-318-19.pdf`.
Stessa sezione di SP01 con Grade 80.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.
Per barre fy > 60 ksi: limite fy per Pn,max (ACI 318-19 §22.4.2.1) e φ con εty = fy/Es.

## Materiali
f'c = 5000 psi; fy = 80 000 psi (551.6 MPa)

## Geometria / input
16 × 16 in; copriferro baricentrico 2.5 in; 4 #9 sup + 4 #9 inf; flessione attorno a x.

## Risultati (φPn kip, φMn kip-ft; mano = spColumn)
| Punto | φPn | φMn mano | φMn spColumn |
|---|---|---|---|
| Max compressione | 1101.1 | 0 | 0 |
| Compressione ammessa | 880.9 | — | — |
| fs = 0 | 650.6 | 182.84 | 182.84 |
| fs = 0.5 fy | 377.0 | 235.45 | 235.45 |
| Bilanciato | 175.4 | 264.58 | 264.58 |
| Tension control | 67.0 | 306.96 | 306.96 |
| Flessione pura | 0 | 278.95 | 278.96 |
| Max trazione | 576.0 (traz.) | 0 | 0 |

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- Come SP01 con fy = 80 ksi = 551.581 MPa (eps_y = 0.002759).
- Input: `input_gensec/SP02.yaml`; confronto: `input_gensec/confronta.py SP02`.
