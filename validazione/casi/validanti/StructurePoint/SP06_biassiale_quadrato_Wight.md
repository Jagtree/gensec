# SP06 — Punto della superficie P-Mx-My, pilastro quadrato (Wight Ex. 11-5) — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Biaxial-Bending-Interaction-Diagrams-for-Square-Reinforced-Concrete-Column-Design-ACI-318-19.pdf`.
Riferimento: J. Wight, *Reinforced Concrete Mechanics and Design*, 8th ed., Ex. 11-5.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 4000 psi (β1 = 0.85); fy = 60 000 psi

## Geometria / input
- Sezione 16 × 16 in; copriferro al baricentro barre 2.4 in → barre a x, y = ±5.6 in
- 8 #8 (0.79 in²): 4 agli spigoli + 4 a metà lato
- Asse neutro imposto: c = 12.66 in, α = 30° (interseca l'asse di simmetria verticale a 10 in dal lembo)

## Risultati intermedi (mano): Cc = 424.59 kip, Pn = 485.54 kip, Mny = 95.56, Mnx = 197.11 kip-ft

## Risultati (fattorizzati, φ = 0.65)
| Parametro | Riferimento | Mano | spColumn |
|---|---|---|---|
| c (in) | 12.66 | 12.66 | 12.64 |
| d5 (in) | 18.58 | 18.58 | 18.58 |
| εs5 | 0.00140 | 0.00140 | 0.00141 |
| φPn (kip) | 315.0 | 315.60 | 314.68 |
| φMnx (kip-ft) | 128.33 | 128.12 | 128.15 |
| φMny (kip-ft) | 62.33 | 62.12 | 62.19 |

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 4000 psi, beta1 = 0.85; fy = 60 ksi. phi = 0.65.
- 16 x 16 in; 8 #8 a (+-5.6, +-5.6), (0, +-5.6), (+-5.6, 0) in dal baricentro (Tabella del PDF).
- Piano: c = 12.66 in, n = (sin 30, cos 30); verificato sulle d delle barre.
- Input: `input_gensec/SP06.yaml`; confronto: `input_gensec/confronta.py SP06`.
