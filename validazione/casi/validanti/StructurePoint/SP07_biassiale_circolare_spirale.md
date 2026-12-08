# SP07 — Punto della superficie P-Mx-My, pilastro circolare con spirale — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Biaxial-Bending-Interaction-Diagrams-for-Spiral-Reinforced-Circular-Concrete-Column-Design-ACI-318-19.pdf`.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 5000 psi; fy = 60 000 psi

## Geometria / input
- Diametro 16 in (406 mm); copriferro netto 2.0 in
- 6 barre #6 (0.44 in²) equidistanti su circonferenza
- Asse neutro imposto: c = 10.05 in, α = 50°; distanze barre dal lembo compresso: d6 = 2.83, d1 = 4.63, d5 = 6.20, d2 = 9.80, d4 = 11.37, d3 = 13.17 in
- Area compressa (a = 8.04 in): Acomp = 101.18 in², baricentro x̄ = 2.58, ȳ = 2.17 in

## Risultati (fattorizzati, φ spirale = 0.75)
| Parametro | Mano | spColumn |
|---|---|---|
| c (in) | 10.05 | 10.05 |
| εs3 | 0.00093 | 0.00093 |
| φPn (kip) | 352.64 | 352.64 |
| φMnx (kip-ft) | 70.13 | 70.13 |
| φMny (kip-ft) | 83.15 | 83.15 |

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 5000 psi, beta1 = 0.80; fy = 60 ksi. phi = 0.75 (spirale).
- D = 16 in; 6 #6 (283.87 mm2) su R = 5.25 in (= 8 - 2.0 - 0.375 - 0.375).
- **Refuso del PDF:** nella Tabella 1 i bracci x e y delle barre sono scambiati. Coordinate corrette (x, y) = (0, 5.25), (-4.55, 2.63), (-4.55, -2.63), (0, -5.25), (4.55, -2.63), (4.55, 2.63) in: sono le uniche che riproducono le somme del PDF (Mny = 110.87, Mnx = 93.51 kip-ft nominali) e le d delle barre.
- Piano: c = 10.05 in, n = (sin 50, cos 50).
- Input: `input_gensec/SP07.yaml`; confronto: `input_gensec/confronta.py SP07`.
