# SP04 — Diagramma P-M setto "barbell" con elementi di bordo asimmetrici — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Interaction-Diagram-Barbell-Concrete-Shear-Wall-Unsymmetrical-Boundary-Elements-ACI-318-19.pdf`.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 4000 psi (27.6 MPa); fy = 60 000 psi; copriferro netto 2 in

## Geometria / input (dal PDF, Tab. 1–2; vedere Fig. 1 per la disposizione completa)
Calcestruzzo: parte 1 = 14.0 × 140.0 in (flangia, 1960 in²); parte 2 = anima 360.0 × 14.0 in (5040 in²); parte 3 = 24.0 × 24.0 in (bordo, 576 in²); Ac,tot = 7576 in².
Altezza totale 14 + 360 + 24 = 398 in. Armature (d dal lembo della flangia):

| Strati | As/barra (in²) | n barre | d (in) | Zona |
|---|---|---|---|---|
| 1 | 0.79 (#8) | 12 | 2.5 | flangia (muro di sostegno) |
| 2 | 0.79 | 12 | 11.5 | flangia |
| 3–32 | 0.31 (#5) | 2 per strato | 20.0 → 368.0 passo 12 | anima |
| 33 | 0.79 | 3 | 376.5 | pilastro di bordo |
| 34 | 0.79 | 2 | 386.0 | pilastro di bordo |
| 35 | 0.79 | 3 | 395.5 | pilastro di bordo |

## Risultati (φPn kip, φMn kip-ft)
Momento attorno a −Y:
| Punto | φPn mano | φPn spCol | φMn mano | φMn spCol |
|---|---|---|---|---|
| Max compressione | 18 357.3 | 18 357.3 | 2 605.20 | 2 605.14 |
| Compr. ammessa | 14 685.8 | 14 685.8 | — | — |
| fs = 0 | 15 461.0 | 15 461.0 | 52 236.95 | 52 237.39 |
| fs = 0.5 fy | 12 519.6 | 12 519.6 | 85 349.18 | 85 349.34 |
| Bilanciato | 10 657.9 | 10 657.9 | 97 424.46 | 97 424.52 |
| Tension control | 11 097.6 | 11 097.6 | 138 109.08 | 138 108.97 |
| Flessione pura | 0 | 0 | 27 407.84 | 27 406.32 |
| Max trazione | 2 369.5 | 2 369.5 | 3 823.88 | 3 823.87 |

Momento attorno a +Y:
| Punto | φPn mano | φPn spCol | φMn mano | φMn spCol |
|---|---|---|---|---|
| Max compressione | 18 357.3 | 18 357.3 | 2 605.20 | 2 605.17 |
| Compr. ammessa | 14 685.8 | 14 685.8 | — | — |
| fs = 0 | 11 614.0 | 11 614.1 | 77 723.02 | 77 723.02 |
| fs = 0.5 fy | 8 417.7 | 8 417.7 | 95 118.91 | 95 118.94 |
| Bilanciato | 6 299.7 | 6 299.7 | 98 452.49 | 98 452.51 |
| Tension control | 5 053.9 | 5 053.9 | 116 035.57 | 116 035.62 |
| Flessione pura | 0 | 0 | 48 401.99 | 48 401.51 |
| Max trazione | 2 369.5 | 2 369.5 | 3 823.88 | 3 823.87 |

Nota: il momento a compressione massima ≠ 0 perché la sezione è asimmetrica (momento riferito al baricentro geometrico).

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 4000 psi, beta1 = 0.85; fy = 60 ksi.
- Poligono (in pollici, ala in alto): ala 140 x 14, anima 14 x 360, pilastro 24 x 24, tutti centrati sullo stesso asse (Fig. 1). Altezza 398 in, y = 398 - d.
- Armatura del CALCOLO (Ast = 43.88 in2): 2 x 12 #8 nell'ala, 30 strati di 2 #5 nell'anima, 3 + 2 + 3 #8 nel pilastro. La figura riporta anche un'armatura "final" (16#11, 120#9, 24#8) che NON e' quella dei punti di controllo.
- x trasversali delle barre: ipotesi (ininfluenti per la flessione nel piano del setto).
- Momenti riferiti al baricentro geometrico (160.22 in dal lembo dell'ala): coincide con il riferimento GenSec. "-Y" = ala compressa = Mx < 0; "+Y" = pilastro compresso = Mx > 0. A Po il momento non e' nullo (2605.20/0.65 kip-ft).
- Input: `input_gensec/SP04.yaml`; confronto: `input_gensec/confronta.py SP04`.
