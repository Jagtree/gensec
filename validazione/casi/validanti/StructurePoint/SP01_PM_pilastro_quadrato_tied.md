# SP01 — Diagramma P-M pilastro quadrato staffato (Wight Ex. 11-1) — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Interaction-Diagram-Tied-Reinforced-Concrete-Column-Design-Strength-ACI-318-19.pdf`.
Riferimento: J. Wight, *Reinforced Concrete Mechanics and Design*, 8th ed. 2021, Ex. 11-1.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 5000 psi (34.5 MPa); fy = 60 000 psi (413.7 MPa)

## Geometria / input
- Sezione 16 × 16 in (406 × 406 mm); copriferro al baricentro barre 2.5 in (63.5 mm)
- 4 #9 superiori + 4 #9 inferiori (#9: 1.00 in² = 645 mm²); flessione attorno a x

## Ipotesi
7 punti di controllo (εs = 0, 0.5 fy, fy, εy + 0.003, flessione pura, trazione max).

## Risultati (valori fattorizzati φPn, φMn)
| Punto | φPn rif. | φPn mano | φPn spColumn | φMn rif. | φMn mano | φMn spColumn |
|---|---|---|---|---|---|---|
| Max compressione | 997 | 997.1 | 997.1 | 0 | 0 | 0 |
| Compressione ammessa | 798 | 797.7 | 797.7 | — | — | — |
| fs = 0 | 622 | 622.3 | 622.3 | 170 | 169.86 | 169.86 |
| fs = 0.5 fy | 422 | 421.9 | 421.9 | 220 | 220.05 | 220.05 |
| Bilanciato | 271 | 270.9 | 270.9 | 251 | 250.77 | 250.77 |
| Tension control | 170* | 171.6 | 171.6 | 286* | 286.75 | 286.75 |
| Flessione pura | 0 | 0 | 0 | 214 | 213.96 | 213.91 |
| Max trazione | 432 (traz.) | 432.0 | 432.0 | 0 | 0 | 0 |

\* il riferimento arrotonda εt da 0.00507 a 0.0051. Unità: kip, kip-ft.

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 34.474 MPa, beta1 = 0.80; fy = 413.685 MPa.
- Sezione 406.4 x 406.4 mm; 4 + 4 #9 (645.16 mm2/barra) a y = 63.5 e 342.9 mm, x = 63.5, 156.6, 249.8, 342.9 mm (passo uniforme: ipotesi, ininfluente).
- Lembo compresso in alto (Mx < 0). Punti: Po, fs = 0, 0.5 fy, fy, eps_y + 0.003 sulla barra a y = 63.5; flessione semplice con `attained_moment`; trazione uniforme.
- Input: `input_gensec/SP01.yaml`; confronto: `input_gensec/confronta.py SP01`.
