# SP03 — Diagramma P-M pilastro circolare con spirale — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Interaction-Diagram-Circular-Spiral-Reinforced-Concrete-Column-ACI-318-19.pdf`.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 5000 psi; fy = 60 000 psi

## Geometria / input
- Diametro 20 in (508 mm); copriferro netto 1.5 in
- 8 barre #10 (1.27 in²), Ast = 10.16 in²; strati (d dal lembo compresso):

| Strato | d (in) | n | As/barra (in²) |
|---|---|---|---|
| 1 | 2.64 | 1 | 1.27 |
| 2 | 4.79 | 2 | 1.27 |
| 3 | 10.00 | 2 | 1.27 |
| 4 | 15.21 | 2 | 1.27 |
| 5 | 17.37 | 1 | 1.27 |

## Risultati
Punto bilanciato (nominale): c = 10.28 in, d5 = 17.36 in, εs5 = 0.00207, Pn = 519 kip, Mn = 408 kip-ft (rif. = mano = spColumn).

| Punto | φPn (kip) | φMn mano | φMn spColumn |
|---|---|---|---|
| Max compressione | 1426.2 | 0 | 0 |
| Compressione ammessa | 1212.3 | — | — |
| fs = 0 | 984.5 | 208.16 | 208.16 |
| fs = 0.5 fy | 642.2 | 281.43 | 281.43 |
| Bilanciato | 389.2 | 305.80 | 305.80 |
| Tension control | 26.6 | 295.31 | 295.31 |
| Flessione pura | 0 | 288.09 | 288.10 |
| Max trazione | −548.6 | 0 | 0 |

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 5000 psi, beta1 = 0.80; fy = 60 ksi. Spirale: phi = 0.75 in compressione.
- Cerchio D = 508 mm (`segments_per_quadrant: 64`, area -0.01 %). 8 #10 (819.35 mm2) su R = 7.36 in = 186.9 mm, una barra in sommita' e passo 45 gradi (R dedotto da d1 = 2.64 in; controllo d2 = 4.80 in contro 4.79 del PDF).
- Barra tesa estrema: d = 17.37 in.
- Input: `input_gensec/SP03.yaml`; confronto: `input_gensec/confronta.py SP03`.
