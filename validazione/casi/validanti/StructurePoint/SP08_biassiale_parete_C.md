# SP08 — Punto della superficie P-Mx-My, nucleo a C — StructurePoint spColumn

**Classificazione:** validante — riferimento indipendente: calcolo a mano completo nel documento (equilibrio + congruenza ACI 318) e, dove presente, valore del libro di testo. Nota: dimensioni della parete solo nella figura del PDF.

Fonte: `fonti/validanti/02_StructurePoint_spColumn/Biaxial-Bending-Interaction-Diagrams-for-C-Shaped-Concrete-Core-Wall-Design-ACI-318-19.pdf`.
Riferimento: PCA, *Simplified Design of Reinforced Concrete Buildings*, 4th ed. 2011.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa.

## Materiali
f'c = 4000 psi; fy = 60 000 psi

## Geometria / input
- Parete a C con 36 barre numerate (Fig. 2 del PDF; dimensioni e diametri nel PDF/riferimento PCA — non riportati qui perché presenti solo in figura)
- Asse neutro imposto: c = 36.12 in, α = 120°; distanze barre dal lembo compresso: d1 = 201.56 … d29 = 5.40 in (Fig. 2)

## Risultati (fattorizzati)
| Parametro | Mano | spColumn |
|---|---|---|
| c (in) | 36.12 | 36.12 |
| α | 120° | 120° |
| d1 (in) | 201.56 | 201.56 |
| εs1 | 0.01374 | 0.01374 |
| φPn (kip) | 1614.65 | 1615.00 |
| φMnx (kip-ft) | 19 025.34 | 19 027.49 |
| φMny (kip-ft) | 2 665.45 | 2 666.05 |

Il PDF riporta anche la curva Mx-My a φPn = 1615 kip e la curva P-M a 8°.

## Parametri per GenSec

- Norma nel modello: `code: custom`; ACI 318-19 nominale. Stress block di Whitney come legame tabulato (GUIDA 3.4) con `compression_pivot: none`, 0.85 f'c e beta1 da Tab. 22.2.2.4.3. Acciaio elastico-perfettamente plastico, gamma_s = 1.0, Es = 29 000 ksi = 199 948 MPa, `eps_su: 0.2` (i punti si calcolano sul piano, non dall'inviluppo). Barre `embedded: true`: il PDF sottrae 0.85 f'c per le barre nella zona compressa.
- Riferimento nominale = valore fattorizzato / phi (GUIDA 4.5). Il troncamento 0.80/0.85 Po non si confronta.
- f'c = 4000 psi, beta1 = 0.85; fy = 60 ksi. phi = 0.90 (eps_t = 0.01374).
- Geometria da Fig. 1: parete a C 96 x 248 in, spessore 8 in, anima a destra, ali verso sinistra.
- 36 #5 (200 mm2) a meta' spessore (Tabella 1): 8 per ala a y = 4 e 244 in, x = 4 + k 88/7 in; 20 nell'anima a x = 92 in, y = 4 + k 240/21 in (k = 1..20).
- Piano: c = 36.12 in, n = (cos 30, sin 30) verso l'angolo in alto a destra. Controlli eseguiti sulla geometria: area compressa del blocco 636.9 in2 (PDF 637.12), d29 = 5.40 e d1 = 201.6 in (PDF 5.40 e 201.56). La geometria e' simmetrica rispetto all'asse x, quindi si confrontano |Mnx| e |Mny|.
- Riferimento nominale: Pn = 1794.06 kip, Mnx = 21 139.26, Mny = 2 961.61 kip-ft.
- Input: `input_gensec/SP08.yaml`; confronto: `input_gensec/confronta.py SP08`.
