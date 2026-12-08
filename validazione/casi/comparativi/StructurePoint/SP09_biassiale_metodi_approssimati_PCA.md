# SP09 — Metodi approssimati biassiali (Bresler, PCA load contour) vs soluzione esatta — StructurePoint spColumn

**Classificazione:** comparativo — confronto tra metodi approssimati (Bresler, PCA) e il contorno esatto calcolato da spColumn: il riferimento del contorno Mx-My è un software.

Fonte: `fonti/comparativi/02_StructurePoint_spColumn/Manual-Design-Procedure-for-Columns-and-Walls-with-Biaxial-Bending-ACI-318-11-14-19.pdf`.
Riferimento: PCA *Notes on ACI 318-11*, Ex. 7.8.

## Norma
ACI 318-19: stress block rettangolare (0.85 f'c, β1), εcu = 0.003, acciaio elasto-plastico Es = 29 000 ksi, φ da Tab. 21.2.2 (0.65 tied / 0.75 spiral → 0.90 tension-controlled), Pn,max = 0.80 Po (tied) / 0.85 Po (spiral). Area di cls occupata dalle barre compresse dedotta (0.85 f'c sottratto).
Unità: 1 in = 25.4 mm; 1 kip = 4.448 kN; 1 kip-ft = 1.356 kNm; 1 ksi = 6.895 MPa. (ACI 318-11/14/19)

## Materiali
f'c = 5000 psi; fy = 60 000 psi

## Geometria / input
- Sezione quadrata 24 × 24 in (610 mm); copriferro 2.0 in; 4 #11 (1.56 in²) agli spigoli
- Sollecitazioni: Pu = 1200 kip, Mux = 300 kip-ft, Muy = 125 kip-ft
- β (PCA) = 0.65, φ = 0.65 → Pn,req = 1846 kip, Mnx,req = 461.5, Mny,req = 192.3 kip-ft
- Momento uniassiale equivalente (PCA eq. 20): Mnox,req = 565.1 kip-ft

## Risultati
- Uniassiale esatto: a Pn = 1846 kip, Mnox = 682.8 kip-ft > 565.1 → adeguata
- Bresler reciprocal load, Bresler load contour (α = 1.0) e PCA load contour: verifiche nel PDF §1–3
- Contorno Mnx-Mny esatto spColumn a Pn = 1846 kip (φ = 1): ottimo accordo con PCA, Bresler (α = 1) conservativo (Fig. 24)
