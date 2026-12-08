# ACI Book 3 Ex. 11.1 — Diagramma P-M pilastro con grande eccentricità — SkyCiv RC Design

**Classificazione:** comparativo — pagina del fornitore: output SkyCiv contro i soli valori finali di libri di testo (Mosley et al., testi ACI), senza derivazione; input letti dai report grafici.

Fonte: `fonti/comparativi/06_SkyCiv/report_ACI/Book_3._Example_11.1.pdf` (report SkyCiv) e pagina riassuntiva `fonti/comparativi/06_SkyCiv/skyciv_aci-318.pdf`.
Riferimento: "Book 3" Ex. 11.1 (stessa sezione di Wight Ex. 11-1 → vedi StructurePoint SP01)

## Norma
ACI 318-14: stress block 0.85 f'c, β1 (0.85 per f'c ≤ 4000 psi), εcu = 0.003, Es = 29 000 ksi, φ = 0.90 per sezioni tension-controlled. Unità: 1 in = 25.4 mm, 1 kip-ft = 1.356 kNm.

## Materiali
f'c = 5000 psi; fy = 60 000 psi

## Geometria / input
16 × 16 in, Ast = 8.00 in² (8 #9); Pu = 100 kip, Mu = 10 kip-ft

## Ipotesi
—

## Risultati
φPn,max = 0.65·0.80·[0.85·5000·(256 − 8) + 60 000·8]·0.001 = 797.68 kip (= SP01 "compressione ammessa" 797.7). Curva Pn-Mn / φPn-φMn solo grafica nel report.
