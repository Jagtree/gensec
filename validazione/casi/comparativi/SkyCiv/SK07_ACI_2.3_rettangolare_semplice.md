# ACI Book 1 Ex. 2.3 — Trave rettangolare a semplice armatura — SkyCiv RC Design

**Classificazione:** comparativo — pagina del fornitore: output SkyCiv contro i soli valori finali di libri di testo (Mosley et al., testi ACI), senza derivazione; input letti dai report grafici.

Fonte: `fonti/comparativi/06_SkyCiv/report_ACI/Book_1._Example_2.3.pdf` (report SkyCiv) e pagina riassuntiva `fonti/comparativi/06_SkyCiv/skyciv_aci-318.pdf`.
Riferimento: Libro di testo ACI "Book 1" Ex. 2.3 (titolo nel report SkyCiv)

## Norma
ACI 318-14: stress block 0.85 f'c, β1 (0.85 per f'c ≤ 4000 psi), εcu = 0.003, Es = 29 000 ksi, φ = 0.90 per sezioni tension-controlled. Unità: 1 in = 25.4 mm, 1 kip-ft = 1.356 kNm.

## Materiali
f'c = 4000 psi; fy = 60 000 psi

## Geometria / input
b × h = 12 × 20 in; As = 4 #8 (4 × 0.79 = 3.16 in²) a d = 17.5 in; Mu = 214 kip-ft

## Ipotesi
—

## Risultati
| Grandezza | Manuale | SkyCiv |
|---|---|---|
| φMn (kip-ft) | 215 | 215.81 |
