# EC2 Mosley Ex. 4.7 — Sezione a T, stress block nell'anima — SkyCiv RC Design

**Classificazione:** comparativo — pagina del fornitore: output SkyCiv contro i soli valori finali di libri di testo (Mosley et al., testi ACI), senza derivazione; input letti dai report grafici.

Fonte: `fonti/comparativi/06_SkyCiv/report_EC2/Example_4.7.pdf` (report SkyCiv) e pagina riassuntiva `fonti/comparativi/06_SkyCiv/skyciv_eurocode-2.pdf`.
Riferimento: Mosley, Bungey, Hulse, *Reinforced Concrete Design to Eurocode 2*, 6th ed. Ex. 4.7

## Norma
EN 1992-1-1 (il report indica ENV 1992-1-1:1991 come intestazione): γc = 1.50, γs = 1.15, αcc = 0.85, stress block λ = 0.80, η = 1.00, εcu = 0.0035; Es = 200 GPa.

## Materiali
fck = 25 MPa (fcd = 14.17 MPa); fyk = 500 MPa (fyd = 434.78 MPa)

## Geometria / input
T: h = 600 mm, bf = 450 mm, hf = 150 mm, bw = 300 mm; As = 4 × 648.28 mm² (Ø28.73 fittizio, tot. 2593.1 mm²) a d = 550 mm

## Ipotesi
—

## Risultati
| Grandezza | Manuale | SkyCiv RC Design | SkyCiv GSD |
|---|---|---|---|
| M_Rd (kNm) | 519 | 519.24 | 519.0 |
