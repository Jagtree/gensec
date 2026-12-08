# EC2 Mosley Ex. 4.4 — Sezione rettangolare a doppia armatura — SkyCiv RC Design

**Classificazione:** comparativo — pagina del fornitore: output SkyCiv contro i soli valori finali di libri di testo (Mosley et al., testi ACI), senza derivazione; input letti dai report grafici.

Fonte: `fonti/comparativi/06_SkyCiv/report_EC2/Example.4.4.pdf` (report SkyCiv) e pagina riassuntiva `fonti/comparativi/06_SkyCiv/skyciv_eurocode-2.pdf`.
Riferimento: Mosley, Bungey, Hulse, *Reinforced Concrete Design to Eurocode 2*, 6th ed. Ex. 4.4

## Norma
EN 1992-1-1 (il report indica ENV 1992-1-1:1991 come intestazione): γc = 1.50, γs = 1.15, αcc = 0.85, stress block λ = 0.80, η = 1.00, εcu = 0.0035; Es = 200 GPa.

## Materiali
fck = 25 MPa (fcd = 14.17 MPa); fyk = 500 MPa (fyd = 434.78 MPa)

## Geometria / input
b × h = 280 × 560 mm; As = 2 × 1205.58 mm² (Ø39.179 fittizio, tot. 2411.2 mm²) a d = 510 mm; A's = 2 Ø20 (628.3 mm²) a d' = 50 mm

## Ipotesi
—

## Risultati
| Grandezza | Manuale | SkyCiv |
|---|---|---|
| M_Rd (kNm) | 443 | 445.24 |
