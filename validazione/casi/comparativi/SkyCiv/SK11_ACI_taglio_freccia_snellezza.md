# ACI Book 1 Ex. 4.1, 4.2, 7.2 e Book 2 Ex. 7.20 — Taglio, freccia, snellezza — SkyCiv RC Design

**Classificazione:** comparativo — pagina del fornitore: output SkyCiv contro i soli valori finali di libri di testo (Mosley et al., testi ACI), senza derivazione; input letti dai report grafici.

Fonte: `fonti/comparativi/06_SkyCiv/report_ACI/` (report SkyCiv) e pagina riassuntiva `fonti/comparativi/06_SkyCiv/skyciv_aci-318.pdf`.
Riferimento: "Book 1" Ex. 4.1, 4.2, 7.2; "Book 2" Ex. 7.20

## Norma
ACI 318-14: stress block 0.85 f'c, β1 (0.85 per f'c ≤ 4000 psi), εcu = 0.003, Es = 29 000 ksi, φ = 0.90 per sezioni tension-controlled. Unità: 1 in = 25.4 mm, 1 kip-ft = 1.356 kNm.

## Materiali
Vedi singoli report

## Geometria / input
Vedi singoli report (`Book_1._Example_4.1.pdf`, `4.2`, `7.2`, `Book_2._Example_7.20.pdf`).

## Ipotesi
Casi fuori dal nucleo sezionale di GenSec; riportati per completezza.

## Risultati
| Caso | Grandezza | Manuale | SkyCiv |
|---|---|---|---|
| 4.1 taglio senza staffe | Vu (lb) | 8750 | 8751.6 |
| 4.2 taglio con staffe | Vu (kip) | 83.6 | 86.17 |
| 7.2 freccia | ΔLL / ΔLL+ΔLT (in) | 0.35 / 1.63 | 0.35 / 1.63 |
| 7.20 snellezza | momenti amplificati | vedi report | vedi report |
