# DCE-EN18 — Viscosità e ritiro, sezione precompressa (EC2 All. B) — SOFiSTiK AQB

**Classificazione:** validante — riferimento indipendente: soluzione di riferimento derivata nel documento (formule di norma, abachi o soluzione analitica).

Fonte: `fonti/validanti/03_SOFiSTiK_verification/dce-en18.pdf` (https://docs.sofistik.com/2026/en/verification/_static/verification/pdf/dce-en18.pdf), SOFiSTiK Verification Manual 2026.

## Norma
DIN EN 1992-1-1:2004 + NA tedesco (2010): γc = 1.5, γs = 1.15, αcc = 0.85; parabola-rettangolo; acciaio con ramo superiore orizzontale. Allegato B.

## Materiali
C35/45; Y1770

## Geometria / input
Come SF12: 1000 × 1000 mm, Ap = 28.5 cm², Mg = 1250 kNm, Np = −3653.0 kN; t0 = 28 d, ts = 0 d, t = 10⁶ d, RH = 80 %

## Ipotesi
Perdite per c+s con formula EC2 eq. (5.46).

## Risultati
| Grandezza | AQB | CSM+AQB | Rif. |
|---|---|---|---|
| εcs | −18.85·10⁻⁵ | — | −18.85·10⁻⁵ |
| ε | −31.58·10⁻⁵ | — | −31.58·10⁻⁵ |
| φ0 | 1.463 | 1.463 | 1.463 |
| φ(t,t0) | 1.393 | 1.393 | 1.393 |
| Δσp,c+s (MPa) | −66.62 | −67.30 | −68.45 |
| ΔPc+s (kN) | 189.9 | 191.8 | 195.11 |

## Parametri per GenSec

- Confronto a livello di materiale (non serve uno YAML): `EC2RheologicalModel(fck=35, cement_class='N', RH=80, A_c=1e6, u=4000)` (h0 = 500 mm), t0 = 28 d, ts = 0 d, t = 10^6 d.
- Grandezze: phi(t, t0) = 1.393 (`phi_ec2`) ed eps_cs = 18.85e-5 in modulo (`eps_cd` + `eps_ca`). Cemento classe N (PDF: alpha_ds1 = 4, alpha_ds2 = 0.12).
- Delta sigma_p,c+s (eq. 5.46 con sigma_c,QP = -4.82 MPa, z_cp = 0.3901 m) non e' una funzione di GenSec: il confronto a livello di sezione richiederebbe la storia di carico (`construction_history`, metodo diverso da 5.46) ed e' rimandato.
- Input: nessuno YAML; confronto: `input_gensec/confronta.py SF13`.
