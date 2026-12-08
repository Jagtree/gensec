# Validazione GenSec — raccolta di casi di confronto

Aggiornato: 2026-12-08. Ogni caso ha la stessa struttura: **Classificazione · Fonte · Norma · Materiali · Geometria/input · Ipotesi · Risultati**.
I documenti originali sono in `fonti/` (PDF scaricati o pagine web stampate in PDF). `_raw/` contiene HTML e testi estratti, usati solo per la trascrizione (eliminabile).

> **Metodo di confronto:** vedere [GUIDA_COMPARAZIONE.md](GUIDA_COMPARAZIONE.md) (traduzione degli input in GenSec, grandezze da estrarre, tolleranze, registrazione degli esiti, esempio SP01 eseguito).
> **Input GenSec pronti:** `input_gensec/` (YAML di SP01–SP08, SF01–SF05, SF12, SF20; script `confronta.py` per tutti i confronti, compresi SF13 ed SF16). Ogni scheda validante ha la sezione "Parametri per GenSec".

## Criterio di classificazione
- **`casi/validanti/`**: il documento contiene un riferimento **indipendente dal software confrontato e tracciabile**: calcolo a mano completo, soluzione analitica o valori normativi con tolleranze; input completi. Sono i casi da usare per validare GenSec.
- **`casi/comparativi/`**: confronto **software ↔ software**, oppure output di un software commerciale contro i soli valori finali di un libro citati senza derivazione (pagine dei fornitori, input letti da screenshot). Utili come controllo incrociato, **non** come validazione. Un caso comparativo può diventare validante procurando il testo originale (es. ECP *Worked Examples*, Mosley et al.) e trascrivendo da lì input e soluzione.

## Copertura per tema (solo casi validanti)
| Tema | Casi |
|---|---|
| Pressoflessione retta (EC2) | SF02, SF03, SF04 (rif. da abachi) |
| Pressoflessione retta / domini P-M (ACI) | SP01–SP04 |
| Pressoflessione deviata / punti superficie 3D | SP05–SP08, SF05 (rif. da abaco) |
| Taglio | SF06–SF08 |
| SLE (fessure, tensioni) | SF09, SF12 |
| Precompressione, perdite, viscosità/ritiro, rilassamento | SF12, SF13, SF16–SF19 |
| Fatica | SF14 |
| Acciaio (classificazione, resistenza plastica, proprietà) | SF10, SF11, SF15, SF20, SF21 |
| Incendio (termico, legami, capacità, elementi) | SA01–SA09, SF22, SF23, DL01 |
| Soletta a flessione | SF01 |

Scoperti dalla parte validante (presenti solo come comparativi): duttilità/momento-curvatura (GS05), instabilità (GS08), frecce (GS07, SK06), sezioni a T EC2 di Mosley (SK03, SK04), sezioni generiche poligonali (AS01).

## Casi validanti (41)
| Fornitore | File | Titolo |
|---|---|---|
| `Dlubal` | [DL01_VE001026_pilastro_incendio_metodo_A](casi/validanti/Dlubal/DL01_VE001026_pilastro_incendio_metodo_A.md) | DL01 — Pilastro in c.a., verifica al fuoco con metodo semplificato A (EC2-1-2 §5.3.2) — Dlubal RFEM 6 |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA01_DIN1-3_termico](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA01_DIN1-3_termico.md) | Esempi 1–3 — Trasmissione del calore (raffreddamento, riscaldamento, sezione multistrato) — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA02_DIN4_dilatazione_termica_acciaio](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA02_DIN4_dilatazione_termica_acciaio.md) | Esempio 4 — Dilatazione termica libera di un'asta in acciaio — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA03_DIN5_legami_sigma_epsilon_temperatura](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA03_DIN5_legami_sigma_epsilon_temperatura.md) | Esempio 5 — Legami σ-ε dipendenti dalla temperatura (acciaio e calcestruzzo) — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA04_DIN6_resistenza_ultima_temperatura](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA04_DIN6_resistenza_ultima_temperatura.md) | Esempio 6 — Resistenza assiale ultima a temperatura uniforme — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA05_DIN7_sforzi_coazione_termica](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA05_DIN7_sforzi_coazione_termica.md) | Esempio 7 — Sforzi di coazione in trave incastrata (temperatura uniforme e gradiente) — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA06_DIN8_trave_debolmente_armata_R90](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA06_DIN8_trave_debolmente_armata_R90.md) | Esempio 8 — Trave debolmente armata, area di armatura per R90 — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA07_DIN9_trave_fortemente_armata_R90](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA07_DIN9_trave_fortemente_armata_R90.md) | Esempio 9 — Trave fortemente armata, area di armatura per R90 — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA08_DIN10_pilastro_presso_inflesso_R90](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA08_DIN10_pilastro_presso_inflesso_R90.md) | Esempio 10 — Pilastro in c.a. presso-inflesso in incendio — SAFIR vs DIN EN 1992-1-2 NA |
| `SAFIR_DIN_EN_1992-1-2_NA` | [SA09_DIN11_colonna_composta_R90](casi/validanti/SAFIR_DIN_EN_1992-1-2_NA/SA09_DIN11_colonna_composta_R90.md) | Esempio 11 — Colonna composta acciaio-cls (profilo parzialmente rivestito) in incendio — SAFIR vs DIN EN 1992-1-2 NA |
| `SOFiSTiK` | [SF01_DCE-EN1_soletta_flessione](casi/validanti/SOFiSTiK/SF01_DCE-EN1_soletta_flessione.md) | DCE-EN1 — Progetto soletta a flessione — SOFiSTiK AQB |
| `SOFiSTiK` | [SF02_DCE-EN2_rettangolo_flessione_doppia_armatura](casi/validanti/SOFiSTiK/SF02_DCE-EN2_rettangolo_flessione_doppia_armatura.md) | DCE-EN2 — Progetto sezione rettangolare a flessione (doppia armatura) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF03_DCE-EN3_sezione_T_flessione](casi/validanti/SOFiSTiK/SF03_DCE-EN3_sezione_T_flessione.md) | DCE-EN3 — Progetto sezione a T a flessione — SOFiSTiK AQB |
| `SOFiSTiK` | [SF04_DCE-EN4_rettangolo_pressoflessione](casi/validanti/SOFiSTiK/SF04_DCE-EN4_rettangolo_pressoflessione.md) | DCE-EN4 — Progetto sezione rettangolare a pressoflessione — SOFiSTiK AQB |
| `SOFiSTiK` | [SF05_DCE-EN5_rettangolo_pressoflessione_deviata](casi/validanti/SOFiSTiK/SF05_DCE-EN5_rettangolo_pressoflessione_deviata.md) | DCE-EN5 — Progetto sezione rettangolare a pressoflessione deviata — SOFiSTiK AQB |
| `SOFiSTiK` | [SF06_DCE-EN6_rettangolo_taglio](casi/validanti/SOFiSTiK/SF06_DCE-EN6_rettangolo_taglio.md) | DCE-EN6 — Progetto a taglio sezione rettangolare — SOFiSTiK AQB |
| `SOFiSTiK` | [SF07_DCE-EN7_sezione_T_taglio](casi/validanti/SOFiSTiK/SF07_DCE-EN7_sezione_T_taglio.md) | DCE-EN7 — Progetto a taglio sezione a T — SOFiSTiK AQB |
| `SOFiSTiK` | [SF08_DCE-EN8_rettangolo_taglio_sforzo_normale](casi/validanti/SOFiSTiK/SF08_DCE-EN8_rettangolo_taglio_sforzo_normale.md) | DCE-EN8 — Progetto a taglio con sforzo normale — SOFiSTiK AQB |
| `SOFiSTiK` | [SF09_DCE-EN12_fessurazione_trave](casi/validanti/SOFiSTiK/SF09_DCE-EN12_fessurazione_trave.md) | DCE-EN12 — Fessurazione trave rettangolare (armatura minima, limitazione σs, wk) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF10_DCE-EN13_acciaio_HEA200_flessione_taglio](casi/validanti/SOFiSTiK/SF10_DCE-EN13_acciaio_HEA200_flessione_taglio.md) | DCE-EN13 — Sezione in acciaio HEA 200 a flessione e taglio — SOFiSTiK AQB |
| `SOFiSTiK` | [SF11_DCE-EN14_classificazione_UB457](casi/validanti/SOFiSTiK/SF11_DCE-EN14_classificazione_UB457.md) | DCE-EN14 — Classificazione sezione UB 457×152×74 — SOFiSTiK AQB |
| `SOFiSTiK` | [SF12_DCE-EN17_tensioni_cap_rettangolare](casi/validanti/SOFiSTiK/SF12_DCE-EN17_tensioni_cap_rettangolare.md) | DCE-EN17 — Tensioni in sezione rettangolare precompressa (post-tesa) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF13_DCE-EN18_viscosita_ritiro_cap](casi/validanti/SOFiSTiK/SF13_DCE-EN18_viscosita_ritiro_cap.md) | DCE-EN18 — Viscosità e ritiro, sezione precompressa (EC2 All. B) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF14_DCE-EN19_fatica_cassone](casi/validanti/SOFiSTiK/SF14_DCE-EN19_fatica_cassone.md) | DCE-EN19 — Fatica sezione in c.a. (cassone) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF15_DCE-EN20_acciaio_HEM500_NMV](casi/validanti/SOFiSTiK/SF15_DCE-EN20_acciaio_HEM500_NMV.md) | DCE-EN20 — Sezione in acciaio HEM 500 a N + My + Vz — SOFiSTiK AQB |
| `SOFiSTiK` | [SF16_DCE-EN22_rilassamento_EN](casi/validanti/SOFiSTiK/SF16_DCE-EN22_rilassamento_EN.md) | DCE-EN22 — Rilassamento acciaio da precompressione (EN 1992-1-1) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF17_DCE-EN23_rilassamento_DIN](casi/validanti/SOFiSTiK/SF17_DCE-EN23_rilassamento_DIN.md) | DCE-EN23 — Rilassamento acciaio da precompressione (DIN EN 1992-1-1) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF18_DCE-MC1_viscosita_ritiro_MC2010](casi/validanti/SOFiSTiK/SF18_DCE-MC1_viscosita_ritiro_MC2010.md) | DCE-MC1 — Viscosità e ritiro con fib Model Code 2010 — SOFiSTiK AQB |
| `SOFiSTiK` | [SF19_DCE-MC2_viscosita_ritiro_MC1990](casi/validanti/SOFiSTiK/SF19_DCE-MC2_viscosita_ritiro_MC1990.md) | DCE-MC2 — Viscosità e ritiro con CEB-FIP Model Code 1990 — SOFiSTiK AQB |
| `SOFiSTiK` | [SF20_BE5_tensioni_elastiche_sezione_T](casi/validanti/SOFiSTiK/SF20_BE5_tensioni_elastiche_sezione_T.md) | BE5 — Tensioni elastiche in trave a T — SOFiSTiK AQB |
| `SOFiSTiK` | [SF21_BE9_proprieta_sezioni](casi/validanti/SOFiSTiK/SF21_BE9_proprieta_sezioni.md) | BE9 — Proprietà geometriche di sezioni (I, IT) — SOFiSTiK AQB |
| `SOFiSTiK` | [SF22_BE33_legami_incendio_EC](casi/validanti/SOFiSTiK/SF22_BE33_legami_incendio_EC.md) | BE33 — Legami σ-ε in incendio per acciaio e calcestruzzo — SOFiSTiK AQB |
| `SOFiSTiK` | [SF23_BE34_resistenza_ultima_incendio](casi/validanti/SOFiSTiK/SF23_BE34_resistenza_ultima_incendio.md) | BE34 — Resistenza assiale ultima in incendio (acciaio e calcestruzzo) — SOFiSTiK AQB |
| `StructurePoint` | [SP01_PM_pilastro_quadrato_tied](casi/validanti/StructurePoint/SP01_PM_pilastro_quadrato_tied.md) | SP01 — Diagramma P-M pilastro quadrato staffato (Wight Ex. 11-1) — StructurePoint spColumn |
| `StructurePoint` | [SP02_PM_pilastro_quadrato_HSRB_fy80](casi/validanti/StructurePoint/SP02_PM_pilastro_quadrato_HSRB_fy80.md) | SP02 — Diagramma P-M pilastro staffato con barre ad alta resistenza (fy = 80 ksi) — StructurePoint spColumn |
| `StructurePoint` | [SP03_PM_pilastro_circolare_spirale](casi/validanti/StructurePoint/SP03_PM_pilastro_circolare_spirale.md) | SP03 — Diagramma P-M pilastro circolare con spirale — StructurePoint spColumn |
| `StructurePoint` | [SP04_PM_setto_barbell_asimmetrico](casi/validanti/StructurePoint/SP04_PM_setto_barbell_asimmetrico.md) | SP04 — Diagramma P-M setto "barbell" con elementi di bordo asimmetrici — StructurePoint spColumn |
| `StructurePoint` | [SP05_biassiale_rettangolare_Pincheira](casi/validanti/StructurePoint/SP05_biassiale_rettangolare_Pincheira.md) | SP05 — Punto della superficie P-Mx-My, pilastro rettangolare (Pincheira Ex. 10.20.1) — StructurePoint spColumn |
| `StructurePoint` | [SP06_biassiale_quadrato_Wight](casi/validanti/StructurePoint/SP06_biassiale_quadrato_Wight.md) | SP06 — Punto della superficie P-Mx-My, pilastro quadrato (Wight Ex. 11-5) — StructurePoint spColumn |
| `StructurePoint` | [SP07_biassiale_circolare_spirale](casi/validanti/StructurePoint/SP07_biassiale_circolare_spirale.md) | SP07 — Punto della superficie P-Mx-My, pilastro circolare con spirale — StructurePoint spColumn |
| `StructurePoint` | [SP08_biassiale_parete_C](casi/validanti/StructurePoint/SP08_biassiale_parete_C.md) | SP08 — Punto della superficie P-Mx-My, nucleo a C — StructurePoint spColumn |

## Casi comparativi (21)
| Fornitore | File | Titolo |
|---|---|---|
| `Gaddi_AS` | [AS01_pilastro_ottagonale_101x101_NMxMy](casi/comparativi/Gaddi_AS/AS01_pilastro_ottagonale_101x101_NMxMy.md) | AS01 — Pilastro ottagonale 101×101 (COGEFA Scalo Vallino), dominio N-Mx-My — Gaddi AS 12.20 |
| `GeoStru` | [GS01_flessione_retta_ECP_6.1](casi/comparativi/GeoStru/GS01_flessione_retta_ECP_6.1.md) | GS01 — Verifica a flessione retta (ECP Example 6.1) — GeoStru RC-SEC |
| `GeoStru` | [GS02_progetto_flessione_retta_Beeby_5.3](casi/comparativi/GeoStru/GS02_progetto_flessione_retta_Beeby_5.3.md) | GS02 — Progetto armatura a pressoflessione retta + taglio (Beeby & Narayanan Ex. 5.3) — GeoStru RC-SEC |
| `GeoStru` | [GS03_progetto_taglio_Ghali_6.4](casi/comparativi/GeoStru/GS03_progetto_taglio_Ghali_6.4.md) | GS03 — Progetto staffe a taglio (Ghali & Favre Ex. 6.4) — GeoStru RC-SEC |
| `GeoStru` | [GS04_verifica_flessione_deviata_Beeby_5.4](casi/comparativi/GeoStru/GS04_verifica_flessione_deviata_Beeby_5.4.md) | GS04 — Verifica a pressoflessione deviata + taglio biassiale (Beeby & Narayanan Ex. 5.4) — GeoStru RC-SEC |
| `GeoStru` | [GS05_duttilita_EC8_pilastro_35x35](casi/comparativi/GeoStru/GS05_duttilita_EC8_pilastro_35x35.md) | GS05 — Resistenza e duttilità di curvatura pilastro DCM (EC8) — GeoStru RC-SEC |
| `GeoStru` | [GS06_fessurazione_ECP_7.3](casi/comparativi/GeoStru/GS06_fessurazione_ECP_7.3.md) | GS06 — Ampiezza fessure SLE (ECP Example 7.3) — GeoStru RC-SEC |
| `GeoStru` | [GS07_freccia_trave_ECP_7.6](casi/comparativi/GeoStru/GS07_freccia_trave_ECP_7.6.md) | GS07 — Freccia trave appoggiata (ECP Example 7.6) — GeoStru RC-SEC |
| `GeoStru` | [GS08_instabilita_colonna_mensola](casi/comparativi/GeoStru/GS08_instabilita_colonna_mensola.md) | GS08 — Instabilità colonna a mensola, curvatura nominale (AICAP) — GeoStru RC-SEC |
| `SkyCiv` | [SK01_EC2_Mosley_4.2_rettangolare_semplice](casi/comparativi/SkyCiv/SK01_EC2_Mosley_4.2_rettangolare_semplice.md) | EC2 Mosley Ex. 4.2 — Sezione rettangolare a semplice armatura — SkyCiv RC Design |
| `SkyCiv` | [SK02_EC2_Mosley_4.4_doppia_armatura](casi/comparativi/SkyCiv/SK02_EC2_Mosley_4.4_doppia_armatura.md) | EC2 Mosley Ex. 4.4 — Sezione rettangolare a doppia armatura — SkyCiv RC Design |
| `SkyCiv` | [SK03_EC2_Mosley_4.5_sezione_T_blocco_in_ala](casi/comparativi/SkyCiv/SK03_EC2_Mosley_4.5_sezione_T_blocco_in_ala.md) | EC2 Mosley Ex. 4.5 — Sezione a T, stress block nella flangia — SkyCiv RC Design |
| `SkyCiv` | [SK04_EC2_Mosley_4.7_sezione_T_blocco_in_anima](casi/comparativi/SkyCiv/SK04_EC2_Mosley_4.7_sezione_T_blocco_in_anima.md) | EC2 Mosley Ex. 4.7 — Sezione a T, stress block nell'anima — SkyCiv RC Design |
| `SkyCiv` | [SK05_EC2_Mosley_4.10_dominio_MN_asimmetrico](casi/comparativi/SkyCiv/SK05_EC2_Mosley_4.10_dominio_MN_asimmetrico.md) | EC2 Mosley Ex. 4.10 — Dominio M-N per sezione con armatura asimmetrica — SkyCiv RC Design |
| `SkyCiv` | [SK06_EC2_Mosley_6.2_6.4_freccia_fessure](casi/comparativi/SkyCiv/SK06_EC2_Mosley_6.2_6.4_freccia_fessure.md) | EC2 Mosley Ex. 6.2 / 6.4 — Freccia a lungo termine e ampiezza fessure — SkyCiv RC Design |
| `SkyCiv` | [SK07_ACI_2.3_rettangolare_semplice](casi/comparativi/SkyCiv/SK07_ACI_2.3_rettangolare_semplice.md) | ACI Book 1 Ex. 2.3 — Trave rettangolare a semplice armatura — SkyCiv RC Design |
| `SkyCiv` | [SK08_ACI_3.1_trave_T](casi/comparativi/SkyCiv/SK08_ACI_3.1_trave_T.md) | ACI Book 1 Ex. 3.1 — Trave a T — SkyCiv RC Design |
| `SkyCiv` | [SK09_ACI_3.6_doppia_armatura](casi/comparativi/SkyCiv/SK09_ACI_3.6_doppia_armatura.md) | ACI Book 1 Ex. 3.6 — Trave a doppia armatura — SkyCiv RC Design |
| `SkyCiv` | [SK10_ACI_11.1_dominio_PM_pilastro](casi/comparativi/SkyCiv/SK10_ACI_11.1_dominio_PM_pilastro.md) | ACI Book 3 Ex. 11.1 — Diagramma P-M pilastro con grande eccentricità — SkyCiv RC Design |
| `SkyCiv` | [SK11_ACI_taglio_freccia_snellezza](casi/comparativi/SkyCiv/SK11_ACI_taglio_freccia_snellezza.md) | ACI Book 1 Ex. 4.1, 4.2, 7.2 e Book 2 Ex. 7.20 — Taglio, freccia, snellezza — SkyCiv RC Design |
| `StructurePoint` | [SP09_biassiale_metodi_approssimati_PCA](casi/comparativi/StructurePoint/SP09_biassiale_metodi_approssimati_PCA.md) | SP09 — Metodi approssimati biassiali (Bresler, PCA load contour) vs soluzione esatta — StructurePoint spColumn |

## Fonti scaricate
Stessa suddivisione di `casi/`: `fonti/validanti/` e `fonti/comparativi/`.

| Cartella | File |
|---|---|
| `fonti/validanti/02_StructurePoint_spColumn` | 8 |
| `fonti/validanti/03_SOFiSTiK_verification` | 23 |
| `fonti/validanti/05_SAFIR` | 2 |
| `fonti/validanti/10_Dlubal` | 2 |
| `fonti/comparativi/01_GeoStru_RC-SEC` | 68 |
| `fonti/comparativi/02_StructurePoint_spColumn` | 1 |
| `fonti/comparativi/04_Gaddi_AS` | 3 |
| `fonti/comparativi/06_SkyCiv` | 17 |

Validanti: StructurePoint spColumn (8 PDF ACI 318-19), SOFiSTiK Verification Manual 2026 (23 benchmark), SAFIR (articolo SiF 2018 + rapporto ULiège sui casi DIN EN 1992-1-2 NA), Dlubal (2 verification example stampati).
Comparativi: GeoStru RC-SEC (9 pagine stampate + manuale IT + immagini), StructurePoint SP09 (metodi approssimati), Gaddi AS/ATS (manuali + `Dati_AS.docx`), SkyCiv (3 pagine stampate + 14 report).

## Note e limiti
- GS09 (pila cava GeoStru, comparativo) è solo descrittivo: nessun valore numerico di confronto, non trascritto.
- SP08 (parete a C): geometria ricostruita dalla Fig. 1 e dalla Tabella 1 del PDF e verificata sull'area compressa (vedi scheda).
- SP07: il PDF scambia i bracci x e y delle barre nella Tabella 1 (vedi scheda).
- SK05 (Mosley 4.10) e SK10 (curva P-M): confronto solo grafico nel report.
- Dlubal VE 001013 (metodo generale pilastro snello): la pagina stampata non contiene il testo dell'esempio (contenuto caricato via JS) → da riscaricare a mano.
- Mosley Ex. 4.2 (SK01) conferma i dati di input "ricordati" in `tests/review/suite/test_O01_published_benchmarks.py` (b = 300, d = 520, 3 Ø25 = 1472.6 mm², h = 570).

## Fonti individuate ma non scaricabili automaticamente
- ECP *Eurocode 2 Worked Examples* (2008): nessun link ufficiale; JRC (eurocodes.jrc.ec.europa.eu) rifiuta il download automatico.
- JRC EUR 26566 *Eurocode 2 Background & Applications – worked examples*: https://publications.jrc.ec.europa.eu/repository/handle/JRC89037 (bloccato da WAF).
- Oasys AdSec Theory Manual: https://oasys-software.com/help/adsec/10.0/AdSec%20Theory%20Manual.pdf (ritorna HTML).
- InfoGraph *Validierung Brandschutz* (stessi casi DIN): http://download.infograph.de/de/validierung_brand.pdf (ritorna HTML).
- FRILO *Analyses on Reinforced Concrete Cross Sections*: link nel rapporto SAFIR, non più valido.
- CSI ETABS *Software Verification* (EN 2-2004 Example 002 P-M interaction): solo copie su Scribd.
- Response-2000 (Bentz, tesi 2000 / manuale): solo copie di terze parti.
- IDEA StatiCa RCS: nessun "verification book" pubblico trovato.
