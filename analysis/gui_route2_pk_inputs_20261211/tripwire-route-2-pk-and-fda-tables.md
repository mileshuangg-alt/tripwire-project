Tripwire route 2 | PK input and FDA reference tables | 2026-12-11

15/15 rows have documented total parent-drug plasma Cmax at the stated oral dose (some from a first dose or brief dosing, not steady state); 12/15 derived cells are point calculations (two need explicit proxy approval) and 3/15 are ranges. Freeze the values and context as recorded; do not turn ranges into scalar inputs or treat day-1 PK as steady state. “Representative labeled adult regimen” is what the sources support, not a claim about prescribing frequency: doses vary by indication and formulation. Ranges are source ranges, not confidence intervals unless stated. Parent drug only; metabolites excluded. All concentrations below are µg/mL (mg/L equivalent); ng/mL reported by sources is divided by 1000. No total concentrations were dose-scaled or read off curves. `fu` is a dimensionless fraction, directly reported or calculated as `1 - fraction bound`; the unbound column is always `total × fu` with no independent free-peak measurement claimed. Products of source values are shown with arithmetic precision for audit, not as a biological precision claim. For a score expecting µM, convert separately as `µg/mL × 1000 / parent molecular weight (g/mol)`, not salt molecular weight.

### PK input table

US = FDA labeling (including DailyMed); REG = other official regulatory labeling; LIT = primary literature unless stated. Source IDs apply to individual cells.

| Drug | Representative labeled oral regimen | Total plasma Cmax (µg/mL) and study condition | fu (source binding) | Derived unbound Cmax (µg/mL) |
|---|---|---:|---:|---:|
| Rifampin | 600 mg once daily (adult TB label: 10 mg/kg, max 600 mg) [RIF-US] | 5.3 geometric mean, week 6, with isoniazid/pyrazinamide/ethambutol, n=23 [RIF-LIT] | ~0.20 (~80% bound) [RIF-US] | ~1.06 |
| Ritonavir | 100 mg twice daily with food as a PK booster (e.g. with darunavir) [RTV-REG]; parent PK from ritonavir given alone at same dose | 0.89 geometric mean after repeat fed dosing [RTV-REG] | ~0.01–0.02 (98–99% bound) [RTV-US; see note] | ~0.0089–0.0178 |
| Verapamil | 240 mg SR once daily with food, hypertension titration dose [VER-US] | 0.079, single fed dose [VER-US] | ~0.10 (~90% plasma bound) [VER-US] | ~0.0079 |
| Paroxetine | 20 mg IR once daily [PAR-US, PAR-REG] | 0.041 mean, steady state after 15 days in healthy young adults [PAR-REG] | ~0.05 (~95% plasma bound at therapeutic concentrations) [PAR-REG] | ~0.00205 |
| Itraconazole | 200 mg standard capsules once daily with full meal [ITR-US] | 1.1, steady state [ITR-US] | 0.002 directly listed (99.8% bound) [ITR-US] | 0.0022 |
| Fluoxetine | 20 mg IR tablet once daily (Sarafem, continuous PMDD regimen) [FLX-US] | 0.0132 mean, single dose, n=23 [FLX-US] | ~0.055 (94.5% bound in vitro at 0.200–1.000 µg/mL) [FLX-US; see note] | ~0.000726 (standard-binding proxy; direct low-concentration fu not verified) |
| Carbamazepine | 400 mg controlled release every 12 h, adult epilepsy maintenance (800 mg/day) [CBZ-US, CBZ-REG] | 7.913 arithmetic mean, fasting multiple-dose Tegretol CR reference arm, 0–12 h dosing interval [CBZ-REG] | 0.24 (76% plasma bound) [CBZ-US] | 1.89912 |
| Phenytoin | 300 mg/day as three 100 mg ER phenytoin sodium capsules taken together, after stabilization on 300 mg/day [PHT-US] | 15.8 mean, steady state, reference three-capsule arm [PHT-LIT] | ~0.10 (usually 90% bound in adults) [PHT-REG] | ~1.58 |
| Fluvoxamine | 100 mg/day IR, low end of labeled adult OCD trial treatment range; label advises split doses only above 100 mg/day [FLV-US] | 0.088 mean, steady state at 100 mg/day for 10 days; §12.3 does not state study frequency [FLV-US] | ~0.20 (~80% plasma bound over 0.020–2.000 µg/mL) [FLV-US] | ~0.0176 |
| Clarithromycin | 250 mg IR every 12 h, labeled for several common adult indications [CLR-DOSE] | ~1–2, steady state at 250 mg q12h [CLR-US] | ~0.287 (mean 71.3% plasma bound in healthy volunteers after single 250 mg dose, n=6) [CLR-LIT] | ~0.287–0.574 |
| Mirabegron | 25 mg ER once daily, labeled adult OAB starting dose [MIR-US] | 0.00988 mean, single fasting OCAS dose, healthy Japanese men, n=12 [MIR-LIT, Table 2]; contextual alternate: 0.00751 in Western males, n=17, Table 4, not used | ~0.29 (~71% human plasma bound) [MIR-US] | ~0.0028652 |
| Erythromycin | 250 mg erythromycin-base equivalent as stearate IR film-coated tablet every 6 h [ERY-US] | 0.371 arithmetic mean, single dose as half of 500 mg stearate tablet, healthy adults n=8 [ERY-LIT] | 0.355 (64.5% bound by equilibrium dialysis in human plasma at ~0.5 µg/mL, parent base) [ERY-BIND] | 0.131705 |
| Fluconazole | 150 mg once (vaginal candidiasis) [FCZ-US] | 2.70 mean, single dose [FCZ-US, Table 1] | 0.88–0.89 (11–12% plasma bound) [FCZ-US] | 2.376–2.403 |
| Pregabalin | 75 mg IR capsule twice daily, labeled start for postherpetic neuralgia/fibromyalgia/SCI-associated neuropathic pain [PGB-US] | 2.18 mean, single 75 mg capsule dose, healthy volunteers n=3, Table III [PGB-LIT] | 1.00 (label says does not bind plasma proteins) [PGB-BIND] | 2.18 |
| Levetiracetam | 500 mg IR twice daily (adult starting regimen) [LEV-US] | 19.7, fasting two 500 mg IR doses 12 h apart, bioequivalence study; not steady state [LEV-PK] | 0.966 (measured mean free fraction in a serum sample study, n=10 [LEV-BIND]; labels only give plasma binding <10%) | 19.0302 (uses literature serum-derived fu) |

Source map, verbatim URLs:
- RIF-US, FDA Rifadin Clinical Pharmacology and Dosage. Its reported 7 µg/mL average after one 600 mg capsule dose is **serum**, not used in plasma column: https://www.accessdata.fda.gov/drugsatfda_docs/label/2025/050420s094lbl050627s039lbl.pdf
- RIF-LIT, randomized HIGHRIF study, Table 2, 600 mg daily group (fixed-dose combination, standardized meal): https://journals.asm.org/doi/10.1128/aac.01054-17
- RTV-REG, EMA Norvir §4.2 and §5.2 tablet section, repeat-dose table: https://www.ema.europa.eu/en/documents/product-information/norvir-epar-product-information_en.pdf
- RTV-US, FDA Norvir Clinical Pharmacology, Table 1 reports 98–99% across **0.01–30 µg/mL**, covering 0.89; its 11.2 µg/mL Cmax is for 600 mg q12h, not used. The EMA binding study's range starts at 1.0, so use the FDA binding provenance for this calculation: https://www.accessdata.fda.gov/drugsatfda_docs/label/2010/020945s028lbl.pdf
- VER-US, FDA Calan SR dosage/Clinical Pharmacology. Label also reports 164 ng/mL for the same dose fasting; not used, because hypertension dosing is with food: https://www.accessdata.fda.gov/drugsatfda_docs/label/2020/019152Orig1s045lbl.pdf
- PAR-US, FDA Paxil dosage: https://www.accessdata.fda.gov/drugsatfda_docs/label/2026/020031s081lbl.pdf
- PAR-REG, Canadian product monograph Table 1 and binding paragraph: https://pdf.hres.ca/dpd_pm/00001318.PDF
- ITR-US, US Sporanox capsule dosage and PK distribution: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=6242b7ad-eaa0-a524-b6e0-ec33e63407db
- FLX-US, FDA Sarafem Clinical Pharmacology Table 1, Distribution, and dosage: https://www.accessdata.fda.gov/drugsatfda_docs/label/2006/021860lbl.pdf . The reported binding-assay concentrations are above the selected first-dose peak. The strict matched-concentration unbound Cmax is UNKNOWN; 0.000726 is a separately identified proxy calculation, not a freeze-ready point if matched binding is required. Parent chronic steady-state Cmax at 20 mg/day was not verified.
- CBZ-US, US Tegretol adult XR dosage and Clinical Pharmacology: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=8d409411-aa9f-4f3a-a52c-fbcb0c3ec053
- CBZ-REG, Canadian Taro-Carbamazepine CR monograph, p. 6, fasting multiple-dose crossover table, *arithmetic* mean for reference Tegretol CR (geometric mean 7793 ng/mL, not used): https://pdf.hres.ca/dpd_pm/00001958.PDF
- PHT-US, US Dilantin extended-release capsule adult dosing: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=1fd75c5a-f56b-42a2-aa4a-9cd0344d0a6f
- PHT-LIT, Randinitis et al., *Epilepsia* 1990, Table 2 full text mirror (the adjacent 15.5 is the investigational 300 mg capsule arm, not used): https://d.docksci.com/pharmacokinetic-profile-of-a-300-mg-extended-phenytoin-sodium-capsule-dilantin-f_5f613ce7097c47b74b8b456d.html . Original abstract: https://pubmed.ncbi.nlm.nih.gov/2369880/
- PHT-REG, UK phenytoin sodium capsules SmPC §5.2: https://www.medicines.org.uk/emc/product/7558/smpc
- FLV-US, US fluvoxamine label §2.1 and §12.3: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=8f0ff905-5eb3-4ad0-ad31-fe35b924211f
- CLR-DOSE, US clarithromycin IR §2.2 Table 1: https://dailymed.nlm.nih.gov/dailymed/fda/fdaDrugXsl.cfm?setid=888d5192-8ff7-41bd-e053-2a95a90ac970&type=display
- CLR-US, FDA Biaxin IR Clinical Pharmacology: https://www.accessdata.fda.gov/drugsatfda_docs/label/2000/50662S29lbl.pdf
- CLR-LIT, Traunmüller et al. measured binding after 250 mg single dose (71.3%) and at 500 mg twice daily steady state (76.9%). The latter is potentially misleading at 250 mg and not used. The 250 mg regimen's chronic fu was not measured in that study: https://journals.asm.org/doi/10.1128/aac.00532-07
- MIR-US, US mirabegron ER dosage and §12.3 binding: https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid=d22d3d12-8466-46db-bc19-d13e87c6115c
- MIR-LIT, oral controlled absorption system PK study, Tables 2 and 4: https://pmc.ncbi.nlm.nih.gov/articles/PMC3880470/
- ERY-US, FDA Erythrocin Stearate dosage; only qualitative binding statement: https://www.accessdata.fda.gov/drugsatfda_docs/label/2013/060359s028lbl.pdf
- ERY-LIT, oral erythromycin stearate, Table 2 and Methods: https://pmc.ncbi.nlm.nih.gov/articles/PMC4256632/
- ERY-BIND, Prandota et al., human plasma equilibrium dialysis; primary-study abstract checked against Europe PMC: https://pubmed.ncbi.nlm.nih.gov/7429002/ ; https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID%3A7429002+AND+SRC%3AMED&resultType=core&format=json . Do not use the ERYC delayed-release capsule serum peak (different formulation and matrix).
- FCZ-US, US Diflucan label, Clinical Pharmacology Table 1 and binding, indication/dosage: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=f694c617-3383-416c-91b6-b94fda371204
- PGB-US, US Lyrica §2.4, §2.6: https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid=d4734e7d-5079-455e-8ff5-8f4539c998a9
- PGB-BIND, US Lyrica CR label statement about pregabalin drug substance binding: https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid=f280bbd8-2af2-444a-bd96-e409337ca6dd
- PGB-LIT, Bockbrader et al. primary study Table III: https://anaesthetics.ukzn.ac.za/Libraries/PAIN_1/Clinical_Pharmacokinetics_of_Pregabalin_JCP_2010.pdf
- LEV-US, US Keppra dosage (500 mg BID start) and §12.3 plasma binding bound <10%: https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=3ca9df05-a506-4ec8-a4fe-320f1219ab21
- LEV-PK, Rouits et al. data reproduced in the review's Table 1 (Cmax traceable to primary dataset, accessed in reproduced table): https://pmc.ncbi.nlm.nih.gov/articles/PMC2747386/ . Original: https://pubmed.ncbi.nlm.nih.gov/19264451/
- LEV-BIND, primary binding study, Table 4, serum n=10; the plasma-label-only alternative is `0.90 < fu ≤ 1.00`, yielding `17.73 < unbound Cmax ≤ 19.7`, not a labeled point estimate: https://onlinelibrary.wiley.com/doi/10.1111/epi.13802
- UW/Certara DIDB is licensed; no authenticated monograph values verified. No claims are attributed to its database: https://www.druginteractionsolutions.org/blog/ufaqs/page/2/

### FDA clinical CYP3A inducer references

| Drug(s) | Official FDA clinical CYP3A inducer classification | Source |
|---|---|---|
| Rifampin | Strong index inducer | FDA-A Table 2-3, CYP3A row (a); FDA-B rifampin row |
| Carbamazepine | Strong index inducer | FDA-A Table 2-3, CYP3A row (b); FDA-B carbamazepine row |
| Phenytoin | Strong index inducer | FDA-A Table 2-3, CYP3A row (c); FDA-B phenytoin row |
| Ritonavir, verapamil, paroxetine, itraconazole, fluoxetine, fluvoxamine, clarithromycin, mirabegron, erythromycin, fluconazole, pregabalin, levetiracetam | No FDA clinical CYP3A inducer category in these references (UNLISTED, not “non-inducer”) | FDA-A and FDA-B; ritonavir's weak-inducer entries apply to CYP2B6, CYP2C9, and CYP2C19, not CYP3A. Several other rows instead report inhibition or other enzymes; pregabalin and levetiracetam do not appear in the examples table. |

- FDA-A: https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers
- FDA-B: https://www.fda.gov/drugs/drug-interactions-labeling/healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems

FDA uses CYP3A rather than the narrower CYP3A4 label in these tables. Table 2-3 is a non-exhaustive list for index DDI studies, with no weak-index column. FDA-B separately provides weak, moderate and strong examples, with no additional inducing classifications for the panel. Treat unlisted rows as unlabeled, not as confirmed negatives, especially if calculating performance metrics. This source-locked table is an exposure-input reference for the demo, not validation of the RIS or a clinical recommendation.
