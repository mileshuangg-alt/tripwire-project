Tripwire FDA CYP3A clinical inhibitor and inducer classes for the 15 panel drugs | frozen reference | 2026-12-11

Purpose: label reference for the standing label-vs-card comparison test (D046). It is a reference, not validation of any score, and not a clinical recommendation. Frozen as recorded; no cell is re-derived or edited. "Not listed" means the FDA page does not list the drug for CYP3A; it is not a confirmed non-inhibitor or non-inducer.

Provenance standard: same as the route-2 file (tripwire-route-2-pk-and-fda-tables.md, SHA-256 f924084f0031ed7931000439a9da54953cae21dec71d05ea185d71189af25bc7): every cell below is the verbatim text returned for the cited FDA table, with its table, column and page date. Method: both pages were read in full on 2026-12-11 through an automated page reader (HTTP 200, no truncation reported). Cell text is as the converter returned it (double spaces kept; superscript footnote markers flattened to digits, so "fluvoxamine8" is drug plus marker 8). The cells were not independently re-checked against the rendered pages.

Pages:
- A (examples, newer): "For Healthcare Professionals | FDA's Examples of Drugs that Interact with CYP Enzymes and Transporter Systems", Table 1 "CYP Enzyme- and Transporter System-Based Clinical Substrates, Inhibitors, or Inducers". Content current as of 05/29/2026. https://www.fda.gov/drugs/drug-interactions-labeling/healthcare-professionals-fdas-examples-drugs-interact-cyp-enzymes-and-transporter-systems
- B (index tables, older): "Drug Development and Drug Interactions | Table of Substrates, Inhibitors and Inducers", Table 2-2 (clinical index inhibitors) and Table 2-3 (clinical index inducers). Content current as of 06/05/2023. https://www.fda.gov/drugs/drug-interactions-labeling/drug-development-and-drug-interactions-table-substrates-inhibitors-and-inducers
- Page A's legend defines moderate as an AUC increase of at least 2-fold and under 5-fold, and weak as at least 1.25-fold and under 2-fold (as relayed by the page reader).
- The class used for the comparison test is page A Table 1 for CYP3A; page B is recorded alongside. The two agree for every drug except fluvoxamine (below).

| Drug | Page A Table 1: CYP3A cell (verbatim) | Page B Table 2-2 / 2-3 (verbatim) | Frozen CYP3A inhibitor class | Frozen CYP3A inducer class |
|---|---|---|---|---|
| fluvoxamine | CYP WK INH: "3A; 2C9; 2D6  weak  inhibitor" (also CYP Strg INH: "1A2; 2C19  strong  inhibitor"; drug cell "fluvoxamine8") | Table 2-2: CYP1A2 and CYP2C19 strong columns "fluvoxamine(a)"; not listed under CYP3A | weak (CONFLICT: see below) | not listed |
| fluoxetine | CYP Strg INH: "2C19; 2D6  strong  inhibitor" (no CYP3A cell) | Table 2-2: CYP2D6 strong "fluoxetine(f), paroxetine" | not listed | not listed |
| paroxetine | CYP Strg INH: "2D6  strong  inhibitor" (no CYP3A cell) | Table 2-2: CYP2D6 strong "fluoxetine(f), paroxetine" | not listed | not listed |
| mirabegron | CYP Mod INH: "2D6  moderate  inhibitor" (no CYP3A cell) | Table 2-2: CYP2D6 moderate "Mirabegron" | not listed | not listed |
| clarithromycin | CYP Strg INH: "3A  strong  inhibitor" | Table 2-2: CYP3A strong "clarithromycin(g), itraconazole(g)" | strong | not listed |
| itraconazole | CYP Strg INH: "3A  strong  inhibitor" | Table 2-2: CYP3A strong "clarithromycin(g), itraconazole(g)" | strong | not listed |
| erythromycin | CYP Mod INH: "3A  moderate  inhibitor" | Table 2-2: CYP3A moderate "erythromycin(g), fluconazole(e), verapamil(g)" | moderate | not listed |
| verapamil | CYP Mod INH: "3A  moderate  inhibitor" | Table 2-2: CYP3A moderate "erythromycin(g), fluconazole(e), verapamil(g)" | moderate | not listed |
| fluconazole | CYP Mod INH: "3A; 2C9  moderate  inhibitor" (also CYP Strg INH: "2C19  strong  inhibitor") | Table 2-2: CYP3A moderate "erythromycin(g), fluconazole(e), verapamil(g)" | moderate | not listed |
| rifampin | CYP Strg IND: "3A; 2C19  strong  inducer" | Table 2-3: CYP3A strong "carbamazepine(b), phenytoin(c), rifampin(a)" | not listed | strong |
| carbamazepine | CYP Strg IND: "2B6; 3A   strong  inducer" | Table 2-3: CYP3A strong "carbamazepine(b), phenytoin(c), rifampin(a)" | not listed | strong |
| phenytoin | CYP Strg IND: "3A  strong  inducer" | Table 2-3: CYP3A strong "carbamazepine(b), phenytoin(c), rifampin(a)" | not listed | strong |
| ritonavir | CYP Strg INH: "3A  strong  inhibitor" (drug cell "ritonavir 14, 15, 16"; also CYP WK IND: "2B6; 2C9; 2C19  weak  inducer") | not present on page B | strong | not listed (its weak-inducer entries are CYP2B6, CYP2C9 and CYP2C19) |
| levetiracetam | not present in Table 1 | not present on page B | not listed | not listed |
| pregabalin | not present in Table 1 | not present on page B | not listed | not listed |

Fluvoxamine conflict (recorded, not resolved):
- Page A Table 1 lists CYP3A under weak inhibitor: "3A; 2C9; 2D6  weak  inhibitor".
- Page A footnote 8 (verbatim): "Fluvoxamine increased the AUC of certain sensitive CYP3A substrates more than 2-fold (e.g., increased the AUC of buspirone 2.35-fold)". Against page A's own legend, a more than 2-fold increase reads as moderate, not weak.
- Page B Table 2-2 footnote (a) (verbatim): "Strong inhibitor of CYP1A2 and CYP2C19, moderate inhibitor of CYP3A, and weak inhibitor of CYP2D6." Fluvoxamine is not listed under CYP3A in Table 2-2 itself, so the moderate call is footnote-only.
- Page B is older (06/05/2023) than page A (05/29/2026); a version change is possible but was not verified.
- Frozen handling: the CYP3A inhibitor class is recorded as "weak" (page A Table 1, the newer page) with the conflict flagged. For the label-vs-card comparison the card calls no CYP3A inhibition for fluvoxamine, so the outcome is a miss under either reading (weak or moderate).

Footnotes quoted for the CYP3A entries (verbatim, page B): (a) rifampin: "Strong inducer of CYP2C19 and CYP3A, and moderate inducer of CYP1A2, CYP2B6, CYP2C8, CYP2C9."; (b) carbamazepine: "Strong inducer of CYP2B6 and CYP3A and a weak inducer of CYP2C9."; (c) phenytoin: "Strong inducer of CYP3A and a moderate inducer of CYP1A2 and CYP2C19."; (e) fluconazole: "Strong inhibitor of CYP2C19 and moderate inhibitor of CYP2C9 and CYP3A."; (f) fluoxetine: "Strong inhibitor of CYP2C19 and CYP2D6."; (g) "Inhibitor of P-gp (defined as those increasing the AUC of digoxin to ≥1.25-fold)." The inducer classes here agree with the FDA inducer table in the route-2 file.
