# Handoff: Tripwire GUI (thread Tripwire-GUI-001), 2026-11-29

Purpose: transfer state to a new session. This is a continuity reference, not decision authority. It does not authorize edits, runs, tests or commits by the receiving session. Confirm position and next action briefly, then wait for Miles's direction.

Access the receiving session needs: the repository checkout at `/Users/mileshuang/Desktop/tripwire-project` (this machine). Project Ledger and other chats: UNKNOWN whether the receiving session has them; nothing below was taken from them.

## 1. Objective

Tripwire Medicine Cabinet: a local pixel-art demo GUI for 15 panel drugs (fluvoxamine, fluoxetine, paroxetine, mirabegron, clarithromycin, itraconazole, erythromycin, verapamil, fluconazole, rifampin, carbamazepine, phenytoin, ritonavir, levetiracetam, pregabalin). The user picks two drugs, an x-ray body scene shows pill travel, and clicking the liver opens a docked results view. Live local inference only (no training, no mock fallback); nonclinical research demo. Panel order is defined at `gui_backend/panel.py:11-16` (`PANEL_ORDER`).

## 2. Next task (new direction, supplied by Miles on 2026-11-29; a proposal for implementation, not yet implemented)

The new session runs its own commands, tests and renders (it does not rely on results from this session, and this session's results are not proof for it).

NEW DIRECTION, as stated: the Tripwire discordance flag is replaced by a "Predicted interaction profile" built from FDA in vitro DDI criteria at a fixed 8.25 µM scenario. The earlier threshold and conjunction flag ideas are dropped. R3, Emax and exposure inputs are deferred until after December.

RULES, fixed:
- Inhibition per isoform (3A4, 2C9, 2D6, 1A2): IC50 µM = 10^(6 - pIC50). It passes if 1 + 8.25/IC50 >= 1.25.
- Induction: `PXR_screen_log2fc_mean3` in `analysis/gui_panel_predictions_20261128/run/panel_predictions.csv`. It passes if >= 1 (2-fold).
- State: INHIBITOR (inhibition only), INDUCER (induction only), MIXED (both), SILENT (neither).

TASK: implement it in `gui_backend/report.py` for all 15 drugs in `PANEL_ORDER` (`gui_backend/panel.py`), using existing predictions only. No inference, retraining or commit.
- Card per drug: PXR EC50 µM, the four CYP IC50 µM, then "Predicted interaction profile:" with one sentence, no caveats:
  - MIXED: "Opposing effects. Predicted to inhibit [every passing isoform] and to activate PXR (induction potential)."
  - INHIBITOR: "Predicted to inhibit [every passing isoform]. No PXR activation predicted."
  - INDUCER: "Predicted to activate PXR (induction potential). No CYP inhibition predicted."
  - SILENT: "No CYP inhibition or PXR activation predicted."
- Collapsed dropdown "Concentration-dependent detail": scenario, each isoform's IC50, ratio and pass/fail, screen log2fc and 2^log2fc against the 2-fold line, state, and notes: IC50 used as Ki, no time-dependent inhibition, vehicle baseline assumed (repo does not define it), FDA 2-fold test written for hepatocyte mRNA not a reporter assay, non-clinical.
- Remove the old `cyp3a4_screen_max` / `pxr_screen_min` rule in `gui_backend/config.py`.

DONE WHEN: tests pass, three cards in different states are screenshotted, and a table of all 15 drugs (IC50s, ratios, screen log2fc, state) plus files changed is reported.

Points the receiving session should check against the repo, not assume (observations from this session, none a decision):
- The task names `gui_backend/report.py`, but the current per-drug profile logic lives in `gui_backend/panel_report.py` (`interaction_profile`), and `gui_backend/report.py` assembles worker outputs (potency, screen) only. Where the new logic goes is for the receiving session to establish with Miles's direction.
- The earlier discordance rule: in this session's record, `DISCORDANCE` was removed from `gui_backend/config.py` and `discordance_state` from `gui_backend/report.py` (see 3 and 4). Whether `cyp3a4_screen_max` / `pxr_screen_min` still exist anywhere is UNKNOWN from this chat's record; verify by reading the files.
- The shipped (committed) cards differ from the new spec in content: they show PXR EC50 and CYP3A4 IC50 only, no dropdown, use a strict PXR rule (mean log2fc at 8.25 µM strictly > 1, D027), and base the CYP statement on sourced exposure regimens, not a fixed 8.25 µM scenario. The new spec uses >= 1 for induction and a fixed 8.25 µM scenario for inhibition, and shows all four CYP IC50s plus a collapsed detail section. Reconciling this with D027/D031 needs an explicit decision entry from Miles (see section 5); the strict-vs-inclusive threshold difference is a point to flag, not resolve.
- The detail dropdown contradicts the earlier removal of details/modals. Miles's current instruction is the later and explicit one, but it is not yet recorded as a decision.

## 3. Approvals vs proposals

Approved in this chat (Miles's explicit instructions, scope as stated):
- Read-only PXR audit and feasibility check for the 15-drug panel report. Saved-set rule result (TP 14, FP 4, FN 46, TN 133 on 197 saved screening compounds; an earlier "147 TN" was this session's typo).
- Local execution of the 15-drug panel through the live backend with saved outputs (no retraining, no cluster jobs, no checkpoint, inference-behavior or threshold changes, no deletion or overwrite of existing outputs).
- The compact two-arm report, then the layout fix, then the three-item card layout (name, PXR EC50, CYP3A4 IC50, "Predicted interaction profile", at most two sentences), with removal of exposure buttons, Details buttons, modals, regimen tables, raw values and caveat paragraphs from the GUI. These are implemented and committed (section 4).
- Commit with a sensible message (done, `33d7b0c`).
- The new direction in section 2: stated by Miles as the next task. Miles asked for the handoff; his instruction to implement is for the new session. It is a stated direction, not a recorded decision.

Proposed or open, not approved:
- Whether the new profile supersedes D031 (and whether it amends D027's strictly-greater-than-1 hit rule): needs an explicit decision entry from Miles.
- `cyp/scripts/screen_predict.py` path-root edit (uncommitted; SHA-256 prefix `7c0adfa4...` as noted in earlier turns, full hash not in this window): pending an explicit decision entry.
- Updating D031 and `notes/Tripwire_GUI_001.md` Section 13 for the final card layout.

## 4. Work and artifacts (source and status)

Commit `33d7b0c` on `main`, "Add GUI per-drug PXR/CYP3A4 report cards with interaction profiles" (source: git output in this session; not pushed). It includes:
- `gui/index.html`, `gui_backend/config.py`, `gui_backend/report.py`, `gui_backend/server.py`, `gui_backend/panel_report.py` (new), `gui_backend/tests/test_backend.py`, `gui_backend/tests/test_panel_report.py` (new), `gui_backend/data/panel_report_20261128/` (`scenario_inputs.csv`, `panel_status.csv`, `SOURCES.json`), `notes/Decisions.md` (D031), `notes/Tripwire_GUI_001.md` (Section 13), `analysis/gui_panel_predictions_20261128/`, `analysis/gui_panel_report_screens_20261128/`.

Evidence and reports:
- Saved 15-drug predictions: `analysis/gui_panel_predictions_20261128/run/panel_predictions.csv` (SHA-256 `80f56ee1e6195448803424173bddf03c651470082cf2f993d56a90bd6304b62a`, per `notes/Decisions.md:6477`); `raw_responses.json` (8 pair calls; fluvoxamine computed twice as a repeat check); `provenance.json`; collector script `analysis/gui_panel_predictions_20261128/collect_panel_predictions.py`. Columns include `CYP{1A2,2C9,2D6,3A4}_pIC50`, `CYP3A4_IC50_uM`, `PXR_pEC50`, `PXR_EC50_uM`, `PXR_screen_log2fc_mean3`, `rule_mean3_gt_1`. Note the CSV has `*_IC50_uM` columns only for CYP3A4 and PXR; IC50 for 1A2, 2C9 and 2D6 would be derived from the pIC50 columns.
- Saved-panel PXR result (D031 record, `notes/Decisions.md:6480`): three of 15 meet the strict > 1 rule: verapamil 1.297, rifampin 1.571, ritonavir 1.479 (mean log2fc at 8.25 µM).
- Tests: last run reported by this session, 51 passed in `gui_backend/tests` (assistant's report from the run, interpreter `/opt/homebrew/Caskroom/miniforge/base/envs/tripwire_cyp002/bin/python`; the repo `.venv` hijacks `conda run`). Not re-run after commit.
- Screenshots: `analysis/gui_panel_report_screens_20261128/profile_cards/` (ritonavir + carbamazepine, rifampin + fluconazole; Browser pane, stage about 626 CSS px), `layout_fix/`, and earlier shots.
- Backend: persistent local server `python -I gui_backend/server.py --port 8765` with three worker subprocesses; models take about 5 minutes to reload; health at `http://127.0.0.1:8765/api/health`. Last check in this session (2026-11-29): ready, uptime about 103,000 s. Live status now: UNKNOWN. Server logs `gui_backend/logs/server_20261128_report.log` and `server_20261128_profile.log` are uncommitted.
- Read-only evidence check answered on 2026-11-29 (five numbered answers, assistant report from file reads): the screen response is a predicted log2 fold change (training label `log2_fc_estimate` in `pxr-challenge_single_concentration_TRAIN.csv`); the baseline/vehicle is not defined in the repo; no predicted Emax or Hill slope is output; no CYP substrate concentration or Km is recorded; no measured PXR EC50/IC50 or clinical interaction class for the 15 drugs was found in the data CSVs or `notes/` (structure matching and `external/ActFound`, `analysis/` were not searched). This supports the "vehicle baseline assumed (repo does not define it)" note in the new spec.

Current implementation facts worth knowing (from this session's earlier work; verify in the files): `gui_backend/server.py` serves `/api/panel_report` (200 or 503) and loads the saved report fail-closed with hash pins in `gui_backend/config.py` (`PANEL_REPORT`); `gui/index.html` `drugPanel` renders the cards from `S.report.drugs[name]`; the shared note "Research predictions, not a clinical risk rating." is shown once in `#liverShared`.

## 5. Records lag and conflicts

- D031 and `notes/Tripwire_GUI_001.md` Section 13 still describe the earlier Details-modal layout (superseded by the committed three-item cards, and now by the new direction). Missing documentation, not an unapproved change.
- The new direction (section 2) is not yet in `notes/Decisions.md`. Per `CLAUDE.md`, a stated decision goes to the bookkeeper subagent with thread, session, content and date; whether this was logged in the current session: UNKNOWN (no bookkeeper call is recorded after the commit in this window).
- Unresolved tension: D027 (strict > 1 PXR hit rule, authorized for the earlier screen report) vs the new rule (>= 1). Conflict preserved; not resolved.
- Exposure scenarios cover only 5 of 15 drugs (fluconazole, fluvoxamine, itraconazole, paroxetine, ritonavir). The new direction defers exposure inputs until after December.
- Rifampin E/Z stereo count conflicts between sources (`notes/Tripwire_GUI_001.md`, Section 7); paroxetine locant unverified; labels not retrieved for several drugs (same file). These are earlier-recorded limits, not new.
- `cyp/scripts/screen_predict.py` modification remains uncommitted.

## 6. Current position

Per-drug cards (committed) show name, PXR EC50, CYP3A4 IC50 and an exposure-based profile. Nothing of the new direction is implemented. No question to Miles is outstanding in this session beyond the decisions in section 5. Nothing is running to this session's knowledge (backend status UNKNOWN as above).

## 7. Next action

Implement section 2 as written, then report per its DONE WHEN: tests pass; three cards in different states screenshotted; a table of all 15 drugs (IC50s, ratios, screen log2fc, state); files changed; no commit and no inference. The receiving session runs its own tests and renders; state-assignment for all 15 drugs comes from the saved CSV, not this handoff. Acceptance criteria are those in section 2 only; none are imported from elsewhere.

## 8. Standing constraints carried from this session (from `CLAUDE.md` and Miles's instructions)

- No new inference, retraining, threshold tuning, model changes or artwork changes unless Miles directs it; do not delete or overwrite saved analysis outputs.
- Edits need Miles's approval within the stated scope; commits only when Miles asks.
- Notable results or decisions go to the bookkeeper subagent with thread, session, content and date; records use shared point of view (no name or "the user") and no verbatim quotes.

## 9. UNKNOWN

- Whether `cyp3a4_screen_max` / `pxr_screen_min` still appear in `gui_backend/config.py` or elsewhere.
- Live backend state at hand-off time; whether any bookkeeper entry exists for the new direction; whether Project Ledger or other chats hold relevant state.
- Layout behavior of the new cards (five IC50 values plus dropdown) at any viewport; not tested.
