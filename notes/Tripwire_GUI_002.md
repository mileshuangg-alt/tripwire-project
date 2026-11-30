# Tripwire-GUI-002 Session Log

**Date:** 2026-11-29
**Status:** In progress. Decisions D032 to D035 recorded: induction rule (D032); D031 superseded (D033); redesign plan (D034); two-sentence profile text (D035). Two D034 corrections are applied (Status sentence updated to implemented and unit-tested with no real load run; item 6 bottle size stated as 24x34 pixel vials at scene pixel scale). D032/D033/D034 work is committed as `3d99e1c`; D035 as `f8acbaa`. Unit-tested (45 tests at the D034 stage); backend restarted with models not loaded; real model load not yet run.

Thread: GUI demo series (15-drug panel). Naming pattern `notes/Tripwire_GUI_NNN.md`; the preceding session log is `notes/Tripwire_GUI_001.md`. Session begun from `notes/Handoffs/Tripwire_GUI_001_Handoff_20261129.md`. The session number 002 follows the numbering of the existing log.

## 1. Session purpose

Replace the earlier per-drug card profile with a "Predicted interaction profile" built from FDA in vitro DDI criteria at a fixed 8.25 uM scenario, using existing saved predictions only (no inference, retraining or commit).

## 2. Starting state

Commit `33d7b0c` holds the three-item cards (PXR EC50, CYP3A4 IC50, exposure-based profile), described by D031 and `notes/Tripwire_GUI_001.md` Section 13.

## 3. Decisions

- **D032 (Approved):** induction rule is `PXR_screen_log2fc_mean3` at or above 1 (FDA 2-fold line), per drug at 8.25 uM; supersedes D027's strictly-greater-than-1 hit rule; GUI profile only.
- **D033 (Approved):** D031 (per-drug card layout with exposure-regimen-based CYP statement) is superseded by the Predicted interaction profile direction. D031 and D027 text is unchanged. `notes/Tripwire_GUI_001.md` Section 13 is not updated: it stays as the historical record of session 1, and the new card layout is recorded in this log, D032 and D033 (decided; D033 "Not decided" updated in place accordingly). D032's "Not decided" item on D031 was updated in place to point to D033. D032's second "Not decided" item (other profile items beyond the induction rule) remains open and was left as written.
- **D034 (Approved plan):** GUI redesign (title card, real model loading, top bar and caveat removal, pill-bottle redraw); see Section 6. Presentation only.
- **D035 (Approved):** the card's profile text may be up to two sentences with the approved per-state wording (D033 item 3 said one sentence; D033 text is not edited); see Section 4. Committed as `f8acbaa`; the D035 test count is not recorded here.

## 4. Predicted interaction profile (as decided)

- Inhibition per isoform (CYP3A4, 2C9, 2D6, 1A2): IC50 uM = 10^(6 - pIC50); passes when 1 + 8.25/IC50 is at or above 1.25.
- Induction: per D032.
- States: INHIBITOR, INDUCER, MIXED, SILENT.
- Card: PXR EC50, four CYP IC50 values, profile text (one sentence under D033; up to two sentences with more detailed per-state wording under D035, naming the passing isoforms and the most strongly inhibited one); collapsed "Concentration-dependent detail" section (scenario, per-isoform IC50, ratio and pass/fail, screen log2fc and 2^log2fc against the 2-fold line, state, notes).
- Source of values: `analysis/gui_panel_predictions_20261128/run/panel_predictions.csv` (SHA-256 `80f56ee1e6195448803424173bddf03c651470082cf2f993d56a90bd6304b62a`).

## 5. Implementation and verification status

- Profile code edits are in `gui_backend/panel_report.py`, `gui_backend/config.py`, `gui/index.html` and `gui_backend/tests/test_panel_report.py`; committed together with the D034 work as `3d99e1c`.
- Tests: 38 passed for the profile work; the full suite is now 45 passing (see Section 6). The per-drug states for the 15 panel drugs are not yet recorded here.
- Three card states were viewed in the Browser pane through a temporary proxy; no screenshots are saved in the repo.
- The backend was restarted on port 8765 with the new code (Section 6). The served report has not been confirmed with models loaded.

## 6. GUI redesign (D034, Approved plan; implemented, unit-tested, real load not yet run)

Plan approved with the real-load option. Implemented in `gui/index.html`, `gui_backend/server.py` (new `POST /api/load`; no auto-start of workers), `gui_backend/manager.py` (idempotent start), `gui_backend/tests/test_backend.py` and `gui_backend/tests/test_panel_report.py`.

Verification:
- 45 tests in `gui_backend/tests` pass (interpreter `/opt/homebrew/Caskroom/miniforge/base/envs/tripwire_cyp002/bin/python`), including three new load tests: idempotent load, HTTP `/api/load` route, manager starts workers once.
- Viewed in the Browser pane: title card, loading bar and handoff to the cabinet, using a temporary scratchpad stub that simulated load progress (not a real model load); and the cabinet with redrawn bottles via the `?mock=1` flag (no models loaded).
- NOT done: a real model load through `/api/load` has not been run or observed; the results view was not re-rendered after the final layout changes.
- Backend restarted on port 8765 with the new code via a new `.claude/launch.json` (interpreter pinned); models load only when the page's Load models button is pressed.

Design as implemented:

- Remove the top bar (title, LIVE badge, health text).
- Opening title card "TRIPWIRE: A Drug-Drug-Interaction Liability Flagger" with a load button and loading bar; on completion, the medicine cabinet headed "Medicine Cabinet: Select Drugs of Interest".
- Real loading: `POST /api/load`; workers no longer auto-start at server start; health reports `not_started` until the button is used; bar derived from CYP member count (n/150) plus PXR and screen groups ready.
- Remove the "Open results" button (liver stays clickable).
- Remove the on-screen "Research predictions, not a clinical risk rating." caveat; the collapsed detail keeps the non-clinical note.
- Pill bottles redrawn by hand as 24x34 pixel amber prescription vials, drug colour on cap and label stripe (the plan stated about 18x31 pixels; D034 item 6 was corrected to the implemented 24x34 size). Proportions were informed by viewing the CC0 "32px Pill Bottle" listing on OpenGameArt by Airos (https://opengameart.org/content/32px-pill-bottle); nothing was downloaded or copied.
- Messages: the wait message during predictions reads "Predictions are still running..."; the loading message reads "(this may take several minutes)".
- Not changed: models, inference, thresholds, cabinet frame art.

## 7. Claim boundary

The profile is not validated. The D035 wording is stronger than the earlier "none predicted" wording, and the PXR rule's saved-set sensitivity was 14 of 60 measured hits, so a negative PXR prediction is not reassuring; the D033 not-authorized list is unchanged. D032, D033 and D034 authorize no use outside the GUI and no inference, training, checkpoint or threshold change; the D033 claim boundary is unchanged.

## 8. Stopping point and next step

Stopping point: D034 redesign implemented and unit-tested (45 tests); backend restarted on port 8765 with models not loaded. Committed together with the earlier D032/D033 profile work as `3d99e1c`.

D035 profile-text change: committed as `f8acbaa`.

Next step: press Load models to run and observe a real load through `/api/load`, re-render the results view, confirm the served report and record the states for the 15 drugs.
