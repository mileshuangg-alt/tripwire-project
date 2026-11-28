"""Tests for the GUI backend with fake model outputs (no models are loaded)."""
import json
import math
import sys
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import config  # noqa: E402
from gui_backend import panel as panel_mod  # noqa: E402
from gui_backend import report  # noqa: E402
from gui_backend import server as server_mod  # noqa: E402
from gui_backend.manager import WorkerHandle, WorkerUnavailable  # noqa: E402


# ------------------------------------------------------------------------------ helpers
def fake_outcomes(drugs, cyp_base=5.0, fail=None):
    """Deterministic fake group outputs: value depends on the row index so averages are checkable."""
    n_cyp = sum(len(d["cyp_smiles"]) for d in drugs)
    n_pxr = sum(len(d["pxr_smiles"]) for d in drugs)
    out = {
        "cyp_potency": {"ok": True, "result": {"values": [[cyp_base + i + k / 10 for k in range(4)] for i in range(n_cyp)]}},
        "pxr_potency": {"ok": True, "result": {"primary": [4.0 + i for i in range(n_pxr)],
                                                "secondary": [4.5 + i for i in range(n_pxr)]}},
        "screen": {"ok": True, "result": {
            "cyp": [[-1.0 - i, 0.1 * i, 0.2, 0.3] for i in range(n_cyp)],
            "pxr_seeds": [[0.1 * i, 0.2 * i, 0.3 * i] for i in range(n_cyp)],
            "pxr_seed_ids": [20261125, 20261126, 20261127],
            "pxr_mean": [0.2 * i for i in range(n_cyp)],
        }},
    }
    for role in fail or []:
        out[role] = {"ok": False, "error": f"{role} failed (test)"}
    return out


class FakeManager:
    def __init__(self, ready=True, fail=None):
        self._ready, self._fail = ready, fail or []
        self.calls = 0

    def ready(self):
        return self._ready

    def status(self):
        state = "ready" if self._ready else "failed"
        return {r: {"state": state, "error": None if self._ready else "load failed (test)"}
                for r in ("cyp_potency", "pxr_potency", "screen")}

    def call_all(self, requests):
        self.calls += 1
        n = len(requests["cyp_potency"])
        fake_drugs = [{"cyp_smiles": ["x"] * n, "pxr_smiles": ["x"] * len(requests["pxr_potency"])}]
        return fake_outcomes(fake_drugs, fail=self._fail)


PANEL = panel_mod.load_panel()


# ------------------------------------------------------------------------------ panel
def test_panel_has_all_fifteen_with_itraconazole_mixture():
    assert list(PANEL) == panel_mod.PANEL_ORDER and len(PANEL) == 15
    itra = PANEL["itraconazole"]
    assert itra["representation"] == "mixture_average_4_cis_isomers"
    assert len(itra["cyp_smiles"]) == 4 and math.isclose(sum(itra["weights"]), 1.0)
    assert itra["stereo_status"] == "mixture_of_four_cis_stereoisomers_equal_weight"
    assert all(len(set(d["cyp_smiles"])) == len(d["cyp_smiles"]) for d in PANEL.values())
    for name, d in PANEL.items():
        if name != "itraconazole":
            assert len(d["cyp_smiles"]) == 1 and d["weights"] == [1.0]


def test_public_panel_has_no_model_internals():
    listing = panel_mod.public_panel(PANEL)
    assert len(listing) == 15
    assert all("cyp_smiles" not in item and "weights" not in item for item in listing)


# ------------------------------------------------------------------------------ report
def test_report_contract_and_separation():
    drugs = [PANEL["fluoxetine"], PANEL["pregabalin"]]
    requests, slices = report.requests_for(drugs)
    reports = report.build_report(drugs, slices, fake_outcomes(drugs))
    r = reports[0]
    assert list(r["potency"]) == ["CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4", "PXR"]
    assert r["potency"]["CYP1A2"]["unit"] == "pIC50" and r["potency"]["CYP1A2"]["kind"] == "inhibition"
    assert r["potency"]["PXR"]["unit"] == "pEC50" and r["potency"]["PXR"]["kind"] == "activation"
    assert "secondary_aux_off_value" in r["potency"]["PXR"]
    assert set(r["screen"]) == {"CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4", "PXR_8p25uM"}
    assert set(r["screen"]["PXR_8p25uM"]["seeds"]) == {"20261125", "20261126", "20261127"}
    forbidden = {"score", "risk", "combined", "interaction", "sd", "spread", "ci"}
    blob = json.dumps(reports).lower()
    assert not any(f'"{word}' in blob for word in forbidden)


def test_discordance_always_not_configured():
    drugs = [PANEL["fluoxetine"], PANEL["verapamil"]]
    _, slices = report.requests_for(drugs)
    for r in report.build_report(drugs, slices, fake_outcomes(drugs)):
        assert r["discordance"]["status"] == "not_configured"
        assert r["discordance"]["label"] == "Predicted interaction profile: not configured"
        assert r["discordance"]["label"] == f"{config.DISCORDANCE['name']}: not configured"
        text = json.dumps(r["discordance"]).lower()
        assert "not triggered" not in text and "safe" not in text and "no interaction" not in text


TEST_RULE = {"name": "Test review", "cyp3a4_screen_max": -1.0, "pxr_screen_min": 1.0,
             "triggered_label": "Opposing predicted assay signals: review together", "rule_label": "Exploratory rule"}


def _screen(cyp3a4=None, pxr_mean=None):
    s = {"CYP3A4": {"status": "ok", "value": cyp3a4, "unit": "log2fc"} if cyp3a4 is not None
         else report.unavailable("test"),
         "PXR_8p25uM": {"status": "ok", "mean": pxr_mean, "unit": "log2fc", "seeds": {}} if pxr_mean is not None
         else report.unavailable("test")}
    return s


def test_discordance_rule_boundaries_and_wording():
    # triggered: both conditions met; the boundary is inclusive for CYP3A4 (<=) and strict for PXR (>)
    hit = report.discordance_state(_screen(-1.0, 1.01), TEST_RULE)
    assert hit["status"] == "review" and hit["label"] == "Opposing predicted assay signals: review together"
    assert hit["rule_label"] == "Exploratory rule"
    assert report.discordance_state(_screen(-1.0, 1.0), TEST_RULE)["status"] == "rule_not_met"     # PXR not > 1
    assert report.discordance_state(_screen(-0.99, 2.0), TEST_RULE)["status"] == "rule_not_met"    # CYP3A4 not <= -1
    for case in (_screen(-0.5, 0.2), _screen(-3.0, 0.2), _screen(0.5, 3.0)):
        r = report.discordance_state(case, TEST_RULE)
        text = json.dumps(r).lower()
        assert r["status"] == "rule_not_met"
        assert not any(w in text for w in ("safe", "no interaction", "dili", "not triggered", "no risk"))


def test_discordance_missing_inputs_are_unavailable_never_a_negative():
    for case in (_screen(None, 2.0), _screen(-2.0, None), _screen(None, None)):
        r = report.discordance_state(case, TEST_RULE)
        assert r["status"] == "unavailable" and "reason" in r


def test_discordance_is_decided_per_drug():
    drugs = [PANEL["fluoxetine"], PANEL["verapamil"]]
    requests, slices = report.requests_for(drugs)
    outcomes = fake_outcomes(drugs)
    outcomes["screen"]["result"]["cyp"] = [[0, 0, 0, -2.0], [0, 0, 0, 0.5]]        # drug A low, drug B high
    outcomes["screen"]["result"]["pxr_mean"] = [1.5, 1.5]
    outcomes["screen"]["result"]["pxr_seeds"] = [[1.5, 1.5, 1.5], [1.5, 1.5, 1.5]]
    a, b = report.build_report(drugs, slices, outcomes, TEST_RULE)
    assert a["discordance"]["status"] == "review" and b["discordance"]["status"] == "rule_not_met"


def test_unset_thresholds_keep_the_flag_not_configured():
    for cfg in ({**TEST_RULE, "cyp3a4_screen_max": None}, {**TEST_RULE, "pxr_screen_min": None}):
        r = report.discordance_state(_screen(-5.0, 5.0), cfg)
        assert r["status"] == "not_configured" and r["label"].endswith("not configured")


def test_itraconazole_is_equal_weight_average_of_its_four_isomers():
    drugs = [PANEL["fluoxetine"], PANEL["itraconazole"]]
    requests, slices = report.requests_for(drugs)
    assert slices == [(0, 1), (1, 5)]
    outcomes = fake_outcomes(drugs)
    itra = report.build_report(drugs, slices, outcomes)[1]
    rows = [outcomes["cyp_potency"]["result"]["values"][i][0] for i in range(1, 5)]
    assert math.isclose(itra["potency"]["CYP1A2"]["value"], sum(rows) / 4)
    assert itra["identity"]["n_structures"] == 4


def test_group_failure_gives_unavailable_with_reason_never_zero():
    drugs = [PANEL["fluoxetine"], PANEL["pregabalin"]]
    _, slices = report.requests_for(drugs)
    for r in report.build_report(drugs, slices, fake_outcomes(drugs, fail=["cyp_potency"])):
        for enzyme in ("CYP1A2", "CYP2C9", "CYP2D6", "CYP3A4"):
            cell = r["potency"][enzyme]
            assert cell["status"] == "unavailable" and "failed" in cell["reason"] and "value" not in cell
        assert r["potency"]["PXR"]["status"] == "ok"          # other groups are unaffected
        assert r["screen"]["CYP3A4"]["status"] == "ok"


def test_screen_failure_leaves_potency_intact_and_vice_versa():
    drugs = [PANEL["mirabegron"], PANEL["rifampin"]]
    _, slices = report.requests_for(drugs)
    r = report.build_report(drugs, slices, fake_outcomes(drugs, fail=["screen"]))[0]
    assert r["screen"]["PXR_8p25uM"]["status"] == "unavailable"
    assert r["potency"]["CYP2D6"]["status"] == "ok"


def test_non_finite_value_is_unavailable_not_reported():
    drugs = [PANEL["fluoxetine"], PANEL["pregabalin"]]
    _, slices = report.requests_for(drugs)
    outcomes = fake_outcomes(drugs)
    outcomes["cyp_potency"]["result"]["values"][0][1] = float("nan")
    r = report.build_report(drugs, slices, outcomes)[0]
    assert r["potency"]["CYP2C9"]["status"] == "unavailable"
    assert r["potency"]["CYP1A2"]["status"] == "ok"


# ------------------------------------------------------------------------------ backend and HTTP
def _backend(**kw):
    return server_mod.Backend(FakeManager(**kw), PANEL)


def test_predict_validation_and_states():
    b = _backend()
    assert b.predict("nope")[0] == 400
    assert b.predict({"drug_a": "fluoxetine", "drug_b": "fluoxetine"})[0] == 400
    assert b.predict({"drug_a": "fluoxetine", "drug_b": "aspirin"})[0] == 400
    assert _backend(ready=False).predict({"drug_a": "fluoxetine", "drug_b": "verapamil"})[0] == 503


def test_busy_returns_409_and_second_request_does_not_run():
    b = _backend()
    assert b._busy.acquire(blocking=False)
    status, body = b.predict({"drug_a": "fluoxetine", "drug_b": "verapamil"})
    b._busy.release()
    assert status == 409 and body["error"] == "busy" and b.manager.calls == 0


def test_http_round_trip_and_json_is_strict():
    backend = _backend()
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), server_mod.make_handler(backend))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"
    try:
        health = json.load(urllib.request.urlopen(base + "/api/health"))
        assert health["mode"] == "live" and health["ready"] is True
        assert len(json.load(urllib.request.urlopen(base + "/api/panel"))["panel"]) == 15
        req = urllib.request.Request(base + "/api/predict", data=json.dumps(
            {"drug_a": "Fluoxetine", "drug_b": "pregabalin"}).encode(), method="POST")
        out = json.load(urllib.request.urlopen(req))
        assert out["mode"] == "live" and len(out["drugs"]) == 2 and "pair_note" in out
        bad = urllib.request.Request(base + "/api/predict", data=b"not json", method="POST")
        with pytest.raises(urllib.error.HTTPError) as err:
            urllib.request.urlopen(bad)
        assert err.value.code == 400
    finally:
        httpd.shutdown()


# ------------------------------------------------------------------------------ static files
def test_static_route_serves_gui_files_and_never_leaves_the_directory(tmp_path):
    gui = tmp_path / "gui"
    (gui / "assets").mkdir(parents=True)
    (gui / "index.html").write_text("<html>ok</html>")
    (gui / "assets" / "a.png").write_bytes(b"\x89PNG")
    (tmp_path / "secret.html").write_text("secret")
    assert server_mod.resolve_static(gui, "/") == (gui / "index.html").resolve()
    assert server_mod.resolve_static(gui, "/assets/a.png") == (gui / "assets" / "a.png").resolve()
    for bad in ("/../secret.html", "/assets/../../secret.html", "/api/health", "/missing.html", "/assets"):
        assert server_mod.resolve_static(gui, bad) is None
    (gui / "notes.txt").write_text("x")
    assert server_mod.resolve_static(gui, "/notes.txt") is None  # unlisted types are not served


def test_http_serves_index_from_the_same_origin(tmp_path):
    gui = tmp_path / "gui"
    gui.mkdir()
    (gui / "index.html").write_text("<html>same origin</html>")
    backend = server_mod.Backend(FakeManager(), PANEL, static_dir=gui)
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), server_mod.make_handler(backend))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"
    try:
        assert b"same origin" in urllib.request.urlopen(base + "/").read()
        with pytest.raises(urllib.error.HTTPError) as err:
            urllib.request.urlopen(base + "/../etc/passwd")
        assert err.value.code == 404
    finally:
        httpd.shutdown()


# ------------------------------------------------------------------------------ worker protocol
FAKE_WORKER = r'''
import sys, json
print(json.dumps({"event": "progress", "message": "loading"}), flush=True)
print(json.dumps({"event": "ready", "meta": {"group": "fake"}}), flush=True)
for line in sys.stdin:
    req = json.loads(line)
    if req["smiles"] == ["boom"]:
        print(json.dumps({"id": req["id"], "ok": False, "error": "ValueError: boom"}), flush=True)
    else:
        print(json.dumps({"id": req["id"], "ok": True, "result": {"echo": req["smiles"]}}), flush=True)
'''


def _wait(handle, states, timeout=15):
    import time
    end = time.time() + timeout
    while time.time() < end and handle.state not in states:
        time.sleep(0.05)
    return handle.state


def test_worker_handle_round_trip_and_error(tmp_path):
    h = WorkerHandle("fake", command=[sys.executable, "-c", FAKE_WORKER], log_dir=tmp_path)
    h.start()
    assert _wait(h, {"ready"}) == "ready"
    assert h.call(["a", "b"]) == {"echo": ["a", "b"]}
    with pytest.raises(RuntimeError, match="boom"):
        h.call(["boom"])
    h.stop()


def test_worker_load_failure_fails_closed(tmp_path):
    script = 'import json; print(json.dumps({"event": "load_failed", "error": "gate failed"}), flush=True)'
    h = WorkerHandle("fake", command=[sys.executable, "-c", script], log_dir=tmp_path)
    h.start()
    assert _wait(h, {"failed"}) == "failed" and "gate failed" in h.error
    with pytest.raises(WorkerUnavailable, match="gate failed"):
        h.call(["a"])


def test_worker_exit_before_ready_fails_closed(tmp_path):
    h = WorkerHandle("fake", command=[sys.executable, "-c", "pass"], log_dir=tmp_path)
    h.start()
    assert _wait(h, {"failed"}) == "failed"
    with pytest.raises(WorkerUnavailable):
        h.call(["a"])
