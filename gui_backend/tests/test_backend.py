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
        self.starts = 0

    def start(self):
        self.starts += 1
        return self.starts == 1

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


def test_old_discordance_badge_is_removed_from_reports_and_config():
    drugs = [PANEL["fluoxetine"], PANEL["verapamil"]]
    _, slices = report.requests_for(drugs)
    for r in report.build_report(drugs, slices, fake_outcomes(drugs)):
        assert "discordance" not in r
    assert not hasattr(config, "DISCORDANCE") and not hasattr(report, "discordance_state")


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


def test_load_starts_the_manager_once_and_is_idempotent():
    b = _backend()
    s1, p1 = b.load()
    s2, p2 = b.load()
    assert s1 == s2 == 200 and p1["started"] is True and p2["started"] is False and "health" in p1


def test_http_load_route_and_models_not_started_by_server_creation():
    backend = _backend()
    assert backend.manager.starts == 0                       # creating the backend loads nothing
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), server_mod.make_handler(backend))
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{httpd.server_address[1]}"
    try:
        out = json.load(urllib.request.urlopen(urllib.request.Request(base + "/api/load", data=b"", method="POST")))
        assert out["started"] is True and backend.manager.starts == 1
    finally:
        httpd.shutdown()


def test_manager_start_only_starts_not_started_workers(tmp_path):
    from gui_backend.manager import Manager
    handles = {r: WorkerHandle(r, command=[sys.executable, "-c", FAKE_WORKER], log_dir=tmp_path) for r in Manager.ROLES}
    m = Manager(handles)
    assert all(h.state == "not_started" for h in handles.values()) and m.ready() is False
    assert m.start() is True
    for h in handles.values():
        assert _wait(h, {"ready"}) == "ready"
    assert m.start() is False and m.ready() is True
    m.stop()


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
