"""Local HTTP server for the GUI backend (standard library only; binds to 127.0.0.1).

    python -I gui_backend/server.py [--port 8765]

  GET  /api/health   readiness, load progress, model/script provenance
  GET  /api/panel    the 15-drug panel (identity records; no model internals)
  GET  /api/panel_report  the per-drug predicted interaction profile built from the SAVED 2026-11-28 panel run (no model is run;
                     503 with the reason if an input fails validation; it never substitutes for a failed live run)
  GET  /api/panel_verdicts  per-drug verdict cards built from the saved panel report and the saved panel heads (no model is run)
  GET  /api/pair_verdict?drug_a=..&drug_b=..  roles and directional verdicts for a selected pair (same saved inputs)
  POST /api/load     start loading the models (they are not loaded at server start); idempotent
  POST /api/predict  {"drug_a": "...", "drug_b": "..."} -> per-drug reports (live model outputs)
  GET  /             the GUI (files under gui/), so the page and the API share one origin

One prediction runs at a time (409 while busy). If any model group failed its load checks, predict
returns 503 with the reason. There is no mock or cached fallback anywhere in this server.
"""
import argparse
import json
import sys
import threading
import time
import urllib.parse
import uuid
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import panel as panel_mod  # noqa: E402
from gui_backend import panel_heads  # noqa: E402
from gui_backend import panel_ext  # noqa: E402
from gui_backend import panel_pgp  # noqa: E402
from gui_backend import panel_pk  # noqa: E402
from gui_backend import panel_report  # noqa: E402
from gui_backend import verdict  # noqa: E402
from gui_backend import report  # noqa: E402
from gui_backend.manager import Manager  # noqa: E402


STATIC_DIR = REPO / "gui"
CONTENT_TYPES = {".html": "text/html; charset=utf-8", ".png": "image/png", ".js": "text/javascript",
                 ".css": "text/css", ".json": "application/json", ".svg": "image/svg+xml"}


def resolve_static(static_dir: Path, url_path: str):
    """File under static_dir for a URL path, or None. Never leaves the directory."""
    name = "index.html" if url_path in ("/", "/index.html") else url_path.lstrip("/")
    if not name or ".." in Path(name).parts or name.startswith("api/"):
        return None
    target = (static_dir / name).resolve()
    root = static_dir.resolve()
    if root not in target.parents or not target.is_file() or target.suffix not in CONTENT_TYPES:
        return None
    return target


class Backend:
    def __init__(self, manager, panel: dict, static_dir: Path = STATIC_DIR, panel_report=None, panel_report_error=None,
                 panel_verdicts=None, panel_verdicts_error=None):
        self.manager = manager
        self.panel = panel
        self.panel_report = panel_report                  # saved-run interaction profile report (no model is run for it)
        self.panel_report_error = panel_report_error
        self.panel_verdicts = panel_verdicts              # verdict cards from saved inputs (no model is run for them)
        self.panel_verdicts_error = panel_verdicts_error
        self.static_dir = static_dir
        self._busy = threading.Lock()
        self.started = time.time()

    def health(self) -> dict:
        return {"mode": "live", "ready": self.manager.ready(), "uptime_seconds": round(time.time() - self.started, 1),
                "groups": self.manager.status(), "busy": self._busy.locked()}

    def load(self) -> tuple:
        """Start loading the models (idempotent: a second call while loading or loaded changes nothing)."""
        started = self.manager.start()
        return 200, {"started": bool(started), "health": self.health()}

    def predict(self, body) -> tuple:
        if not isinstance(body, dict):
            return 400, {"error": "bad_request", "reason": "JSON object expected"}
        names = [str(body.get("drug_a", "")).strip().lower(), str(body.get("drug_b", "")).strip().lower()]
        unknown = [n for n in names if n not in self.panel]
        if unknown:
            return 400, {"error": "unknown_drug", "reason": f"not in the panel: {unknown}"}
        if names[0] == names[1]:
            return 400, {"error": "same_drug", "reason": "choose two different drugs"}
        if not self.manager.ready():
            failed = {r: s["error"] for r, s in self.manager.status().items() if s["state"] == "failed"}
            return 503, {"error": "not_ready", "reason": "models are not ready", "failed": failed,
                         "groups": {r: s["state"] for r, s in self.manager.status().items()}}
        if not self._busy.acquire(blocking=False):
            return 409, {"error": "busy", "reason": "a prediction is already running"}
        try:
            started = time.time()
            drugs = [self.panel[n] for n in names]
            requests, slices = report.requests_for(drugs)
            outcomes = self.manager.call_all(requests)
            reports = report.build_report(drugs, slices, outcomes)
            return 200, {
                "request_id": uuid.uuid4().hex[:12], "mode": "live",
                "elapsed_seconds": round(time.time() - started, 3),
                "drugs": reports,
                "pair_note": "Model predictions for each selected drug. No pair-level interaction value is computed.",
            }
        finally:
            self._busy.release()


def make_handler(backend: Backend):
    class Handler(BaseHTTPRequestHandler):
        def _send(self, status, body):
            data = json.dumps(body, allow_nan=False).encode()
            self.send_response(status)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Access-Control-Allow-Origin", "*")
            self.end_headers()
            self.wfile.write(data)

        def do_OPTIONS(self):
            self.send_response(204)
            self.send_header("Access-Control-Allow-Origin", "*")
            self.send_header("Access-Control-Allow-Headers", "Content-Type")
            self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
            self.end_headers()

        def do_GET(self):
            if self.path == "/api/health":
                self._send(200, backend.health())
            elif self.path == "/api/panel":
                self._send(200, {"panel": panel_mod.public_panel(backend.panel)})
            elif self.path == "/api/panel_report":
                if backend.panel_report is None:
                    self._send(503, {"error": "panel_report_unavailable", "reason": backend.panel_report_error})
                else:
                    self._send(200, backend.panel_report)
            elif self.path == "/api/panel_verdicts":
                if backend.panel_verdicts is None:
                    self._send(503, {"error": "panel_verdicts_unavailable", "reason": backend.panel_verdicts_error})
                else:
                    self._send(200, backend.panel_verdicts)
            elif self.path.split("?", 1)[0] == "/api/pair_verdict":
                query = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query)
                a, b = (query.get("drug_a", [""])[0].lower(), query.get("drug_b", [""])[0].lower())
                if backend.panel_verdicts is None:
                    self._send(503, {"error": "panel_verdicts_unavailable", "reason": backend.panel_verdicts_error})
                elif a == b or a not in backend.panel or b not in backend.panel:
                    self._send(400, {"error": "bad_pair", "reason": "choose two different panel drugs"})
                else:
                    self._send(200, verdict.pair_verdict(backend.panel_verdicts, a, b))
            else:
                target = resolve_static(backend.static_dir, self.path.split("?", 1)[0])
                if target is None:
                    self._send(404, {"error": "not_found"})
                    return
                data = target.read_bytes()
                self.send_response(200)
                self.send_header("Content-Type", CONTENT_TYPES[target.suffix])
                self.send_header("Content-Length", str(len(data)))
                self.send_header("Cache-Control", "no-store")
                self.end_headers()
                self.wfile.write(data)

        def do_POST(self):
            if self.path == "/api/load":
                status, payload = backend.load()
                self._send(status, payload)
                return
            if self.path != "/api/predict":
                self._send(404, {"error": "not_found"})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                body = json.loads(self.rfile.read(length) or b"null")
            except (ValueError, json.JSONDecodeError):
                self._send(400, {"error": "bad_request", "reason": "invalid JSON"})
                return
            status, payload = backend.predict(body)
            self._send(status, payload)

        def log_message(self, fmt, *args):
            sys.stderr.write("[server] " + fmt % args + "\n")

    return Handler


def load_extension_scores(panel: dict):
    """Saved hERG and P-gp substrate scores. A failed load marks only that note unavailable (shown as unavailable, never negative);
    it does not take down the verdicts, which do not depend on either note."""
    out = []
    for label, loader in (("hERG", panel_ext.load_herg), ("P-gp substrate", panel_ext.load_pgpsub)):
        try:
            out.append(loader(panel))
        except (panel_report.ReportInputError, OSError, KeyError, ValueError) as exc:
            print(f"saved panel {label} scores unavailable: {type(exc).__name__}: {exc}", flush=True)
            out.append(verdict.UNAVAILABLE)
    return tuple(out)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args(argv)
    panel = panel_mod.load_panel()
    try:
        saved_report, report_error = panel_report.load(panel), None
    except (panel_report.ReportInputError, OSError, KeyError, ValueError) as exc:   # fail closed; inference is unaffected
        saved_report, report_error = None, f"{type(exc).__name__}: {exc}"
        print(f"saved panel report unavailable: {report_error}", flush=True)
    try:
        saved_verdicts, verdict_error = None, None
        if saved_report is None:
            raise panel_report.ReportInputError("the saved panel report is unavailable")
        herg, pgpsub = load_extension_scores(panel)
        saved_verdicts = verdict.build_all(saved_report, panel_heads.load(panel), panel_pk.load(panel), panel_pgp.load(panel),
                                           herg=herg, pgpsub=pgpsub)
    except (panel_report.ReportInputError, OSError, KeyError, ValueError) as exc:   # fail closed; inference is unaffected
        saved_verdicts, verdict_error = None, f"{type(exc).__name__}: {exc}"
        print(f"saved panel verdicts unavailable: {verdict_error}", flush=True)
    backend = Backend(Manager(), panel, panel_report=saved_report, panel_report_error=report_error,
                      panel_verdicts=saved_verdicts, panel_verdicts_error=verdict_error)
    server = ThreadingHTTPServer(("127.0.0.1", args.port), make_handler(backend))
    print(f"serving on http://127.0.0.1:{args.port} (models load when the page calls POST /api/load; see /api/health)", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        backend.manager.stop()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
