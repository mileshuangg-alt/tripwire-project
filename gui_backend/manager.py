"""Supervises the model worker processes. One outstanding request per worker; fails closed."""
import json
import queue
import subprocess
import threading
import time

from . import config


class WorkerUnavailable(RuntimeError):
    """The worker is not ready (still loading, failed its load checks, or exited)."""


class WorkerHandle:
    def __init__(self, role: str, python: str = config.PYTHON, worker=config.WORKER, log_dir=config.LOG_DIR,
                 command=None):
        self.role = role
        self._command = command or [python, "-I", str(worker), role]
        self._log_dir = log_dir
        self.state = "not_started"      # not_started | loading | ready | failed
        self.error = None
        self.meta = {}
        self.last_progress = None
        self._proc = None
        self._lock = threading.Lock()
        self._pending = {}
        self._next_id = 0
        self._started = None

    def start(self) -> None:
        self._log_dir.mkdir(parents=True, exist_ok=True)
        log = open(self._log_dir / f"{self.role}.log", "ab")
        self._started = time.time()
        self.state = "loading"
        self._proc = subprocess.Popen(
            self._command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=log,
            text=True, bufsize=1,
        )
        threading.Thread(target=self._read, daemon=True, name=f"reader-{self.role}").start()

    def _fail(self, reason: str) -> None:
        self.state, self.error = "failed", reason
        for q in list(self._pending.values()):
            q.put({"ok": False, "error": reason})

    def _read(self) -> None:
        for line in self._proc.stdout:
            try:
                msg = json.loads(line)
            except json.JSONDecodeError:
                continue
            event = msg.get("event")
            if event == "ready":
                self.meta, self.state = msg.get("meta", {}), "ready"
            elif event == "load_failed":
                self._fail(msg.get("error", "load failed"))
            elif event == "progress":
                self.last_progress = msg.get("message")
            elif "id" in msg:
                q = self._pending.get(msg["id"])
                if q is not None:
                    q.put(msg)
        if self.state != "failed":
            self._fail(f"{self.role} worker exited")

    def call(self, smiles: list, timeout: float = 600.0) -> dict:
        with self._lock:
            if self.state != "ready":
                raise WorkerUnavailable(self.error or f"{self.role} is {self.state}")
            self._next_id += 1
            request_id = self._next_id
            q = queue.Queue()
            self._pending[request_id] = q
            try:
                self._proc.stdin.write(json.dumps({"id": request_id, "smiles": smiles}) + "\n")
                self._proc.stdin.flush()
                msg = q.get(timeout=timeout)
            except queue.Empty:
                raise WorkerUnavailable(f"{self.role} did not answer within {timeout:.0f} s")
            finally:
                self._pending.pop(request_id, None)
        if not msg.get("ok"):
            raise RuntimeError(msg.get("error", "worker error"))
        return msg["result"]

    def stop(self) -> None:
        if self._proc and self._proc.poll() is None:
            self._proc.terminate()

    def status(self) -> dict:
        return {
            "state": self.state, "error": self.error, "progress": self.last_progress, "meta": self.meta,
            "elapsed_load_seconds": round(time.time() - self._started, 1) if self._started else None,
        }


class Manager:
    ROLES = ("cyp_potency", "pxr_potency", "screen")

    def __init__(self, handles: dict = None):
        self.handles = handles or {role: WorkerHandle(role) for role in self.ROLES}

    def start(self) -> bool:
        """Start every worker that has not been started; returns True if anything was started. Idempotent."""
        started = False
        for handle in self.handles.values():
            if handle.state == "not_started":
                handle.start()
                started = True
        return started

    def stop(self) -> None:
        for handle in self.handles.values():
            handle.stop()

    def ready(self) -> bool:
        return all(h.state == "ready" for h in self.handles.values())

    def status(self) -> dict:
        return {role: h.status() for role, h in self.handles.items()}

    def call_all(self, requests: dict) -> dict:
        """requests: role -> list of SMILES. Runs the groups concurrently; each outcome is isolated."""
        outcomes = {}

        def run(role):
            try:
                outcomes[role] = {"ok": True, "result": self.handles[role].call(requests[role])}
            except Exception as exc:
                outcomes[role] = {"ok": False, "error": f"{type(exc).__name__}: {exc}"}

        threads = [threading.Thread(target=run, args=(role,)) for role in requests]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        return outcomes
