"""Small REST server that relays experiment events to your phone.

Endpoints
    POST /notify   {"title", "message", "priority": low|default|high|urgent, "tags"}
                   -> stored, and pushed to the phone through ntfy (https://ntfy.sh).
    POST /status   {...any fields...}  -> replaces the current run status (no push).
    GET  /status   current status as JSON
    GET  /events   recent events as JSON
    GET  /log      tail of the Gurobi log of the run in progress (plain text)
    GET  /         auto-refreshing status page (http://localhost:8765/ on this Mac)

The server listens on localhost only, so nothing is exposed to the network;
your phone receives updates through ntfy push notifications instead.

A watchdog pushes an alert when the runner has not reported for too long,
which catches a crashed or hung runner that cannot report its own failure.

Run:  python notify_server.py            (port 8765)
      python notify_server.py --test     (send one test notification and exit)
"""
from __future__ import annotations

import argparse
import html
import json
import re
import secrets
import threading
import time
import urllib.request
from collections import deque
from datetime import datetime
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

CONFIG_PATH = Path.home() / ".windfarm_notify.json"
EXPERIMENTS_ROOT = (Path(__file__).resolve().parent.parent / "results" / "experiments").resolve()
PORT = 8765
NTFY_PRIORITY = {"low": "2", "default": "3", "high": "4", "urgent": "5"}


TOPIC_RE = re.compile(r"^[-_A-Za-z0-9]{1,64}$")  # characters ntfy accepts in a topic


def load_config() -> dict:
    """Read (or create) the ntfy topic stored outside the repository."""
    if CONFIG_PATH.is_file():
        cfg = json.loads(CONFIG_PATH.read_text())
    else:
        cfg = {"ntfy_server": "https://ntfy.sh", "topic": f"windfarm-{secrets.token_hex(8)}"}
        CONFIG_PATH.write_text(json.dumps(cfg, indent=2))
        CONFIG_PATH.chmod(0o600)
    if not TOPIC_RE.match(cfg["topic"]):
        raise ValueError(f"Invalid ntfy topic {cfg['topic']!r} in {CONFIG_PATH}: "
                         "use only letters, digits, '-' and '_' (max 64).")
    return cfg


def push_ntfy(cfg: dict, title: str, message: str, priority: str = "default",
              tags: str = "") -> bool:
    url = f"{cfg['ntfy_server'].rstrip('/')}/{cfg['topic']}"
    req = urllib.request.Request(url, data=message.encode("utf-8"), method="POST")
    req.add_header("Title", title.encode("ascii", "replace").decode())
    req.add_header("Priority", NTFY_PRIORITY.get(priority, "3"))
    if tags:
        req.add_header("Tags", tags)
    try:
        with urllib.request.urlopen(req, timeout=10) as r:
            return r.status == 200
    except Exception as exc:  # network down: keep the event locally
        print(f"[notify] ntfy push failed: {exc}")
        return False


class State:
    def __init__(self, cfg: dict):
        self.cfg = cfg
        self.lock = threading.Lock()
        self.status: dict = {}
        self.status_time = 0.0
        self.events: deque = deque(maxlen=200)
        self.watchdog_fired = False

    def add_event(self, title, message, priority="default", tags="", push=True):
        ev = {"time": datetime.now().strftime("%Y-%m-%d %H:%M:%S"), "title": title,
              "message": message, "priority": priority}
        pushed = push_ntfy(self.cfg, title, message, priority, tags) if push else False
        ev["pushed"] = pushed
        with self.lock:
            self.events.appendleft(ev)
        print(f"[{ev['time']}] ({priority}) {title}: {message}")
        return ev


def make_handler(state: State):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *args):  # keep the console quiet
            pass

        def _send(self, code, body, ctype="application/json"):
            data = body.encode("utf-8") if isinstance(body, str) else body
            self.send_response(code)
            self.send_header("Content-Type", f"{ctype}; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.end_headers()
            self.wfile.write(data)

        def _local(self):
            return self.client_address[0] in ("127.0.0.1", "::1")

        def do_POST(self):
            if not self._local():
                return self._send(403, '{"error": "local only"}')
            length = int(self.headers.get("Content-Length", 0))
            try:
                payload = json.loads(self.rfile.read(length) or b"{}")
            except json.JSONDecodeError:
                return self._send(400, '{"error": "bad json"}')
            if self.path == "/notify":
                ev = state.add_event(payload.get("title", "Windfarm"),
                                     payload.get("message", ""),
                                     payload.get("priority", "default"),
                                     payload.get("tags", ""))
                return self._send(200, json.dumps(ev))
            if self.path == "/status":
                with state.lock:
                    state.status = payload
                    state.status_time = time.time()
                    state.watchdog_fired = False
                return self._send(200, '{"ok": true}')
            return self._send(404, '{"error": "not found"}')

        def do_GET(self):
            if self.path == "/status":
                with state.lock:
                    body = dict(state.status, seconds_since_update=round(time.time() - state.status_time))
                return self._send(200, json.dumps(body, indent=2))
            if self.path == "/events":
                with state.lock:
                    return self._send(200, json.dumps(list(state.events), indent=2))
            if self.path == "/log":
                return self._send(200, self._log_tail(), "text/plain")
            if self.path == "/":
                return self._send(200, self._page(), "text/html")
            return self._send(404, '{"error": "not found"}')

        def _log_tail(self, n=60):
            with state.lock:
                path = state.status.get("log_path")
            if not path:
                return "No run in progress."
            p = Path(path).resolve()
            if EXPERIMENTS_ROOT not in p.parents or not p.is_file():
                return "Log not available."
            lines = p.read_text(errors="replace").splitlines()
            return "\n".join(lines[-n:])

        def _page(self):
            with state.lock:
                st = dict(state.status)
                age = time.time() - state.status_time if state.status_time else None
                evs = list(state.events)[:40]
            rows = "".join(
                f"<tr class='{e['priority']}'><td>{e['time'][11:]}</td>"
                f"<td><b>{html.escape(e['title'])}</b><br>{html.escape(e['message'])}</td></tr>"
                for e in evs)
            status = "".join(f"<tr><td>{html.escape(str(k))}</td><td>{html.escape(str(v))}</td></tr>"
                             for k, v in st.items() if k != "log_path")
            age_txt = "never" if age is None else f"{age:.0f} s ago"
            log = html.escape(self._log_tail(25))
            return f"""<!doctype html><html><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="refresh" content="30"><title>Windfarm runs</title>
<style>
:root{{--bg:#fff;--fg:#1a1a1a;--mut:#666;--line:#ddd;--hi:#fff4e5;--ur:#fde8e8;--code:#f5f5f5}}
@media (prefers-color-scheme:dark){{:root{{--bg:#151515;--fg:#eee;--mut:#999;--line:#333;--hi:#3a2c12;--ur:#3d1717;--code:#202020}}}}
body{{font-family:-apple-system,system-ui,sans-serif;margin:0 auto;padding:16px;max-width:760px;background:var(--bg);color:var(--fg)}}
h1{{font-size:1.2rem}} h2{{font-size:1rem;margin-top:1.4rem}}
table{{border-collapse:collapse;width:100%;font-size:.9rem}} td{{border-bottom:1px solid var(--line);padding:6px 4px;vertical-align:top}}
tr.high td{{background:var(--hi)}} tr.urgent td{{background:var(--ur)}} .mut{{color:var(--mut);font-size:.85rem}}
pre{{background:var(--code);padding:8px;overflow-x:auto;font-size:.72rem}}
</style></head><body>
<h1>Windfarm experiment runner</h1><p class="mut">Last runner update: {age_txt} · refreshes every 30 s</p>
<h2>Status</h2><table>{status or "<tr><td>No status yet</td></tr>"}</table>
<h2>Current Gurobi log (tail)</h2><pre>{log}</pre>
<h2>Events</h2><table>{rows or "<tr><td>No events yet</td></tr>"}</table>
</body></html>"""

    return Handler


def watchdog(state: State, check_every=60):
    """Alert once if a running study stops reporting."""
    while True:
        time.sleep(check_every)
        with state.lock:
            st, last, fired = dict(state.status), state.status_time, state.watchdog_fired
        if not st or st.get("state") != "running" or fired:
            continue
        limit = float(st.get("expected_silence_s", 1800))
        silent = time.time() - last
        if silent > limit:
            with state.lock:
                state.watchdog_fired = True
            state.add_event("Runner silent",
                            f"No update for {silent/60:.0f} min (expected at most "
                            f"{limit/60:.0f}). It may have crashed or the Mac slept. "
                            f"Last run: {st.get('current_run', '?')}",
                            "urgent", "warning")


def main():
    p = argparse.ArgumentParser(description="Windfarm notification server")
    p.add_argument("--port", type=int, default=PORT)
    p.add_argument("--test", action="store_true", help="send a test push and exit")
    a = p.parse_args()
    cfg = load_config()
    if a.test:
        ok = push_ntfy(cfg, "Windfarm notifier test",
                       "If you can read this, phone notifications work.", "default", "white_check_mark")
        print("sent" if ok else "FAILED", "to topic", cfg["topic"])
        return
    state = State(cfg)
    threading.Thread(target=watchdog, args=(state,), daemon=True).start()
    srv = ThreadingHTTPServer(("127.0.0.1", a.port), make_handler(state))
    print(f"[notify] ntfy topic: {cfg['topic']}  (subscribe to it in the ntfy phone app)")
    print(f"[notify] status page: http://localhost:{a.port}/")
    state.add_event("Notifier started", f"Pushing to ntfy topic {cfg['topic']}", "low", push=False)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass


if __name__ == "__main__":
    main()
