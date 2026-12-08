"""Run a solver-settings study unattended, one Gurobi run at a time.

    python run_experiments.py configs/night1_mipfocus.json           # run the study
    python run_experiments.py configs/night1_mipfocus.json --dry-run # print the plan
    python run_experiments.py configs/night1_mipfocus.json --watch   # follow live Gurobi logs

Each run is stored in results/experiments/<study>/<config>/seed_<k>/:
    run.json        settings, final metrics, Gurobi message, wall vs. awake time
    progress.csv    parsed convergence curve
    gurobi.log.gz   compressed raw log (plain gurobi.log while the run is live)
Distinct designs are stored once in solutions/<hash>.csv.

Re-running the same command skips runs that already finished, so a crash or
power cut only loses the run in progress. Runs are ordered seed by seed, with
the config order rotated per seed, so a study cut short stays balanced.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import traceback
import urllib.request
from datetime import datetime, timedelta
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent                                   # repository root
sys.path.insert(0, str(BASE / "scripts"))
sys.path.insert(0, str(HERE))

import pandas as pd                                  # noqa: E402
from gurobi_log import parse_log                     # noqa: E402

NOTIFY_URL = "http://127.0.0.1:8765"
NOTIFY_ENABLED = True  # set from the study config ("notify": false for test runs)


def _post(path: str, payload: dict) -> bool:
    req = urllib.request.Request(NOTIFY_URL + path, data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"}, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=5):
            return True
    except Exception:
        return False


def notify(title: str, message: str, priority: str = "default", tags: str = ""):
    print(f"[{datetime.now():%H:%M:%S}] ({priority}) {title}: {message}", flush=True)
    if not NOTIFY_ENABLED:
        return
    if _post("/notify", {"title": title, "message": message, "priority": priority, "tags": tags}):
        return
    try:  # server not running: push straight to ntfy
        from notify_server import load_config, push_ntfy
        push_ntfy(load_config(), title, message, priority, tags)
    except Exception as exc:
        print(f"[notify] could not deliver notification: {exc}", flush=True)


def report_status(status: dict, status_file: Path):
    status = dict(status, updated=datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
    status_file.write_text(json.dumps(status, indent=2))
    _post("/status", status)


class MemorySampler:
    """Track peak resident memory of Gurobi processes.

    Sampling runs in a separate shell process, not a Python thread: amplpy
    holds the GIL during solve(), so a thread would never get to sample.
    """

    SCRIPT = ("while true; do ps -axo rss=,comm= | "
              "awk 'tolower($0) ~ /gurobi/ {s+=$1} END {print s+0}'; sleep %s; done")

    def __init__(self, every: float = 3.0):
        self.every, self.peak_mb, self._proc = every, 0.0, None

    def start(self):
        self._proc = subprocess.Popen(["/bin/sh", "-c", self.SCRIPT % self.every],
                                      stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)

    def stop(self):
        if self._proc is None:
            return
        self._proc.terminate()
        try:
            out, _ = self._proc.communicate(timeout=5)
        except subprocess.TimeoutExpired:
            self._proc.kill()
            out, _ = self._proc.communicate()
        self._proc = None
        kb = [int(x) for x in out.split() if x.isdigit()]
        if kb:
            self.peak_mb = max(self.peak_mb, max(kb) / 1024)


def data_file(case: str) -> Path:
    return BASE / "datasets" / case / f"{case}.dat"


def plan_runs(cfg: dict) -> list[tuple[int, str]]:
    names = list(cfg["configs"])
    runs = []
    for i, seed in enumerate(cfg["seeds"]):
        k = i % len(names)
        for name in names[k:] + names[:k]:
            runs.append((seed, name))
    return runs


def run_dir(study_dir: Path, name: str, seed: int) -> Path:
    return study_dir / name / f"seed_{seed}"


def time_limit(cfg: dict, name: str) -> int:
    """Per-setting time limit (`time_limits`), falling back to `time_limit`."""
    return int(cfg.get("time_limits", {}).get(name, cfg["time_limit"]))


def is_done(d: Path, limit: float | None = None) -> bool:
    """A run is done if it completed and either proved optimality or already
    ran with at least `limit` seconds (so raising a limit re-runs only the
    runs that were stopped by the old one)."""
    f = d / "run.json"
    if not f.is_file():
        return False
    try:
        rec = json.loads(f.read_text())
    except json.JSONDecodeError:
        return False
    if rec.get("state") != "complete":
        return False
    if limit is None or rec.get("stop_reason") == "optimal":
        return True
    return float(rec.get("time_limit", 0)) >= limit


def solve_one(cfg: dict, name: str, seed: int, d: Path, study_dir: Path,
              status: dict, status_file: Path) -> dict:
    from amplpy import AMPL
    from project_helpers import export_and_validate

    d.mkdir(parents=True, exist_ok=True)
    log_path = d / "gurobi.log"
    for stale in (log_path, d / "gurobi.log.gz"):
        stale.unlink(missing_ok=True)

    options = " ".join([cfg["base_options"], cfg["configs"][name],
                        f"timelim={time_limit(cfg, name)}", f"threads={cfg['threads']}",
                        f"seed={seed}", f'logfile="{log_path}"'])  # quoted: path has spaces
    rec = {"study": cfg["study"], "case": cfg["case"], "config": name, "seed": seed,
           "time_limit": time_limit(cfg, name), "threads": cfg["threads"],
           "solver_options": options, "started": datetime.now().isoformat(timespec="seconds"),
           "state": "running"}
    (d / "run.json").write_text(json.dumps(rec, indent=2))
    report_status(dict(status, current_run=f"{name} / seed {seed}", log_path=str(log_path),
                       run_started=rec["started"]), status_file)

    ampl = AMPL()
    mem = MemorySampler()
    try:
        t_load = time.perf_counter()
        ampl.read(str(BASE / "models" / "quota_steiner.mod"))
        ampl.read_data(str(data_file(cfg["case"])))
        ampl.option["solver"] = "gurobi"
        ampl.option["gurobi_options"] = options
        rec["model_load_s"] = time.perf_counter() - t_load

        mem.start()
        wall0, awake0 = time.time(), time.perf_counter()
        ampl.solve(verbose=False)
        rec["wall_solve_s"] = time.time() - wall0          # counts time asleep
        rec["awake_solve_s"] = time.perf_counter() - awake0  # pauses while asleep (macOS)
        mem.stop()
        rec["peak_gurobi_mb"] = round(mem.peak_mb, 1)
        rec["solve_result"] = ampl.get_value("solve_result")
        rec["solve_message"] = ampl.get_value("solve_message")

        # Independent feasibility check (writes to a temp folder we discard).
        with tempfile.TemporaryDirectory() as tmp:
            report = export_and_validate(ampl, tmp, "run")
            edges = pd.read_csv(Path(tmp) / "run_edges.csv")
        rec["validated"] = report["independently_validated"]
        rec["energy_GWh"] = report["energy_GWh"]
        rec["selected_turbines"] = report["selected_turbines"]
        rec["ampl_objective"] = report["objective_million_EUR"]
        rec["ampl_bound"] = report["best_bound"]
        rec["ampl_gap"] = report["relative_gap"]

        # Fingerprint the design (normalise each edge before sorting so the
        # same edge set always gives the same hash); store each design once.
        key = ";".join(f"{u}-{v}" for u, v in
                       sorted((min(int(a), int(b)), max(int(a), int(b)))
                              for a, b in zip(edges.u, edges.v)))
        h = hashlib.sha1(key.encode()).hexdigest()[:12]
        rec["solution_hash"] = h
        sol_dir = study_dir / "solutions"
        sol_dir.mkdir(exist_ok=True)
        if not (sol_dir / f"{h}.csv").is_file():
            edges.to_csv(sol_dir / f"{h}.csv", index=False)
    except Exception:
        rec["state"] = "error"
        (d / "run.json").write_text(json.dumps(rec, indent=2))
        raise
    finally:
        mem.stop()
        ampl.close()

    try:
        progress, final = parse_log(log_path)
        progress.to_csv(d / "progress.csv", index=False)
        final.pop("heuristic_before_bb", None)
        rec.update(final)
        with open(log_path, "rb") as src, gzip.open(d / "gurobi.log.gz", "wb") as dst:
            shutil.copyfileobj(src, dst)
        log_path.unlink()
    except Exception:
        rec["state"] = "error"
        (d / "run.json").write_text(json.dumps(rec, indent=2))
        raise
    rec["finished"] = datetime.now().isoformat(timespec="seconds")
    rec["state"] = "complete"
    (d / "run.json").write_text(json.dumps(rec, indent=2))
    return rec


def collect(study_dir: Path) -> pd.DataFrame:
    """Write runs.csv with every finished run (errors and the live run excluded)."""
    rows = []
    for f in sorted(study_dir.glob("*/seed_*/run.json")):
        try:
            rec = json.loads(f.read_text())
        except json.JSONDecodeError:
            continue
        if rec.get("state") == "complete":
            rows.append(rec)
    df = pd.DataFrame(rows)
    if not df.empty:
        df.to_csv(study_dir / "runs.csv", index=False)
    return df


def _fmt(x, spec: str, missing: str = "n/a") -> str:
    """Format a number that may be missing or NaN without raising."""
    try:
        if x is None or (isinstance(x, float) and math.isnan(x)):
            return missing
        return format(x, spec)
    except (TypeError, ValueError):
        return missing


def _limits_text(cfg: dict) -> str:
    """e.g. 'mipfocus3 up to 30 min, others up to 16 min'."""
    special = cfg.get("time_limits", {})
    parts = [f"{n} up to {t // 60} min" for n, t in special.items()]
    parts.append(f"{'others' if special else 'each'} up to {cfg['time_limit'] // 60} min")
    return ", ".join(parts)


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
        return True
    except (ProcessLookupError, PermissionError):
        return False


def _acquire_lock(study_dir: Path) -> Path:
    """Refuse to start if another runner is already working on this study."""
    lock = study_dir / "runner.lock"
    if lock.is_file():
        try:
            pid = int(lock.read_text().strip())
        except ValueError:
            pid = -1
        if pid > 0 and pid != os.getpid() and _pid_alive(pid):
            sys.exit(f"Another runner (PID {pid}) is already running this study. "
                     f"Stop it first: kill {pid}")
    lock.write_text(str(os.getpid()))
    return lock


def _deadline(study_dir: Path, hours: float) -> datetime:
    """Keep the original hard stop when a study is resumed the same night."""
    f = study_dir / "deadline.txt"
    now = datetime.now()
    if f.is_file():
        try:
            saved = datetime.fromisoformat(f.read_text().strip())
            if saved > now:
                return saved
        except ValueError:
            pass
    deadline = now + timedelta(hours=hours)
    f.write_text(deadline.isoformat(timespec="seconds"))
    return deadline


def run_study(cfg: dict, dry_run: bool = False):
    study_dir = BASE / "results" / "experiments" / cfg["study"]
    study_dir.mkdir(parents=True, exist_ok=True)
    status_file = study_dir / "status.json"

    runs = plan_runs(cfg)
    todo = [(s, n) for s, n in runs
            if not is_done(run_dir(study_dir, n, s), time_limit(cfg, n))]
    overhead = cfg.get("overhead_s", 30)
    per_run = {n: time_limit(cfg, n) + overhead for n in cfg["configs"]}
    worst = sum(per_run[n] for _, n in todo)
    if dry_run:
        print(f"Study {cfg['study']}: {len(runs)} runs planned, {len(todo)} to do, "
              f"at most {worst / 3600:.1f} h")
        for s, n in todo:
            print(f"  seed {s:>2}  {n}  ({time_limit(cfg, n)} s)")
        return

    lock = _acquire_lock(study_dir)
    (study_dir / "study_config.json").write_text(json.dumps(cfg, indent=2))
    deadline = _deadline(study_dir, cfg["deadline_hours"])
    eta = datetime.now() + timedelta(seconds=worst)
    finish = (f"ETA {eta:%a %H:%M}" if eta <= deadline else
              f"more runs than fit; runs until the hard stop")
    print(f"Study {cfg['study']}: {len(runs)} runs planned, {len(todo)} to do "
          f"({_limits_text(cfg)}), {finish}, hard stop {deadline:%a %H:%M}")
    try:
        _study_loop(cfg, study_dir, status_file, runs, todo, per_run, deadline, eta)
    finally:
        lock.unlink(missing_ok=True)


def _study_loop(cfg, study_dir, status_file, runs, todo, per_run, deadline, eta):

    status = {"state": "running", "study": cfg["study"], "total_runs": len(runs),
              "expected_silence_s": max(per_run.values()) + 900}
    notify("Study started",
           f"{cfg['study']}: {len(todo)} runs queued ({_limits_text(cfg)}). "
           f"{'ETA ' + format(eta, '%H:%M') if eta <= deadline else 'Runs until'} "
           f"hard stop {deadline:%H:%M}.", "default", "rocket")

    consecutive_errors, completed = 0, 0
    for i, (seed, name) in enumerate(todo, 1):
        if datetime.now() + timedelta(seconds=per_run[name]) > deadline:
            notify("Deadline reached",
                   f"Stopped before run {i}/{len(todo)} to respect the "
                   f"{cfg['deadline_hours']} h limit. {completed} runs finished.", "high", "hourglass")
            break
        d = run_dir(study_dir, name, seed)
        status.update(done_runs=sum(is_done(run_dir(study_dir, n, s), time_limit(cfg, n))
                                    for s, n in runs),
                      run_index=f"{i}/{len(todo)}")
        try:
            rec = solve_one(cfg, name, seed, d, study_dir, status, status_file)
            consecutive_errors = 0
            completed += 1
        except Exception as exc:
            consecutive_errors += 1
            err = "".join(traceback.format_exception_only(type(exc), exc)).strip()
            d.mkdir(parents=True, exist_ok=True)
            (d / "error.txt").write_text(traceback.format_exc())
            notify("Run failed", f"{name} seed {seed}: {err[:300]}", "high", "x")
            if consecutive_errors >= 3:
                notify("Study aborted", "3 runs failed in a row. Check error.txt files.",
                       "urgent", "rotating_light")
                status["state"] = "aborted"
                report_status(status, status_file)
                return
            continue

        msg = (f"{name} seed {seed}: gap {_fmt(rec.get('final_gap'), '.2%')}, "
               f"obj {_fmt(rec.get('final_incumbent'), '.3f')}, "
               f"{rec.get('nodes', '?')} nodes, {_fmt(rec.get('peak_gurobi_mb'), '.0f')} MB")
        # Problems that need attention.
        slept = rec.get("wall_solve_s", 0) - rec.get("awake_solve_s", 0)
        if slept > 30:
            notify("Mac slept during a run",
                   f"{name} seed {seed}: {slept / 60:.1f} min asleep; timings are unreliable. "
                   f"Keep the lid open and the charger connected.", "urgent", "warning")
        if rec.get("stop_reason") not in ("time_limit", "optimal"):
            notify("Unexpected stop", f"{msg}. Reason: {rec.get('stop_reason')} / "
                   f"{rec.get('solve_message', '')[:120]}", "high", "warning")
        if not rec.get("validated", False):
            notify("Validation failed", msg, "high", "warning")
        free_gb = shutil.disk_usage(study_dir).free / 1e9
        if free_gb < 5:
            notify("Low disk space", f"{free_gb:.1f} GB free", "high", "floppy_disk")
        # Routine progress: silent notification.
        notify(f"Run {i}/{len(todo)} done", msg, "low")
        df = collect(study_dir)
        if all(is_done(run_dir(study_dir, n, seed), time_limit(cfg, n)) for n in cfg["configs"]):
            sols = df["solution_hash"].nunique() if "solution_hash" in df else 0
            notify(f"Seed {seed} complete",
                   f"All {len(cfg['configs'])} settings done for seed {seed}. "
                   f"{len(df)}/{len(runs)} runs stored, {sols} distinct design(s).",
                   "default", "bar_chart")

    df = collect(study_dir)
    status.update(state="finished", done_runs=len(df), current_run=None, log_path=None)
    report_status(status, status_file)
    summary = "none"
    if not df.empty and "final_gap" in df:
        med = df.groupby("config")["final_gap"].median().sort_values()
        summary = " | ".join(f"{k}: {_fmt(v, '.2%')}" for k, v in med.items())
    notify("Study finished", f"{len(df)} runs. Median final gap: {summary}", "high", "tada")


def watch(cfg: dict):
    status_file = BASE / "results" / "experiments" / cfg["study"] / "status.json"
    current, fh = None, None
    print(f"Watching {status_file} (Ctrl+C to stop)")
    try:
        while True:
            path = None
            if status_file.is_file():
                try:
                    st = json.loads(status_file.read_text())
                    path = st.get("log_path")
                except json.JSONDecodeError:
                    pass
            if path != current:
                if fh:
                    fh.close()
                    fh = None
                current = path
                if path:
                    print(f"\n{'=' * 78}\n {st.get('current_run')}  ({st.get('run_index', '')})"
                          f"   {path}\n{'=' * 78}", flush=True)
                elif st.get("state") in ("finished", "aborted", "stopped", "crashed"):
                    print(f"\nStudy {st['state']}.")
                    return
            if current and fh is None and Path(current).is_file():
                fh = open(current, errors="replace")
            if fh:
                line = fh.readline()
                if line:
                    print(line, end="", flush=True)
                    continue
            time.sleep(1)
    except KeyboardInterrupt:
        pass


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("config", type=Path, help="study config JSON")
    p.add_argument("--dry-run", action="store_true", help="print the run plan and exit")
    p.add_argument("--watch", action="store_true", help="follow the live Gurobi log")
    a = p.parse_args()
    cfg = json.loads(a.config.read_text())
    global NOTIFY_ENABLED
    NOTIFY_ENABLED = cfg.get("notify", True)
    if a.watch:
        return watch(cfg)

    def _on_sigterm(signum, frame):  # `kill`/`pkill` should still notify
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, _on_sigterm)
    try:
        run_study(cfg, a.dry_run)
    except KeyboardInterrupt:
        _mark_ended(cfg, "stopped")
        notify("Study stopped", "Stopped by Ctrl+C or kill. Re-run to resume.", "high", "stop_sign")
        raise
    except Exception as exc:
        _mark_ended(cfg, "crashed")
        notify("Runner crashed", f"{type(exc).__name__}: {str(exc)[:300]}", "urgent", "rotating_light")
        raise


def _mark_ended(cfg: dict, state: str):
    """Record that the study ended so --watch exits and the watchdog stays quiet."""
    status_file = BASE / "results" / "experiments" / cfg["study"] / "status.json"
    try:
        st = json.loads(status_file.read_text()) if status_file.is_file() else {}
    except json.JSONDecodeError:
        st = {}
    st.update(state=state, current_run=None, log_path=None)
    try:
        report_status(st, status_file)
    except OSError:
        pass


if __name__ == "__main__":
    main()
