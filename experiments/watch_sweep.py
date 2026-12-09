"""Follow the heuristic landscape sweep and send its progress to your phone through ntfy.

It reads the output of scripts/landscape_heuristics.py, one log per region, once a
minute and pushes (to the topic in ~/.windfarm_notify.json):
  - one message per finished weight alpha, with both methods' cost and impact;
  - an urgent alert if a log shows a Python error;
  - when the last region has finished: runs `landscape_heuristics.py --publish`, which
    copies the results to results/final/landscape_heuristics/ and writes SUMMARY.md,
    then sends a final message with the main numbers;
  - an alert if no sweep process is left running but the last log never finished.

Usage (from the repository root):
    nohup .venv/bin/python experiments/watch_sweep.py <regionA log> <regionB log> &
"""
from __future__ import annotations

import re
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

from notify_server import load_config, push_ntfy

ROOT = Path(__file__).resolve().parent.parent
RUN = re.compile(r"^=== (\w+), alpha = ([\d.]+): (\w+) ===")
RESULT = re.compile(r"^    cost ([\d.]+) M EUR, impact ([\d.]+), objective ([\d.]+), valid (\w+)")
FINISHED = "trade-off plot saved"


def results(log: Path):
    """[(case, alpha, method, cost, impact, objective, valid)] for each finished run."""
    if not log.is_file():
        return []
    out, current = [], None
    for line in log.read_text(errors="replace").splitlines():
        if (m := RUN.match(line)):
            current = m.groups()
        elif (m := RESULT.match(line)) and current:
            out.append((*current, float(m[1]), float(m[2]), float(m[3]), m[4] == "True"))
    return out


def sweep_running() -> bool:
    return subprocess.run(["pgrep", "-f", "landscape_heuristics.py"],
                          capture_output=True).returncode == 0


def main():
    logs = [Path(p) for p in sys.argv[1:]]
    cfg = load_config()

    def push(title, body, priority="default", tags=""):
        stamp = datetime.now().strftime("%H:%M")
        push_ntfy(cfg, f"Landscape sweep: {title}", f"[{stamp}] {body}", priority, tags)
        print(f"[{stamp}] {title}: {body}", flush=True)

    push("watching", "Heuristic landscape sweep, Region A then Region B. One message per "
         "weight; a summary when everything is done.", "low", "eyes")
    reported, errors_seen, idle_minutes = set(), set(), 0
    while True:
        for log in logs:
            done = results(log)
            by_alpha = {}
            for case, alpha, method, cost, impact, obj, valid in done:
                by_alpha.setdefault((case, alpha), []).append((method, cost, impact, obj, valid))
            for (case, alpha), runs in by_alpha.items():
                if len(runs) == 2 and (case, alpha) not in reported:
                    body = "\n".join(f"{m}: cost {c:.3f}, impact {i:.3f}, objective {o:.3f}"
                                     + ("" if v else " (NOT VALID)") for m, c, i, o, v in runs)
                    push(f"{case} alpha {alpha} done", body, "low")
                    reported.add((case, alpha))
            if log.is_file() and "Traceback" in log.read_text(errors="replace") and log not in errors_seen:
                tail = "\n".join(log.read_text(errors="replace").splitlines()[-4:])
                push(f"ERROR in {log.name}", tail, "urgent", "x")
                errors_seen.add(log)

        last = logs[-1]
        if last.is_file() and FINISHED in last.read_text(errors="replace"):
            break
        idle_minutes = 0 if sweep_running() else idle_minutes + 1
        if idle_minutes >= 3:
            push("STOPPED early", "No sweep process is running and the last region never "
                 "finished. Check the logs.", "urgent", "x")
            return
        time.sleep(60)

    publish = subprocess.run([str(ROOT / ".venv/bin/python"), "scripts/landscape_heuristics.py",
                              "regionA", "--publish"], cwd=ROOT, capture_output=True, text=True)
    summary = ROOT / "results" / "final" / "landscape_heuristics" / "SUMMARY.md"
    lines = []
    for log in logs:
        runs = results(log)
        if not runs:
            continue
        case = runs[0][0]
        best = {}
        for _, alpha, method, cost, impact, obj, valid in runs:
            best.setdefault(alpha, []).append((obj, method, cost, impact))
        a1 = min(best.get("1", [(float("nan"), "-", float("nan"), float("nan"))]))
        a0 = min(best.get("0", [(float("nan"), "-", float("nan"), float("nan"))]))
        lines.append(f"{case}: alpha 1 cost {a1[2]:.3f} / impact {a1[3]:.3f}; "
                     f"alpha 0 cost {a0[2]:.3f} / impact {a0[3]:.3f}")
    ok = publish.returncode == 0 and summary.is_file()
    push("all done" if ok else "done, but publishing failed",
         "\n".join(lines) + ("\nResults organised in results/final/landscape_heuristics/ "
                             "(SUMMARY.md, tables, trade-off plots, maps)." if ok
                             else f"\n{publish.stderr[-300:]}"),
         "high" if ok else "urgent", "white_check_mark" if ok else "x")


if __name__ == "__main__":
    main()
