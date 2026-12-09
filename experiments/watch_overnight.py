"""Watch one long Gurobi run and send its progress to your phone through ntfy.

It reads the run's Gurobi log once a minute and works out which phase the solver
is in: presolve, the root LP relaxation (barrier iterations, with the LP's upper
and lower values), or branch and bound (incumbent, best bound, gap, nodes). It
also tracks the memory used by the run's processes, swap use and the power source.

Pushes, to the topic in ~/.windfarm_notify.json (the same one notify_server.py uses):
  - a status update every --every minutes;
  - straight away when the root LP finishes, when the first real lower bound
    appears, or when the bound improves by more than 1% of the incumbent;
  - an alert when memory passes its threshold, swap grows, or the Mac goes on battery;
  - a final message when the run ends, with the result or a warning that it
    stopped without Gurobi's final line (a crash or a kill).

Usage (from the repository root):
    .venv/bin/python experiments/watch_overnight.py --pid <run pid> \\
        --log results/regionB_vns_overnight_gurobi.log
"""
from __future__ import annotations

import argparse
import re
import subprocess
import time
from datetime import datetime
from pathlib import Path

from gurobi_log import parse_log
from notify_server import load_config, push_ntfy

# A barrier iteration line: iteration, primal objective, dual objective, three
# residuals, time. The primal value falls and the dual value rises towards the LP optimum.
BARRIER = re.compile(r"^\s*(\d+)\s+([-+]?\d\.\d+e[-+]\d+)\s+([-+]?\d\.\d+e[-+]\d+)"
                     r"\s+\S+\s+\S+\s+\S+\s+(\d+)s\s*$")


def run_processes(pid: int) -> list[int]:
    """The run's process and all its descendants (AMPL and the Gurobi solver)."""
    out = subprocess.run(["ps", "-axo", "pid=,ppid="], capture_output=True, text=True).stdout
    children: dict[int, list[int]] = {}
    for line in out.splitlines():
        p, pp = map(int, line.split())
        children.setdefault(pp, []).append(p)
    found, stack = [], [pid]
    while stack:
        p = stack.pop()
        found.append(p)
        stack.extend(children.get(p, []))
    return found


def alive(pid: int) -> bool:
    return subprocess.run(["ps", "-p", str(pid)], capture_output=True).returncode == 0


def memory_gb(pids: list[int]) -> float:
    """Resident memory of the given processes, in GB."""
    out = subprocess.run(["ps", "-o", "rss=", "-p", ",".join(map(str, pids))],
                         capture_output=True, text=True).stdout
    return sum(int(x) for x in out.split()) / 2**20


def swap_used_gb() -> float:
    out = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
    m = re.search(r"used = ([\d.]+)M", out)
    return float(m[1]) / 1024 if m else 0.0


def power() -> str:
    """'AC' or 'battery NN%'."""
    out = subprocess.run(["pmset", "-g", "batt"], capture_output=True, text=True).stdout
    if "AC Power" in out:
        return "AC"
    m = re.search(r"(\d+)%", out)
    return f"battery {m[1]}%" if m else "battery"


def solver_state(log: Path) -> dict:
    """Phase and latest numbers, read from the Gurobi log."""
    if not log.is_file():
        return {"phase": "waiting (heuristic running or AMPL building the model)"}
    text = log.read_text(errors="replace")
    state = {"phase": "starting"}
    if "Presolve" in text:
        state["phase"] = "presolve"
    if "Presolve time" in text or "Presolve: " in text:
        state["phase"] = "root LP (barrier)"
    barrier = [m for m in map(BARRIER.match, text.splitlines()) if m]
    if barrier:
        state["phase"] = "root LP (barrier)"         # also covers runs with presolve off
        it, primal, dual, t = barrier[-1].groups()
        state.update(barrier_iter=int(it), lp_upper=float(primal), lp_lower=float(dual),
                     barrier_time=int(t))
    progress, final = parse_log(log)
    if "root_bound" in final:
        state["root_bound"] = final["root_bound"]
    if not progress.empty:
        last = progress.iloc[-1]
        state.update(phase="branch and bound", incumbent=float(last.incumbent),
                     bound=float(last.bound), gap=float(last.gap), nodes=int(last.expl),
                     time=float(last.time_s))
    if "final_bound" in final:
        state.update(phase="finished", incumbent=final.get("final_incumbent"),
                     bound=final.get("final_bound"), gap=final.get("final_gap"),
                     stop_reason=final.get("stop_reason"))
    return state


def describe(state: dict) -> str:
    lines = [f"Phase: {state['phase']}"]
    if "barrier_iter" in state and state["phase"] == "root LP (barrier)":
        lines.append(f"Barrier iter {state['barrier_iter']} at {state['barrier_time']} s: "
                     f"LP between {state['lp_lower']:.3f} and {state['lp_upper']:.3f}")
    if state.get("bound") is not None and "incumbent" in state:
        gap = state.get("gap")
        gap_txt = f"{100 * gap:.2f}%" if gap == gap and gap is not None else "-"
        lines.append(f"Incumbent {state['incumbent']:.4f}, bound {state['bound']:.4f}, gap {gap_txt}")
    if "nodes" in state:
        lines.append(f"Nodes explored: {state['nodes']:,}")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--pid", type=int, required=True, help="process id of the run")
    ap.add_argument("--log", type=Path, required=True, help="the run's Gurobi log file")
    ap.add_argument("--every", type=float, default=30, help="minutes between status updates")
    ap.add_argument("--mem-alert", type=float, default=14, help="alert above this many GB")
    ap.add_argument("--swap-alert", type=float, default=2,
                    help="alert when swap grows this many GB above its level at the start")
    ap.add_argument("--name", default="Region B overnight run")
    args = ap.parse_args()

    cfg = load_config()
    start = time.time()

    def push(title, body, priority="default", tags=""):
        stamp = datetime.now().strftime("%H:%M")
        push_ntfy(cfg, f"{args.name}: {title}", f"[{stamp}] {body}", priority, tags)
        print(f"[{stamp}] {title}: {body}", flush=True)

    def resources():
        pids = run_processes(args.pid)
        return memory_gb(pids), swap_used_gb(), power()

    mem, swap, pw = resources()
    swap_start = swap
    push("started", f"Watching pid {args.pid}. Memory {mem:.1f} GB, swap {swap:.1f} GB, power {pw}.",
         tags="rocket")

    last_update = time.time()
    last_phase, peak_mem = None, mem
    reported_bound = None
    mem_alerted = swap_alerted = battery_alerted = False
    state = {}
    while alive(args.pid):
        state = solver_state(args.log)
        mem, swap, pw = resources()
        peak_mem = max(peak_mem, mem)
        res = f"Memory {mem:.1f} GB (peak {peak_mem:.1f}), swap {swap:.1f} GB, power {pw}"

        if state["phase"] != last_phase and last_phase is not None:
            push(f"now in {state['phase']}", describe(state) + "\n" + res)
        last_phase = state["phase"]

        bound = state.get("bound")
        if bound is not None and bound > 0 and state.get("incumbent"):
            if reported_bound is None:
                push("first lower bound", describe(state), "high", "tada")
                reported_bound = bound
            elif bound - reported_bound > 0.01 * state["incumbent"]:
                push("bound improved", describe(state), tags="chart_with_upwards_trend")
                reported_bound = bound

        if mem > args.mem_alert and not mem_alerted:
            push("memory high", res, "high", "warning")
            mem_alerted = True
        if swap > swap_start + args.swap_alert and not swap_alerted:
            push("swapping", res + "\nThe run may slow down a lot.", "high", "warning")
            swap_alerted = True
        if pw != "AC" and not battery_alerted:
            push("ON BATTERY", f"Plug in the charger. {res}", "urgent", "rotating_light")
            battery_alerted = True
        if pw == "AC":
            battery_alerted = False

        if time.time() - last_update >= args.every * 60:
            hours = (time.time() - start) / 3600
            push("status", f"{hours:.1f} h in.\n{describe(state)}\n{res}", "low")
            last_update = time.time()
        time.sleep(60)

    state = solver_state(args.log)
    hours = (time.time() - start) / 3600
    if state["phase"] == "finished":
        push("finished", f"{hours:.1f} h. {describe(state)}\nStop: {state.get('stop_reason')}. "
             f"Peak memory {peak_mem:.1f} GB.", "high", "white_check_mark")
    else:
        push("STOPPED without a result", f"{hours:.1f} h. The run ended before Gurobi's final "
             f"line (crash or kill). Last seen:\n{describe(state)}\nPeak memory {peak_mem:.1f} GB.",
             "urgent", "x")


if __name__ == "__main__":
    main()
