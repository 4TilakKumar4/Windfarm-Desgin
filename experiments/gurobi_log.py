"""Parse a Gurobi log file into a progress time series and final statistics.

Works on plain or gzip-compressed logs (Gurobi 12-14 node-log format):

    Expl Unexpl |  Obj  Depth IntInf | Incumbent    BestBd   Gap | It/Node Time
H    0     0                      54.9494028   46.88514  14.7%     -   13s
     0     0   46.88514    0  137   54.94940   46.88514  14.7%     -   15s
"""
from __future__ import annotations

import gzip
import math
import re
from pathlib import Path

import pandas as pd

_NUM = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
# Node-log line: optional marker, Expl, Unexpl, ..., Incumbent, BestBd, Gap, It/Node, Time
_NODE = re.compile(
    rf"^(?P<mark>[H*]?)\s*(?P<expl>\d+)\s+(?P<unexpl>\d+)\s+.*?"
    rf"(?P<inc>{_NUM}|-)\s+(?P<bd>{_NUM})\s+(?P<gap>{_NUM}%|-)\s+(?P<itn>{_NUM}|-)\s+(?P<t>\d+)s\s*$")
_ROOT = re.compile(rf"Root relaxation: objective ({_NUM}), (\d+) iterations, ({_NUM}) seconds")
_HEUR = re.compile(rf"Found heuristic solution: objective ({_NUM})")
_EXPLORED = re.compile(
    rf"Explored (\d+) nodes \((\d+) simplex iterations\) in ({_NUM}) seconds \(({_NUM}) work units\)")
_BEST = re.compile(rf"Best objective ({_NUM}|-), best bound ({_NUM}|-), gap ({_NUM}%|-)")
_THREADS = re.compile(r"Thread count was (\d+) \(of (\d+) available processors\)")
_SIZE = re.compile(r"Optimize a model with (\d+) rows, (\d+) columns and (\d+) nonzeros")
_PRESOLVED = re.compile(r"Presolved: (\d+) rows, (\d+) columns, (\d+) nonzeros")
_SEED = re.compile(r"Set parameter Seed to value (\d+)")
_STOP = {
    "Time limit reached": "time_limit",
    "Interrupt request received": "interrupted",
    "Optimal solution found": "optimal",
    "Memory limit reached": "memory_limit",
    "Work limit reached": "work_limit",
    "Solution limit reached": "solution_limit",
    "Model is infeasible": "infeasible",
}


def _f(x: str):
    if x in (None, "-"):
        return math.nan
    return float(x.rstrip("%"))


def read_text(path) -> str:
    path = Path(path)
    if path.suffix == ".gz":
        with gzip.open(path, "rt", errors="replace") as fh:
            return fh.read()
    return path.read_text(errors="replace")


def parse_log(path) -> tuple[pd.DataFrame, dict]:
    """Return (progress, final).

    progress: one row per node-log line with columns
        time_s, incumbent, bound, gap (fraction), expl, unexpl, new_incumbent
    final: dict of end-of-run statistics parsed from the log.
    """
    text = read_text(path)
    rows, final = [], {"stop_reason": None, "heuristic_before_bb": []}
    in_nodelog = False
    for line in text.splitlines():
        if "Expl Unexpl" in line:
            in_nodelog = True
            continue
        if in_nodelog:
            m = _NODE.match(line)
            if m:
                inc, bd = _f(m["inc"]), _f(m["bd"])
                gap = _f(m["gap"]) / 100 if m["gap"] != "-" else math.nan
                rows.append({"time_s": float(m["t"]), "incumbent": inc, "bound": bd,
                             "gap": gap, "expl": int(m["expl"]), "unexpl": int(m["unexpl"]),
                             "new_incumbent": m["mark"] in ("H", "*")})
                continue
        if (m := _ROOT.search(line)):
            final["root_bound"] = float(m[1])
            final["root_lp_seconds"] = float(m[3])
        elif (m := _HEUR.search(line)) and not in_nodelog:
            final["heuristic_before_bb"].append(float(m[1]))
        elif (m := _EXPLORED.search(line)):
            final.update(nodes=int(m[1]), simplex_iterations=int(m[2]),
                         gurobi_runtime_s=float(m[3]), work_units=float(m[4]))
        elif (m := _BEST.search(line)):
            final.update(final_incumbent=_f(m[1]), final_bound=_f(m[2]),
                         final_gap=_f(m[3]) / 100 if m[3] != "-" else math.nan)
        elif (m := _THREADS.search(line)):
            final.update(threads_used=int(m[1]), threads_available=int(m[2]))
        elif (m := _SIZE.search(line)):
            final.update(rows=int(m[1]), cols=int(m[2]), nonzeros=int(m[3]))
        elif (m := _PRESOLVED.search(line)):
            final.update(presolved_rows=int(m[1]), presolved_cols=int(m[2]),
                         presolved_nonzeros=int(m[3]))
        elif (m := _SEED.search(line)):
            final["seed"] = int(m[1])
        else:
            for key, reason in _STOP.items():
                if line.strip().startswith(key):
                    final["stop_reason"] = reason

    progress = pd.DataFrame(rows, columns=["time_s", "incumbent", "bound", "gap", "expl",
                                           "unexpl", "new_incumbent"])
    if not progress.empty:
        # Append the final state at the true end time so curves reach the limit.
        end_t = final.get("gurobi_runtime_s")
        if end_t is not None and end_t > progress["time_s"].iloc[-1]:
            progress.loc[len(progress)] = {
                "time_s": end_t, "incumbent": final.get("final_incumbent", math.nan),
                "bound": final.get("final_bound", math.nan), "gap": final.get("final_gap", math.nan),
                "expl": final.get("nodes", progress["expl"].iloc[-1]),
                "unexpl": progress["unexpl"].iloc[-1], "new_incumbent": False}
    return progress, final


def metrics_from_progress(progress: pd.DataFrame, final: dict, best_known: float | None = None,
                          checkpoints=(60, 300, 600, 900), gap_targets=(0.10, 0.075, 0.05)) -> dict:
    """Derived metrics for one run. `best_known` enables primal gap/integral."""
    out: dict = {}
    if progress.empty:
        return out
    p = progress.sort_values("time_s")
    has_inc = p["incumbent"].notna()
    out["time_first_feasible_s"] = float(p.loc[has_inc, "time_s"].iloc[0]) if has_inc.any() else math.nan
    final_inc = final.get("final_incumbent", p["incumbent"].iloc[-1])
    hit = p[(p["incumbent"] - final_inc).abs() <= 1e-6 * max(1, abs(final_inc))]
    out["time_best_incumbent_s"] = float(hit["time_s"].iloc[0]) if len(hit) else math.nan
    solved = final.get("stop_reason") == "optimal"
    for t in checkpoints:
        before = p[p["time_s"] <= t]
        # A run that proved optimality early keeps its final state afterwards;
        # a run that stopped early for any other reason has no value at t.
        if before.empty or (p["time_s"].iloc[-1] < t * 0.98 and not solved):
            out[f"gap_at_{t}s"] = out[f"bound_at_{t}s"] = math.nan
        else:
            out[f"gap_at_{t}s"] = float(before["gap"].iloc[-1])
            out[f"bound_at_{t}s"] = float(before["bound"].iloc[-1])
    for g in gap_targets:
        reached = p[p["gap"] <= g]
        out[f"time_to_gap_{g:g}_s"] = float(reached["time_s"].iloc[0]) if len(reached) else math.nan
    if best_known is not None and has_inc.any():
        # Primal gap per step function; primal integral = area under it over time.
        t = p["time_s"].to_numpy()
        inc = p["incumbent"].to_numpy()
        pg = []
        for v in inc:
            if math.isnan(v):
                pg.append(1.0)
            elif max(abs(v), abs(best_known)) == 0:
                pg.append(0.0)
            else:
                pg.append(abs(v - best_known) / max(abs(v), abs(best_known)))
        area = sum(pg[i] * (t[i + 1] - t[i]) for i in range(len(t) - 1))
        out["primal_integral"] = float(area + (pg[0] * t[0]))
        out["final_primal_gap"] = float(pg[-1])
    return out


if __name__ == "__main__":
    import sys
    prog, fin = parse_log(sys.argv[1])
    print(prog.tail(10).to_string())
    print({k: v for k, v in fin.items() if k != "heuristic_before_bb"})
