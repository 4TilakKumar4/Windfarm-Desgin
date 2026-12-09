"""Exact cost / landscape-impact Pareto front with the epsilon-constraint method.

The landscape sweep (results/landscape_sweep/) minimises alpha*C + (1-alpha)*L. A
weighted sum only reaches *supported* Pareto designs, the ones on the convex hull of the
front: a design in a non-convex dent of the front is optimal for no alpha at all. The
epsilon-constraint method finds every non-dominated design:

    min C(x,z)   s.t.  L(x,z) <= eps,  plus every constraint of the landscape model

    C(x,z) = sum_e c_e x_e + sum_v w_v z_v        L(x,z) = sum_e h_e x_e + sum_{v in P} s_v z_v

Each point: C* = min C s.t. L <= eps, which gives the point (C*, L*). Then
eps = L* - delta and repeat, from eps = inf (the cost-only design with the least
impact) until the model is infeasible (beyond the impact-only design). With an exact
solver and delta below the smallest impact difference between two designs, this lists
the whole front.

Weakly dominated points: if two designs had the same cost, stage 1 could return the one
with more impact. --lexicographic adds a stage 2 (min L s.t. L <= eps, C <= C*) to rule
that out, but with real-valued costs exact ties practically never occur, and stage 2 is
slow: the tight cost cap gives a weak relaxation (Region A, point 1: still 20% gap after
3 min). By default stage 2 is skipped and any dominated point is dropped in the summary.

Model: models/quota_steiner_landscape.mod unchanged; this script adds the two caps
    ImpactCap: Impact <= eps        CostCap: Cost <= cost_cap
and uses its Weighted objective with alpha = 1 (stage 1, = Cost) and alpha = 0 (stage 2,
= Impact). Every point is checked by export_and_validate.

Output, in results/pareto_epsilon/:
    <case>_pareto<k>_{nodes,edges}.csv, _summary.json, .log    one design per point
    <case>_pareto_front.csv           all points, with "supported" (on the convex hull,
                                      so a weighted sum can find it) and the marginal
                                      price of impact, dC/dL, to the previous point
    <case>_pareto_front.png           the front, the weighted-sum designs on top

Usage (from the repository root):
    .venv/bin/python scripts/pareto_epsilon.py regionA
    .venv/bin/python scripts/pareto_epsilon.py regionA --delta 0.01 --time 600
    .venv/bin/python scripts/pareto_epsilon.py regionA --summary-only
"""
from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd
from amplpy import AMPL

from project_helpers import export_and_validate

BASE = Path(__file__).resolve().parent.parent
MODEL = BASE / "models" / "quota_steiner_landscape.mod"
OUT = BASE / "results" / "pareto_epsilon"
WEIGHTED_SWEEP = BASE / "results" / "landscape_sweep"       # the Gurobi weighted-sum sweep


def load(case):
    ampl = AMPL()
    ampl.read(str(MODEL))
    ampl.read_data(str(BASE / "datasets" / case / f"{case}.dat"))
    ampl.read_data(str(BASE / "datasets" / case / f"{case}_landscape.dat"))
    ampl.eval("""
        param eps default Infinity;
        param cost_cap default Infinity;
        subject to ImpactCap: Impact <= eps;
        subject to CostCap:   Cost   <= cost_cap;
    """)
    ampl.option["solver"] = "gurobi"
    ampl.option["solver_msg"] = 0
    return ampl


def solve(ampl, alpha, log_file, args):
    """Solve the Weighted objective with this alpha; return (result, seconds)."""
    ampl.param["alpha"] = alpha
    ampl.option["gurobi_options"] = (
        f"mip:bestbound=1 mip:start=1 mipgap={args.mipgap} threads={args.threads} "
        f"timelim={args.time} outlev=1 logfile={log_file}")
    ampl.solve()
    return ampl.get_value("solve_result"), float(ampl.get_value("_solve_elapsed_time"))


def run(args):
    OUT.mkdir(parents=True, exist_ok=True)
    ampl = load(args.case)
    eps, k = float("inf"), 0
    t_start = time.perf_counter()
    while k < args.max_points:
        k += 1
        tag = f"{args.case}_pareto{k:02d}"
        log_file = OUT / f"{tag}.log"
        log_file.unlink(missing_ok=True)
        ampl.param["eps"] = eps if eps != float("inf") else 1e20
        ampl.param["cost_cap"] = 1e20
        res1, t1 = solve(ampl, 1.0, log_file, args)                # stage 1: min Cost
        if res1 == "infeasible":
            print(f"eps = {eps:.4f}: infeasible, the front is complete")
            log_file.unlink(missing_ok=True)
            break
        if res1 != "solved":
            print(f"eps = {eps:.4f}: stage 1 ended '{res1}' (time limit?); the point is "
                  f"not proven optimal")
        cost1 = float(ampl.get_value("Cost"))
        if args.lexicographic:
            # Stage 2: least impact among designs within this cost (a hair of slack for
            # numerical tolerance of the stage-1 solution).
            ampl.param["cost_cap"] = cost1 + 1e-7 * max(1.0, abs(cost1))
            res2, t2 = solve(ampl, 0.0, log_file, args)
            report = export_and_validate(ampl, OUT, tag, objective_name="Weighted",
                                         cost_weight=0.0, impact_weight=1.0)
        else:
            res2, t2 = "skipped", 0.0
            report = export_and_validate(ampl, OUT, tag, objective_name="Weighted",
                                         cost_weight=1.0, impact_weight=0.0)
        report.update(point=k, eps=None if eps == float("inf") else eps,
                      stage1_status=res1, stage2_status=res2, stage1_seconds=t1,
                      stage2_seconds=t2, stage1_cost=cost1)
        (OUT / f"{tag}_summary.json").write_text(json.dumps(report, indent=2))
        C, L = report["cost_million_EUR"], report["landscape_impact"]
        print(f"point {k:2d}: eps {eps:9.4f} -> cost {C:.4f} M EUR, impact {L:.4f}, "
              f"{report['selected_turbines']} turbines, {t1:.0f}+{t2:.0f} s "
              f"[{res1}/{res2}], total {time.perf_counter() - t_start:.0f} s", flush=True)
        eps = L - args.delta
    else:
        print(f"stopped after --max-points {args.max_points}; the front may be incomplete")
    ampl.close()


def lower_hull(points):
    """Indices of the points on the lower-left convex hull (cost ascending)."""
    hull = []
    for i in sorted(range(len(points)), key=lambda i: points[i]):
        while len(hull) >= 2:
            (x1, y1), (x2, y2), (x3, y3) = points[hull[-2]], points[hull[-1]], points[i]
            if (x2 - x1) * (y3 - y1) - (y2 - y1) * (x3 - x1) <= 1e-9:   # not a left turn
                hull.pop()
            else:
                break
        hull.append(i)
    return set(hull)


def summarise(args):
    rows = []
    for path in sorted(OUT.glob(f"{args.case}_pareto[0-9][0-9]_summary.json")):
        r = json.loads(path.read_text())
        rows.append(dict(point=r["point"], cost_million_EUR=r["cost_million_EUR"],
                         landscape_impact=r["landscape_impact"],
                         turbines=r["selected_turbines"], energy_GWh=r["energy_GWh"],
                         eps=r["eps"], proven=(r["stage1_status"] == "solved" and
                                               r["stage2_status"] in ("solved", "skipped")),
                         seconds=r["stage1_seconds"] + r["stage2_seconds"]))
    if not rows:
        print("no points to summarise")
        return
    front = pd.DataFrame(rows).sort_values(["cost_million_EUR", "landscape_impact"])
    # Drop dominated points (possible only with cost ties when stage 2 is skipped).
    keep, best_L = [], float("inf")
    for r in front.itertuples():
        if r.landscape_impact < best_L - 1e-9:
            keep.append(r.Index)
            best_L = r.landscape_impact
    if len(keep) < len(front):
        print(f"dropped {len(front) - len(keep)} dominated point(s)")
    front = front.loc[keep].reset_index(drop=True)
    pts = list(zip(front.cost_million_EUR, front.landscape_impact))
    hull = lower_hull(pts)
    front["supported"] = [i in hull for i in range(len(front))]
    dC = front.cost_million_EUR.diff()
    dL = -front.landscape_impact.diff()
    front["eur_per_impact_unit"] = dC / dL          # M EUR paid per unit of impact removed
    # Weighted-sum designs, for comparison.
    ws = []
    for p in WEIGHTED_SWEEP.glob(f"{args.case}_alpha*_summary.json"):
        r = json.loads(p.read_text())
        ws.append((r["cost_weight"], r["cost_million_EUR"], r["landscape_impact"]))
    ws = pd.DataFrame(ws, columns=["alpha", "cost", "impact"]).sort_values("alpha")
    if len(ws):
        found = [any(abs(c - a) < 1e-4 and abs(l - b) < 1e-4 for a, b in pts)
                 for c, l in zip(ws.cost, ws.impact)]
        front["found_by_weighted_sum"] = [
            any(abs(c - a) < 1e-4 and abs(l - b) < 1e-4 for c, l in zip(ws.cost, ws.impact))
            for a, b in pts]
        print(f"weighted-sum designs on this front: {sum(found)} of {len(ws)} "
              f"({ws.drop_duplicates(['cost', 'impact']).shape[0]} distinct)")
    front.round(4).to_csv(OUT / f"{args.case}_pareto_front.csv", index=False)
    print(front.round(4).to_string(index=False))

    import matplotlib.pyplot as plt
    plt.switch_backend("Agg")
    fig, ax = plt.subplots(figsize=(8, 5.5))
    ax.step(front.cost_million_EUR, front.landscape_impact, where="post", color="#bbbbbb",
            linewidth=1, zorder=1, label="dominated region boundary")
    sup, uns = front[front.supported], front[~front.supported]
    ax.plot(sup.cost_million_EUR, sup.landscape_impact, "-", color="#1f77b4", linewidth=1,
            zorder=2)
    ax.scatter(sup.cost_million_EUR, sup.landscape_impact, s=45, color="#1f77b4", zorder=3,
               label=f"supported Pareto design ({len(sup)})")
    ax.scatter(uns.cost_million_EUR, uns.landscape_impact, s=45, facecolor="white",
               edgecolor="#d62728", linewidth=1.5, zorder=3,
               label=f"unsupported Pareto design ({len(uns)}): no alpha finds it")
    if len(ws):
        ax.scatter(ws.cost, ws.impact, marker="x", s=70, color="black", zorder=4,
                   label="weighted-sum sweep (labels = alpha)")
        for (c, l), g in ws.groupby(["cost", "impact"]):
            ax.annotate(", ".join(f"{a:g}" for a in g.alpha), (c, l), xytext=(6, 4),
                        textcoords="offset points", fontsize=8)
    ax.set_xlabel("Investment cost C (M EUR)")
    ax.set_ylabel("Landscape impact L")
    ax.set_title(f"{args.case}: exact Pareto front (epsilon-constraint), {len(front)} designs")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)
    out = OUT / f"{args.case}_pareto_front.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"plot saved to {out.relative_to(BASE)}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("case", choices=["regionA", "regionB"])
    ap.add_argument("--delta", type=float, default=0.5,
                    help="impact step below the last point (default 0.5; Region A has near-ties 0.01 apart, so 1e-3 gives hundreds of points)")
    ap.add_argument("--time", type=float, default=600, help="Gurobi seconds per stage")
    ap.add_argument("--mipgap", type=float, default=1e-6)
    ap.add_argument("--threads", type=int, default=11)
    ap.add_argument("--max-points", type=int, default=80)
    ap.add_argument("--lexicographic", action="store_true",
                    help="add stage 2 (min impact at the stage-1 cost) to every point; slow")
    ap.add_argument("--summary-only", action="store_true")
    args = ap.parse_args()
    if not args.summary_only:
        run(args)
    summarise(args)


if __name__ == "__main__":
    main()
