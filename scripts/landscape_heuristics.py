"""Landscape sweep with the heuristics: the cost and landscape-impact trade-off.

This repeats the Region A landscape sweep that was solved with Gurobi
(results/landscape_sweep/), using the savings heuristic and VNS from heuristics.py,
so it also covers Region B, where the exact model is too large to solve.

For each weight alpha the objective is the one in models/quota_steiner_landscape.mod:

    alpha * Cost + (1 - alpha) * Impact

    Cost   = cable costs c + turbine costs w                          (M EUR)
    Impact = cable impacts h + turbine-site scenicness s_turbine

The heuristics need only a price per cable and a price per vertex, so they run
unchanged on blended prices: cable alpha*c + (1-alpha)*h, turbine alpha*w + (1-alpha)*s.
alpha = 1 is the cost-only problem; alpha = 0 ignores money and minimises impact.

How AMPL is used: one AMPL session per region reads quota_steiner_landscape.mod, the
case's .dat and its _landscape.dat. The heuristics take their data from it. Each design
is fixed in the model with that alpha, solved by Gurobi, and checked by
export_and_validate with the weighted objective, so every result file reports cost and
impact separately, as the Gurobi sweep's files do.

Output, in results/landscape_heuristics/:
    <case>_<method>_alpha<a>_nodes.csv, _edges.csv, _summary.json, _solution.png,
    _turbines.csv                     one design per method and alpha; the maps of a
                                      region share one impact colour scale
    <case>_alpha_sweep.csv            every run in one table; for Region A also the
                                      Gurobi optimum for that alpha and the difference
    <case>_tradeoff.png               cost against impact for each method (and Gurobi)

Usage (from the repository root):
    .venv/bin/python scripts/landscape_heuristics.py regionA
    .venv/bin/python scripts/landscape_heuristics.py regionB --vns-time 30
    .venv/bin/python scripts/landscape_heuristics.py regionA --alphas 1 0.5 0
    .venv/bin/python scripts/landscape_heuristics.py regionB --summary-only   # redo table + plots
    .venv/bin/python scripts/landscape_heuristics.py regionA --publish        # copy to results/final
"""
from __future__ import annotations

import argparse
import json
import shutil
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from amplpy import AMPL

from heuristics import BASE, Savings, check_in_ampl, instance_from_ampl, run_vns

MODEL = BASE / "models" / "quota_steiner_landscape.mod"
OUT = BASE / "results" / "landscape_heuristics"
GUROBI_SWEEP = BASE / "results" / "landscape_sweep"      # the exact Region A sweep
ALPHAS = [1, 0.9, 0.75, 0.5, 0.25, 0.1, 0]               # the weights the Gurobi sweep used


def tag_for(case, method, alpha):
    return f"{case}_{method}_alpha{alpha:g}"


def load_landscape_ampl(case):
    """AMPL with the landscape model, the instance data and the landscape data."""
    ampl = AMPL()
    ampl.read(str(MODEL))
    ampl.read_data(str(BASE / "datasets" / case / f"{case}.dat"))
    ampl.read_data(str(BASE / "datasets" / case / f"{case}_landscape.dat"))
    return ampl


def impact_data(ampl, inst):
    """Cable impact matrix H (inf where there is no cable) and turbine scenicness s."""
    pos = {v: i for i, v in enumerate(inst.ids)}
    H = np.full_like(inst.C, np.inf)
    rows = np.array(ampl.get_parameter("h").get_values().to_list(), dtype=float)
    u = np.array([pos[int(a)] for a in rows[:, 0]])
    v = np.array([pos[int(b)] for b in rows[:, 1]])
    H[u, v] = H[v, u] = rows[:, 2]
    np.fill_diagonal(H, 0.0)
    s = np.zeros(inst.n)
    for vid, val in ampl.get_parameter("s_turbine").get_values().to_list():
        s[pos[int(vid)]] = val
    return H, s


def blended(inst, H, s, alpha):
    """The instance with every price replaced by alpha * money + (1 - alpha) * impact.
    Missing cables stay at inf (computed only where a cable exists, so alpha = 0 does not
    produce 0 * inf)."""
    has_cable = np.isfinite(inst.C)
    C = np.full_like(inst.C, np.inf)
    C[has_cable] = alpha * inst.C[has_cable] + (1 - alpha) * H[has_cable]
    return replace(inst, C=C, w=alpha * inst.w + (1 - alpha) * s)


def gurobi_result(case, alpha):
    """The exact sweep's result for this alpha, if it exists (Region A only)."""
    path = GUROBI_SWEEP / f"{case}_alpha{alpha:g}_summary.json"
    return json.loads(path.read_text()) if path.is_file() else None


def run_sweep(args):
    OUT.mkdir(parents=True, exist_ok=True)
    layout = BASE / "results" / f"{args.case}_layout.csv"       # reuse the cached map layout
    if layout.is_file() and not (OUT / layout.name).is_file():
        shutil.copy(layout, OUT / layout.name)

    t0 = time.perf_counter()
    ampl = load_landscape_ampl(args.case)
    base = instance_from_ampl(ampl, args.case)
    H, s = impact_data(ampl, base)
    print(f"{args.case}: {base.n} vertices, {len(base.P)} turbine sites, quota {base.Q} GWh; "
          f"data with landscape impacts loaded in {time.perf_counter() - t0:.1f} s")

    vns_time = args.vns_time or (30.0 if args.case == "regionB" else 10.0)
    for alpha in args.alphas:
        inst = blended(base, H, s, alpha)
        ampl.param["alpha"] = alpha
        for method in args.methods:
            tag = tag_for(args.case, method, alpha)
            print(f"\n=== {args.case}, alpha = {alpha:g}: {method} ===")
            if method == "savings":
                design = Savings(inst).run(time_limit=args.savings_time)
            else:
                design = run_vns(inst, vns_time, args.seeds)
            report = check_in_ampl(ampl, inst, design, tag, outdir=OUT, objective_name="Weighted",
                                   cost_weight=alpha, impact_weight=1 - alpha)
            if abs(report["objective"] - design["cost"]) > 1e-6 * max(1, abs(design["cost"])):
                raise ValueError(f"{tag}: AMPL objective {report['objective']} differs from the "
                                 f"heuristic's {design['cost']}")
            report.update(method=method, case=args.case, alpha=alpha, tag=tag,
                          heuristic_seconds=design["seconds"], details=design["details"])
            (OUT / f"{tag}_summary.json").write_text(json.dumps(report, indent=2, default=str))
            print(f"    cost {report['cost_million_EUR']:.4f} M EUR, impact "
                  f"{report['landscape_impact']:.4f}, objective {report['objective']:.4f}, "
                  f"valid {report['independently_validated']}, {design['seconds']:.1f} s")
    ampl.close()


def summarise(args):
    """One table of all runs, the maps on a shared impact scale and the trade-off plot."""
    rows = []
    for alpha in args.alphas:
        for method in args.methods:
            path = OUT / f"{tag_for(args.case, method, alpha)}_summary.json"
            if not path.is_file():
                continue
            r = json.loads(path.read_text())
            row = dict(alpha=alpha, method=method, cost_million_EUR=r["cost_million_EUR"],
                       landscape_impact=r["landscape_impact"], objective=r["objective"],
                       turbines=r["selected_turbines"], energy_GWh=r["energy_GWh"],
                       seconds=r["heuristic_seconds"], valid=r["independently_validated"])
            g = gurobi_result(args.case, alpha)
            if g is not None:
                row.update(gurobi_objective=g["objective"], gurobi_cost=g["cost_million_EUR"],
                           gurobi_impact=g["landscape_impact"],
                           objective_above_gurobi_pct=100 * (r["objective"] - g["objective"])
                           / g["objective"])
            rows.append(row)
    if not rows:
        print("No results to summarise.")
        return
    table = pd.DataFrame(rows)
    table.round(4).to_csv(OUT / f"{args.case}_alpha_sweep.csv", index=False)
    print(f"\n{table.round(4).to_string(index=False)}")
    print(f"\ntable saved to {(OUT / f'{args.case}_alpha_sweep.csv').relative_to(BASE)}")

    import matplotlib.pyplot as plt
    plt.switch_backend("Agg")
    from visualize_solution import load_s_turbine, plot_solution

    # One impact colour scale for every map of this region, so the maps can be compared.
    impact_max = max(load_s_turbine(args.case, BASE).values())
    for alpha in table.alpha.unique():
        for method in table[table.alpha == alpha].method:
            edges = pd.read_csv(OUT / f"{tag_for(args.case, method, alpha)}_edges.csv")
            impact_max = max(impact_max, edges["landscape_impact"].max())
    if args.plot:
        for row in table.itertuples():
            plot_solution(args.case, results_dir=OUT, tag=tag_for(args.case, row.method, row.alpha),
                          impact_max=impact_max)
            plt.close("all")

    fig, ax = plt.subplots(figsize=(8, 5.5))
    styles = {"savings": dict(marker="s", color="#1f77b4"), "vns": dict(marker="o", color="#d62728")}
    for method, group in table.groupby("method"):
        group = group.sort_values("alpha")
        ax.plot(group.cost_million_EUR, group.landscape_impact, label=f"{method} heuristic",
                linewidth=1.2, markersize=7, **styles.get(method, {}))
        for r in group.itertuples():
            ax.annotate(f"{r.alpha:g}", (r.cost_million_EUR, r.landscape_impact),
                        xytext=(5, 4), textcoords="offset points", fontsize=8,
                        color=styles.get(method, {}).get("color", "black"))
    if "gurobi_cost" in table:
        g = table.drop_duplicates("alpha").dropna(subset=["gurobi_cost"]).sort_values("alpha")
        ax.plot(g.gurobi_cost, g.gurobi_impact, label="Gurobi optimum", color="black",
                marker="x", linestyle="--", linewidth=1, markersize=8)
    ax.set_xlabel("Investment cost (M EUR)")
    ax.set_ylabel("Landscape impact")
    ax.set_title(f"{args.case}: cost against landscape impact (labels = alpha, the cost weight)")
    ax.grid(alpha=0.3)
    ax.legend()
    out = OUT / f"{args.case}_tradeoff.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"trade-off plot saved to {out.relative_to(BASE)}")


def publish():
    """Copy the results worth citing to results/final/landscape_heuristics/ and write a
    SUMMARY.md, laid out like the Gurobi sweep's results/final/landscape_sweep/:
    the sweep tables and trade-off plots at the top, the maps in maps/."""
    final = BASE / "results" / "final" / "landscape_heuristics"
    (final / "maps").mkdir(parents=True, exist_ok=True)
    lines = ["# Landscape sweep with the heuristics", "",
             "Cost against landscape impact for the savings heuristic and VNS "
             "(scripts/landscape_heuristics.py). Objective: alpha * Cost + (1 - alpha) * Impact, "
             "so alpha = 1 is cost only and alpha = 0 is impact only. Every design was fixed in "
             "models/quota_steiner_landscape.mod and checked by export_and_validate.", ""]
    for case in ("regionA", "regionB"):
        table_file = OUT / f"{case}_alpha_sweep.csv"
        if not table_file.is_file():
            continue
        shutil.copy(table_file, final / table_file.name)
        if (OUT / f"{case}_tradeoff.png").is_file():
            shutil.copy(OUT / f"{case}_tradeoff.png", final / f"{case}_tradeoff.png")
        for png in OUT.glob(f"{case}_*_alpha*_solution.png"):
            shutil.copy(png, final / "maps" / png.name)
        t = pd.read_csv(table_file)
        lines += [f"## {case}", "", f"Trade-off plot: `{case}_tradeoff.png`. "
                  f"Full table: `{table_file.name}`. Maps: `maps/{case}_<method>_alpha<a>_solution.png`.", ""]
        has_gurobi = "gurobi_objective" in t
        head = "| alpha | method | cost (M EUR) | impact | objective | turbines | seconds |"
        rule = "|---|---|---|---|---|---|---|"
        if has_gurobi:
            head += " Gurobi objective | above Gurobi |"
            rule += "---|---|"
        lines += [head, rule]
        for r in t.sort_values(["alpha", "method"], ascending=[False, True]).itertuples():
            row = (f"| {r.alpha:g} | {r.method} | {r.cost_million_EUR:.4f} | {r.landscape_impact:.4f} "
                   f"| {r.objective:.4f} | {r.turbines} | {r.seconds:.0f} |")
            if has_gurobi:
                row += f" {r.gurobi_objective:.4f} | {r.objective_above_gurobi_pct:+.3f}% |"
            lines.append(row)
        if has_gurobi:
            worst = t.objective_above_gurobi_pct.max()
            lines += ["", f"Largest gap to the Gurobi optimum over all runs: {worst:.3f}%."]
        if not t.valid.all():
            lines += ["", "**Some designs failed validation; see the valid column.**"]
        lines.append("")
    (final / "SUMMARY.md").write_text("\n".join(lines))
    print(f"published to {final.relative_to(BASE)}")
    return final


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case", choices=["regionA", "regionB"])
    ap.add_argument("--alphas", type=float, nargs="+", default=ALPHAS,
                    help="cost weights to run (default: the Gurobi sweep's 1 0.9 0.75 0.5 0.25 0.1 0)")
    ap.add_argument("--methods", nargs="+", choices=["savings", "vns"], default=["savings", "vns"])
    ap.add_argument("--vns-time", type=float, default=None,
                    help="VNS seconds per seed (default 10 Region A, 30 Region B)")
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3], help="VNS seeds")
    ap.add_argument("--savings-time", type=float, default=120.0,
                    help="savings: local-search limit per start, in seconds")
    ap.add_argument("--plot", action=argparse.BooleanOptionalAction, default=True,
                    help="draw a map for every run (default on)")
    ap.add_argument("--summary-only", action="store_true",
                    help="skip the runs; rebuild the table and plots from saved results")
    ap.add_argument("--publish", action="store_true",
                    help="only copy finished results of both regions to "
                         "results/final/landscape_heuristics/ and write SUMMARY.md")
    args = ap.parse_args()
    if args.publish:
        publish()
        return
    if not args.summary_only:
        run_sweep(args)
    summarise(args)


if __name__ == "__main__":
    main()
