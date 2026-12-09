"""Plot the problem data (no solution needed) to show the structure of an instance.

Figures written to results/final/instance/:
    <case>_1_site_map.png      every candidate site, junction and substation
    <case>_2_turbines.png      energy vs cost per site, and the energy quota
    <case>_3_connections.png   turbine value vs distance to the grid; cable costs
    <case>_4_landscape.png     Part B landscape data (if <case>_landscape.dat exists)

Node positions come from the cable-cost layout used by visualize_solution.py:
exact for turbines and junctions, approximate for substations.

Usage (from the repository root):
    python scripts/visualize_instance.py regionA
    python scripts/visualize_instance.py regionB
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from scipy.sparse.csgraph import csgraph_from_dense, shortest_path

from visualize_solution import (BASE, COLORS, _add_scale_bar, data_path, load_layout,
                                parse_dat)

LAYOUT_NOTE = ("Layout reconstructed from cable costs: exact for turbines and junctions, "
               "approximate for substations; orientation arbitrary")


def load_instance(case: str, base: Path = BASE) -> dict:
    """Instance data plus dense cost matrix and positions, indexed by node order."""
    inst = parse_dat(data_path(case, base))
    nodes = load_layout(case, base)
    V = list(inst["V"])
    idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    C = np.full((n, n), np.nan)
    E = inst["E"]
    a = np.array([idx[int(u)] for u in E[:, 0]])
    b = np.array([idx[int(v)] for v in E[:, 1]])
    C[a, b] = C[b, a] = E[:, 2]
    np.fill_diagonal(C, 0.0)
    nodes = nodes.set_index("node_id").loc[V].reset_index()
    # Cheapest cable route between nodes. Always a shortest path, even in a
    # complete graph: the costs break the triangle inequality, so a route
    # through other nodes can beat the direct cable.
    W = np.where(np.isnan(C), np.inf, C)
    np.fill_diagonal(W, np.inf)
    # null_value=inf keeps zero-cost cables as edges (dense zeros would be dropped).
    route = shortest_path(csgraph_from_dense(W, null_value=np.inf), method="D", directed=False)
    np.fill_diagonal(route, 0.0)
    return {"inst": inst, "nodes": nodes, "V": V, "idx": idx, "C": C, "route": route,
            "F": set(inst.get("F", [])), "P": list(inst.get("P", [])),
            "Q": float(inst.get("Q", 0.0)), "root": int(inst["r"])}


def load_landscape(case: str, data: dict, base: Path = BASE) -> dict | None:
    """Parse <case>_landscape.dat: h[u,v] (cable impact) and s_turbine[v]."""
    path = data_path(case, base).with_name(f"{case}_landscape.dat")
    if not path.is_file():
        return None
    n, idx = len(data["V"]), data["idx"]
    H = np.full((n, n), np.nan)
    s_turbine = {}
    for stmt in path.read_text().split(";"):
        if ":=" not in stmt:
            continue
        head, body = stmt.split(":=", 1)
        name = head.split()[-1]
        tok = np.array(body.split(), dtype=float)
        if name == "h":
            t = tok.reshape(-1, 3)
            a = np.array([idx[int(u)] for u in t[:, 0]])
            b = np.array([idx[int(v)] for v in t[:, 1]])
            H[a, b] = H[b, a] = t[:, 2]
        elif name == "s_turbine":
            t = tok.reshape(-1, 2)
            s_turbine = {int(k): float(v) for k, v in t}
    return {"H": H, "s_turbine": s_turbine, "path": path}


def turbine_table(data: dict) -> pd.DataFrame:
    """One row per candidate turbine with economics and grid distance."""
    inst, idx, C = data["inst"], data["idx"], data["route"]
    sub = [idx[f] for f in data["F"]]
    rows = []
    for p in data["P"]:
        i = idx[p]
        d = C[i, sub]
        rows.append({"node_id": p, "q_GWh": inst["q"][p], "w_MEUR": inst["w"].get(p, 0.0),
                     "nearest_sub": data["V"][sub[int(np.nanargmin(d))]],
                     "cable_to_sub_MEUR": float(np.nanmin(d))})
    t = pd.DataFrame(rows)
    t["cost_per_GWh"] = t.w_MEUR / t.q_GWh
    return t


def knn_edges(data: dict, k: int = 4) -> np.ndarray:
    """Each non-substation node's k cheapest links (a readable backbone of the
    complete graph). Returns unique (i, j) index pairs."""
    C = data["C"]
    keep = np.array([v not in data["F"] for v in data["V"]])
    ids = np.where(keep)[0]
    sub = C[np.ix_(ids, ids)].copy()
    np.fill_diagonal(sub, np.inf)
    sub[np.isnan(sub)] = np.inf
    nn = np.argsort(sub, axis=1)[:, :k]
    pairs = {tuple(sorted((ids[i], ids[j]))) for i in range(len(ids)) for j in nn[i]}
    return np.array(sorted(pairs))


def _emptiest_corner(nodes, avoid=("upper right",)) -> str:
    """Corner with the fewest turbines/substations, for the scale bar."""
    x = (nodes.x - nodes.x.min()) / (np.ptp(nodes.x) or 1)
    y = (nodes.y - nodes.y.min()) / (np.ptp(nodes.y) or 1)
    w = np.where(nodes.role == "junction", 0.05, 1.0)  # junction dots matter little
    boxes = {"lower left": (x < 0.25) & (y < 0.15), "lower right": (x > 0.75) & (y < 0.15),
             "upper left": (x < 0.25) & (y > 0.85), "upper right": (x > 0.75) & (y > 0.85)}
    score = {k: float(w[m].sum()) for k, m in boxes.items() if k not in avoid}
    return min(score, key=score.get)


def _style_map(ax, nodes, title, bar_loc="auto"):
    ax.set_aspect("equal", adjustable="datalim")
    ax.margins(0.04)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_title(title, fontsize=12)
    if bar_loc == "auto":
        bar_loc = _emptiest_corner(nodes)
    _add_scale_bar(ax, float(np.ptp(nodes.x)) or 1.0, bar_loc)


def _draw_substations(ax, nodes, root, labels=True):
    sub = nodes[nodes.role == "substation"]
    ax.scatter(sub.x, sub.y, s=150, marker="s", c=COLORS["substation"],
               edgecolors="black", linewidths=0.8, zorder=6)
    rt = sub[sub.node_id == root]
    ax.scatter(rt.x, rt.y, s=400, marker="s", facecolors="none",
               edgecolors="black", linewidths=1.8, zorder=6)
    if labels:
        for r in sub.itertuples():
            ax.annotate(str(r.node_id), (r.x, r.y), xytext=(6, 6), textcoords="offset points",
                        fontsize=8, zorder=7)


def _tsize(q, qmax):
    return 40 + 260 * np.asarray(q) / qmax


def plot_site_map(case, data, tt, out):
    nodes, root = data["nodes"], data["root"]
    pos = nodes[["x", "y"]].to_numpy()
    span = np.ptp(nodes.y) / (np.ptp(nodes.x) or 1)
    fig, ax = plt.subplots(figsize=(11, float(np.clip(9 * span, 4.5, 9)) + 1.2))

    seg = pos[knn_edges(data)]
    ax.add_collection(LineCollection(seg, colors="#e6e6e6", linewidths=0.6, zorder=0))
    j = nodes[nodes.role == "junction"]
    ax.scatter(j.x, j.y, s=8, c="#9a9a9a", zorder=1, linewidths=0)

    t = nodes.set_index("node_id").loc[tt.node_id]
    sc = ax.scatter(t.x, t.y, s=_tsize(tt.q_GWh, tt.q_GWh.max()), marker="^",
                    c=tt.cost_per_GWh, cmap="viridis_r", edgecolors="black",
                    linewidths=0.6, zorder=5)
    if len(tt) <= 40:
        for r, (x, y) in zip(tt.itertuples(), zip(t.x, t.y)):
            ax.annotate(str(r.node_id), (x, y), xytext=(5, 4), textcoords="offset points",
                        fontsize=7, zorder=7)
    _draw_substations(ax, nodes, root)
    cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.01)
    cb.set_label("Turbine cost per energy (M€ / GWh)", fontsize=9)

    legend = [
        Line2D([], [], marker="^", ls="", markersize=10, markerfacecolor="#3b9a7a",
               markeredgecolor="black", label=f"Candidate turbine ({len(tt)}; size ∝ GWh)"),
        Line2D([], [], marker="o", ls="", markersize=4, color="#9a9a9a",
               label=f"Junction ({(nodes.role == 'junction').sum()})"),
        Line2D([], [], marker="s", ls="", markersize=9, markerfacecolor=COLORS["substation"],
               markeredgecolor="black", label=f"Substation ({len(data['F'])}; outlined = root)"),
        Line2D([], [], color="#d0d0d0", lw=1,
               label="4 cheapest links per node (every pair can be linked)"),
    ]
    ax.legend(handles=legend, loc="upper right", fontsize=8, framealpha=0.9)
    _style_map(ax, nodes, f"{case}: all candidate sites "
               f"(quota {data['Q']:g} GWh of {tt.q_GWh.sum():.0f} GWh available)")
    ax.set_xlabel(LAYOUT_NOTE, fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def quota_analysis(tt: pd.DataFrame, Q: float) -> dict:
    """Simple bounds that ignore cables entirely."""
    by_q = tt.sort_values("q_GWh", ascending=False)
    min_count = int(np.searchsorted(by_q.q_GWh.cumsum().to_numpy(), Q) + 1)
    by_eff = tt.sort_values("cost_per_GWh")
    cum_q = by_eff.q_GWh.cumsum().to_numpy()
    k = int(np.searchsorted(cum_q, Q))  # turbines fully used before the quota
    prev_q = cum_q[k - 1] if k > 0 else 0.0
    frac_cost = by_eff.w_MEUR.iloc[:k].sum() + (Q - prev_q) * by_eff.cost_per_GWh.iloc[k]
    return {"min_turbines_by_energy": min_count,
            "turbine_cost_lower_bound": float(frac_cost),
            "cheapest_first_order": by_eff}


def plot_turbines(case, data, tt, qa, out, best_known=None):
    Q = data["Q"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))

    # Turbine cost w is nearly identical across sites, so energy q is what
    # separates them; show q per site, sorted, coloured by cost per GWh.
    srt = tt.sort_values("q_GWh", ascending=False).reset_index(drop=True)
    norm = plt.Normalize(tt.cost_per_GWh.min(), tt.cost_per_GWh.max())
    a1.bar(range(len(srt)), srt.q_GWh, color=plt.cm.viridis_r(norm(srt.cost_per_GWh)),
           edgecolor="black", linewidth=0.4)
    if len(srt) <= 40:
        a1.set_xticks(range(len(srt)), srt.node_id.astype(str), rotation=90, fontsize=7)
    else:
        a1.set_xticks([])
    a1.axhline(srt.q_GWh.mean(), color="#888888", lw=0.8, ls=":",
               label=f"Mean {srt.q_GWh.mean():.1f} GWh")
    a1.set_xlabel("Candidate turbine site (sorted by energy)")
    a1.set_ylabel("Annual energy q (GWh)")
    spread = (tt.w_MEUR.max() - tt.w_MEUR.min()) / tt.w_MEUR.mean()
    a1.set_title(f"Energy per site; turbine cost w is almost constant "
                 f"({tt.w_MEUR.min():.2f}–{tt.w_MEUR.max():.2f} M€, ±{spread / 2:.1%})",
                 fontsize=10)
    a1.legend(fontsize=8)
    sm = plt.cm.ScalarMappable(norm=norm, cmap="viridis_r")
    fig.colorbar(sm, ax=a1, fraction=0.04, pad=0.01).set_label("M€ / GWh", fontsize=8)

    order = qa["cheapest_first_order"]
    cum_q = np.concatenate([[0], order.q_GWh.cumsum()])
    cum_w = np.concatenate([[0], order.w_MEUR.cumsum()])
    a2.step(cum_q, cum_w, where="post", color="#1f4e79", lw=1.8,
            label="Turbines added cheapest per GWh first")
    a2.plot(cum_q, cum_w, "o", ms=3, color="#1f4e79")
    a2.axvline(Q, color=COLORS["substation"], lw=1.2, ls="--", label=f"Quota Q = {Q:g} GWh")
    lb = qa["turbine_cost_lower_bound"]
    a2.axhline(lb, color="#888888", lw=0.9, ls=":",
               label=f"Turbine-only lower bound ≈ {lb:.1f} M€")
    if best_known is not None:
        a2.axhline(best_known, color="#3b9a7a", lw=1.2,
                   label=f"Optimal total incl. cables = {best_known:.2f} M€")
    a2.set_xlabel("Cumulative energy (GWh)")
    a2.set_ylabel("Cumulative turbine cost (M€)")
    a2.set_title(f"Reaching the quota: at least {qa['min_turbines_by_energy']} turbines "
                 f"by energy alone", fontsize=11)
    a2.legend(fontsize=8, loc="upper left")
    a2.grid(alpha=0.3)
    fig.suptitle(f"{case}: turbine economics (cables ignored)", fontsize=13)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_connections(case, data, tt, out):
    C, F = data["C"], data["F"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))

    sc = a1.scatter(tt.cable_to_sub_MEUR, tt.cost_per_GWh, s=_tsize(tt.q_GWh, tt.q_GWh.max()),
                    c=tt.q_GWh, cmap="Blues", edgecolors="black", linewidths=0.5, zorder=3)
    if len(tt) <= 40:
        for r in tt.itertuples():
            a1.annotate(str(r.node_id), (r.cable_to_sub_MEUR, r.cost_per_GWh), xytext=(5, 3),
                        textcoords="offset points", fontsize=7)
    a1.set_xlabel("Cheapest cable route to the nearest substation (M€)")
    a1.set_ylabel("Turbine cost per energy (M€ / GWh)")
    a1.set_title("Cheap-but-far vs expensive-but-close\n"
                 "(lower left = attractive; cables can be shared, so far is not fatal)",
                 fontsize=10)
    a1.grid(alpha=0.3)
    fig.colorbar(sc, ax=a1, fraction=0.04, pad=0.01).set_label("q (GWh)", fontsize=8)

    iu = np.triu_indices(len(data["V"]), 1)
    is_f = np.array([v in F for v in data["V"]])
    real = ~(is_f[iu[0]] & is_f[iu[1]])
    costs = C[iu][real]
    costs = costs[np.isfinite(costs)]
    knn = knn_edges(data)
    local = C[knn[:, 0], knn[:, 1]]
    bins = np.linspace(0, costs.max(), 50)
    a2.hist(costs, bins=bins, color="#c9d6e3", label=f"All {len(costs):,} possible cables")
    a2.hist(local, bins=bins, color="#1f4e79",
            label=f"4 cheapest links per node ({len(local):,})")
    a2.set_yscale("log")
    a2.set_xlabel("Cable cost c (M€)")
    a2.set_ylabel("Number of cables (log scale)")
    a2.set_title("Cable cost distribution", fontsize=10)
    a2.legend(fontsize=8)
    fig.suptitle(f"{case}: connection costs", fontsize=13)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def plot_landscape(case, data, tt, land, out):
    nodes, C, H = data["nodes"], data["C"], land["H"]
    pos = nodes[["x", "y"]].to_numpy()
    span = np.ptp(nodes.y) / (np.ptp(nodes.x) or 1)
    h_fig = float(np.clip(6.2 * span, 3.5, 6.5)) + 1.0
    fig = plt.figure(figsize=(16, h_fig + 4.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[h_fig, 4.2], hspace=0.28, wspace=0.12)
    a1, a2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    a3, a4 = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])

    # Sensitivity along short links: h = length x sensitivity and c ∝ length.
    knn = knn_edges(data)
    c = C[knn[:, 0], knn[:, 1]]
    ok = c > 0
    sens = H[knn[ok, 0], knn[ok, 1]] / c[ok]
    lc = LineCollection(pos[knn[ok]], array=sens, cmap="YlOrRd",
                        linewidths=2.2 if len(nodes) < 400 else 0.9, zorder=1)
    a1.add_collection(lc)
    _draw_substations(a1, nodes, data["root"], labels=False)
    fig.colorbar(lc, ax=a1, fraction=0.035, pad=0.01).set_label(
        "Relative sensitivity h / c (per M€ of cable)", fontsize=8)
    _style_map(a1, nodes, "Landscape sensitivity along short cable routes")

    s = tt.node_id.map(land["s_turbine"])
    t = nodes.set_index("node_id").loc[tt.node_id]
    j = nodes[nodes.role == "junction"]
    a2.scatter(j.x, j.y, s=6, c="#c8c8c8", zorder=1, linewidths=0)
    sc = a2.scatter(t.x, t.y, s=_tsize(tt.q_GWh, tt.q_GWh.max()), marker="^", c=s,
                    cmap="YlOrRd", edgecolors="black", linewidths=0.6, zorder=5)
    if len(tt) <= 40:
        for r, x, y in zip(tt.itertuples(), t.x, t.y):
            a2.annotate(str(r.node_id), (x, y), xytext=(5, 4), textcoords="offset points",
                        fontsize=7, zorder=7)
    _draw_substations(a2, nodes, data["root"], labels=False)
    fig.colorbar(sc, ax=a2, fraction=0.035, pad=0.01).set_label(
        "Turbine landscape score s (higher = more impact)", fontsize=8)
    _style_map(a2, nodes, "Turbine landscape score (size ∝ GWh)")

    a3.scatter(tt.cost_per_GWh, s, s=_tsize(tt.q_GWh, tt.q_GWh.max()), c="#3b9a7a",
               edgecolors="black", linewidths=0.5, alpha=0.85)
    if len(tt) <= 40:
        for r, sv in zip(tt.itertuples(), s):
            a3.annotate(str(r.node_id), (r.cost_per_GWh, sv), xytext=(5, 3),
                        textcoords="offset points", fontsize=7)
    # Spearman = Pearson on ranks (avoids a scipy dependency).
    rho = pd.Series(tt.cost_per_GWh.to_numpy()).rank().corr(pd.Series(s.to_numpy()).rank())
    a3.set_xlabel("Turbine cost per energy (M€ / GWh)")
    a3.set_ylabel("Landscape score s")
    a3.set_title(f"Money vs landscape per site (Spearman ρ = {rho:.2f})", fontsize=10)
    a3.grid(alpha=0.3)

    iu = np.triu_indices(len(data["V"]), 1)
    cc, hh = C[iu], H[iu]
    m = np.isfinite(cc) & np.isfinite(hh) & (cc > 0)
    a4.hexbin(cc[m], hh[m], gridsize=60, bins="log", cmap="Greys", mincnt=1)
    a4.set_xlabel("Cable cost c (M€)")
    a4.set_ylabel("Cable landscape impact h")
    r = np.corrcoef(cc[m], hh[m])[0, 1]
    a4.set_title(f"Every possible cable: cost vs impact (Pearson r = {r:.2f})", fontsize=10)

    fig.suptitle(f"{case}: Part B landscape data ({land['path'].name})", fontsize=13)
    fig.text(0.5, 0.005, LAYOUT_NOTE, ha="center", fontsize=8)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)


def summary_text(case, data, tt, qa) -> str:
    n = len(data["V"])
    nj = (data["nodes"].role == "junction").sum()
    E = len(data["inst"]["E"])
    lines = [
        f"{case}: {n} nodes = {len(tt)} turbine sites + {nj} junctions + "
        f"{len(data['F'])} substations (root {data['root']})",
        f"  {E:,} possible cables ({'complete graph' if E == n * (n - 1) // 2 else 'sparse'})",
        f"  quota {data['Q']:g} GWh of {tt.q_GWh.sum():.1f} GWh available "
        f"({data['Q'] / tt.q_GWh.sum():.0%})",
        f"  needs at least {qa['min_turbines_by_energy']} turbines by energy alone",
        f"  turbine-only cost lower bound ≈ {qa['turbine_cost_lower_bound']:.2f} M€ (cables ignored)",
        f"  turbine cost per GWh: {tt.cost_per_GWh.min():.2f}–{tt.cost_per_GWh.max():.2f} M€",
        f"  cable to nearest substation: {tt.cable_to_sub_MEUR.min():.1f}–"
        f"{tt.cable_to_sub_MEUR.max():.1f} M€",
    ]
    return "\n".join(lines)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("case", help='"regionA", "regionB" or "tiny"')
    p.add_argument("--out-dir", type=Path, default=BASE / "results" / "final" / "instance")
    p.add_argument("--best-known", type=float, default=None,
                   help="optimal objective (M€) to mark on the quota plot")
    a = p.parse_args()
    plt.switch_backend("Agg")
    a.out_dir.mkdir(parents=True, exist_ok=True)

    data = load_instance(a.case)
    tt = turbine_table(data)
    qa = quota_analysis(tt, data["Q"])
    print(summary_text(a.case, data, tt, qa))

    outs = [a.out_dir / f"{a.case}_1_site_map.png", a.out_dir / f"{a.case}_2_turbines.png",
            a.out_dir / f"{a.case}_3_connections.png"]
    plot_site_map(a.case, data, tt, outs[0])
    plot_turbines(a.case, data, tt, qa, outs[1], a.best_known)
    plot_connections(a.case, data, tt, outs[2])
    land = load_landscape(a.case, data)
    if land is not None:
        outs.append(a.out_dir / f"{a.case}_4_landscape.png")
        plot_landscape(a.case, data, tt, land, outs[-1])
    (a.out_dir / f"{a.case}_summary.txt").write_text(summary_text(a.case, data, tt, qa) + "\n")
    for o in outs:
        print(f"[plot] saved {o}")


if __name__ == "__main__":
    main()
