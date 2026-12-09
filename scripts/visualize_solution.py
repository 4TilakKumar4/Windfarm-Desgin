"""Plot a solved wind-farm network (selected turbines, junctions and cables).

The data files contain no coordinates, only pairwise cable costs. Cable cost is
proportional to cable length, so node positions are reconstructed with classical
multidimensional scaling (MDS). The artificial zero-cost links between fixed
substations are not physical distances, so substations are left out of the MDS
step and placed afterwards by least-squares trilateration. The resulting map is
correct up to rotation, reflection and scale.

Each map is saved with a table of its selected turbines, <tag>_turbines.csv
(energy, cost, cost per GWh and cable neighbours). Maps with more than 30
selected vertices, such as Region B, are drawn without labels; the table gives
the turbine IDs instead.

Landscape-model result files (with a landscape_impact column, written by
export_and_validate with impact weights) are detected automatically: cables and
turbines are then coloured by landscape impact on one shared scale, and the side
panel reports cost and impact separately.

Usage (from the repository root):
    python scripts/visualize_solution.py regionA
    python scripts/visualize_solution.py tiny --show
    python scripts/visualize_solution.py regionA --tag regionA_alpha0.5   # landscape-model run
    python scripts/visualize_solution.py regionA --tag regionA_alpha0.5 --impact-max 16

From the notebook:
    from visualize_solution import plot_solution
    plot_solution(CASE)
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap, Normalize
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1.anchored_artists import AnchoredSizeBar

BASE = Path(__file__).resolve().parent.parent  # repository root

COLORS = {
    "cable": "#1f4e79",
    "grid": "#7f7f7f",
    "junction_bg": "#d9d9d9",
    "junction_sel": "#404040",
    "candidate": "#bfbfbf",
    "substation": "#c00000",
}

# Same hue family as the landscape plots in visualize_instance.py; the palest
# yellows are cut off so low-impact cables stay visible on white.
IMPACT_CMAP = ListedColormap(plt.cm.YlOrRd(np.linspace(0.22, 1.0, 256)), name="impact")



# Data loading
def data_path(case: str, base: Path = BASE) -> Path:
    return base / "datasets" / case / f"{case}.dat"


def load_s_turbine(case: str, base: Path = BASE) -> dict[int, float]:
    """s_turbine for every candidate turbine, read from <case>_landscape.dat.
    Only that one statement is parsed (the h table can be tens of MB)."""
    path = data_path(case, base).with_name(f"{case}_landscape.dat")
    if not path.is_file():
        return {}
    text = path.read_text()
    start = text.find("param s_turbine")
    if start < 0:
        return {}
    body = text[text.index(":=", start) + 2: text.index(";", start)]
    tok = body.split()
    return {int(tok[i]): float(tok[i + 1]) for i in range(0, len(tok) - 1, 2)}


def parse_dat(path: Path) -> dict:
    """Parse the supplied AMPL .dat files (V, E/c, F, P, r, Q, w, q)."""
    out: dict = {}
    for stmt in Path(path).read_text().split(";"):
        stmt = stmt.strip()
        if stmt.startswith("data"):
            stmt = stmt[4:].strip()
        if ":=" not in stmt:
            continue
        head, body = stmt.split(":=", 1)
        head = head.split()
        tokens = body.split()
        if head[0] == "set":
            out[head[1]] = [int(t) for t in tokens]
        elif head[:3] == ["param:", "E:", "c"]:
            arr = np.array(tokens, dtype=float).reshape(-1, 3)
            out["E"] = arr
        elif head[0] == "param":
            name = head[1]
            if len(tokens) == 1:
                out[name] = float(tokens[0])
            else:
                pairs = np.array(tokens, dtype=float).reshape(-1, 2)
                out[name] = {int(k): float(v) for k, v in pairs}
    return out


# Layout reconstruction
def _classical_mds(D: np.ndarray) -> np.ndarray:
    n = len(D)
    J = np.eye(n) - 1.0 / n
    B = -0.5 * J @ (D ** 2) @ J
    vals, vecs = np.linalg.eigh(B)
    order = np.argsort(vals)[::-1][:2]
    vals = np.clip(vals[order], 0, None)
    X = vecs[:, order] * np.sqrt(vals)
    # Deterministic orientation: largest-|coord| point on each axis is positive.
    for k in range(2):
        if X[np.argmax(np.abs(X[:, k])), k] < 0:
            X[:, k] *= -1
    return X


def _smacof(D: np.ndarray, iters: int = 300, seed: int = 0) -> np.ndarray:
    """Stress-majorization layout (unweighted SMACOF) for small graphs."""
    n = len(D)
    rng = np.random.default_rng(seed)
    X = _classical_mds(D) + rng.normal(scale=1e-3 * (D.max() or 1), size=(n, 2))
    for _ in range(iters):
        dist = np.linalg.norm(X[:, None] - X[None], axis=2)
        with np.errstate(divide="ignore", invalid="ignore"):
            Bm = np.where(dist > 0, -D / dist, 0.0)
        np.fill_diagonal(Bm, 0.0)
        np.fill_diagonal(Bm, -Bm.sum(axis=1))
        X = Bm @ X / n
    return X


def _trilaterate(anchors: np.ndarray, d: np.ndarray) -> np.ndarray:
    """Least-squares point p with |p - anchors_i| ~ d_i."""
    a_mean = anchors.mean(axis=0)
    A = 2 * (anchors - a_mean)
    sq = (anchors ** 2).sum(axis=1)
    b = (sq - sq.mean()) - (d ** 2 - (d ** 2).mean())
    p, *_ = np.linalg.lstsq(A, b, rcond=None)
    return p


def compute_layout(inst: dict) -> tuple[pd.DataFrame, float]:
    """Return node table with x, y and the median relative distance error."""
    V = inst["V"]
    F = set(inst.get("F", []))
    idx = {v: i for i, v in enumerate(V)}
    n = len(V)
    E = inst["E"]
    u = np.array([idx[int(a)] for a in E[:, 0]])
    v = np.array([idx[int(b)] for b in E[:, 1]])
    c = E[:, 2]

    # Drop artificial existing-grid links (substation to substation).
    is_f = np.array([vv in F for vv in V])
    real = ~(is_f[u] & is_f[v])

    D = np.full((n, n), np.nan)
    D[u[real], v[real]] = c[real]
    D[v[real], u[real]] = c[real]
    np.fill_diagonal(D, 0.0)

    core = np.where(~is_f)[0] if (~is_f).sum() >= 3 else np.arange(n)
    if np.isnan(D[np.ix_(core, core)]).any():
        # Incomplete graph (e.g. tiny): costs do not define every distance, so
        # fit a stress layout to shortest-path cable costs instead.
        G = nx.Graph()
        G.add_nodes_from(range(n))
        G.add_weighted_edges_from(zip(u[real], v[real], c[real]))
        D = nx.floyd_warshall_numpy(G, nodelist=range(n))
        D[~np.isfinite(D)] = np.nanmax(D[np.isfinite(D)]) * 1.5
        X = _smacof(D)
    else:
        X = np.zeros((n, 2))
        X[core] = _classical_mds(D[np.ix_(core, core)])
        for i in sorted(set(range(n)) - set(core)):
            ok = np.isfinite(D[i, core])
            X[i] = _trilaterate(X[core][ok], D[i, core][ok])

    # Fit quality on the real (non-artificial) distances.
    iu = np.triu_indices(n, 1)
    Dtrue = D[iu]
    Dhat = np.linalg.norm(X[:, None] - X[None], axis=2)[iu]
    m = np.isfinite(Dtrue) & (Dtrue > 0)
    rel_err = float(np.median(np.abs(Dhat[m] - Dtrue[m]) / Dtrue[m])) if m.any() else 0.0

    P = set(inst.get("P", []))
    q, w = inst.get("q", {}), inst.get("w", {})
    root = int(inst["r"]) if "r" in inst else None
    nodes = pd.DataFrame({
        "node_id": V,
        "x": X[:, 0],
        "y": X[:, 1],
        "role": ["substation" if vv in F else "turbine" if vv in P else "junction" for vv in V],
        "is_root": [vv == root for vv in V],
        "q_GWh": [q.get(vv, 0.0) for vv in V],
        "w_million_EUR": [w.get(vv, 0.0) for vv in V],
    })
    return nodes, rel_err


def load_layout(case: str, base: Path = BASE, results_dir: Path | None = None,
                recompute: bool = False) -> pd.DataFrame:
    """Load cached node positions/attributes, computing them on first use."""
    results_dir = Path(results_dir or base / "results")
    cache = results_dir / f"{case}_layout.csv"
    if cache.is_file() and not recompute:
        return pd.read_csv(cache)
    inst = parse_dat(data_path(case, base))
    nodes, rel_err = compute_layout(inst)
    print(f"[layout] {case}: median relative distance error = {rel_err:.2%}")
    results_dir.mkdir(parents=True, exist_ok=True)
    nodes.to_csv(cache, index=False)
    return nodes



# Plotting
def build_graph(tag: str, nodes: pd.DataFrame, results_dir: Path) -> nx.Graph:
    """Graph of the selected solution, with node attributes from the layout.
    Sets G.graph["landscape"] when the result files carry landscape impact."""
    sel_nodes = pd.read_csv(results_dir / f"{tag}_nodes.csv")
    sel_edges = pd.read_csv(results_dir / f"{tag}_edges.csv")
    landscape = "landscape_impact" in sel_edges.columns
    attrs = nodes.set_index("node_id").to_dict("index")
    G = nx.Graph(landscape=landscape)
    for row in sel_nodes.to_dict("records"):
        v = int(row["node_id"])
        G.add_node(v, **attrs[v], impact=float(row.get("landscape_impact", 0.0)))
    for row in sel_edges.to_dict("records"):
        a, b = int(row["u"]), int(row["v"])
        artificial = attrs[a]["role"] == "substation" and attrs[b]["role"] == "substation"
        G.add_edge(a, b, cost=float(row["cost_million_EUR"]), artificial=artificial,
                   impact=float(row.get("landscape_impact", 0.0)))
    return G


def write_turbine_table(G: nx.Graph, path: Path) -> Path:
    """Write one row per selected turbine, so the map can stay unlabelled.

    Rows are sorted by cost per GWh, the quantity the map's turbine colours show, so
    the table reads in the same order as the colour scale (cheapest energy first).
    `connected_to` lists the vertices each turbine is cabled to, which links a row
    to its place in the network. Landscape-model results also get the turbine's
    landscape impact.
    """
    rows = []
    for v, d in G.nodes(data=True):
        if d["role"] != "turbine":
            continue
        row = {"turbine": v,
               "energy_GWh": d["q_GWh"],
               "turbine_cost_million_EUR": d["w_million_EUR"],
               "cost_per_GWh_million_EUR": d["w_million_EUR"] / d["q_GWh"] if d["q_GWh"] else np.nan,
               "connected_to": " ".join(str(u) for u in sorted(G.neighbors(v)))}
        if G.graph["landscape"]:
            row["landscape_impact"] = d["impact"]
        rows.append(row)
    table = pd.DataFrame(rows).sort_values(["cost_per_GWh_million_EUR", "turbine"])
    table.round(4).to_csv(path, index=False)
    return path


def _summary_text(summary: dict, G: nx.Graph | None = None) -> str:
    def f(x, fmt):
        return "n/a" if x is None else format(x, fmt)
    if "landscape_impact" in summary:
        # Landscape model: the objective is a weighted sum, so it has no unit of its own.
        cable_imp = turb_imp = None
        if G is not None:
            cable_imp = sum(d["impact"] for _, _, d in G.edges(data=True))
            turb_imp = sum(d["impact"] for _, d in G.nodes(data=True))
        lines = [
            f"Status: {summary.get('status', 'n/a')}",
            f"Weights: cost {f(summary.get('cost_weight'), 'g')}, "
            f"impact {f(summary.get('impact_weight'), 'g')}",
            f"Objective: {f(summary.get('objective'), '.3f')} (weighted)",
            f"Best bound: {f(summary.get('best_bound'), '.3f')}",
            f"Rel. gap: {f(summary.get('relative_gap'), '.2%')}",
            f"Cost: {f(summary.get('cost_million_EUR'), '.3f')} M€",
            f"Impact: {f(summary.get('landscape_impact'), '.2f')}",
        ]
        if cable_imp is not None:
            lines.append(f"  cables {cable_imp:.2f}, turbines {turb_imp:.2f}")
    else:
        lines = [
            f"Status: {summary.get('status', 'n/a')}",
            f"Investment: {f(summary.get('objective_million_EUR'), '.3f')} M€",
            f"Best bound: {f(summary.get('best_bound'), '.3f')} M€",
            f"Rel. gap: {f(summary.get('relative_gap'), '.2%')}",
        ]
    lines += [
        f"Energy: {f(summary.get('energy_GWh'), '.2f')} / {f(summary.get('quota_GWh'), '.0f')} GWh",
        f"Turbines: {summary.get('selected_turbines', 'n/a')}   "
        f"Edges: {summary.get('selected_edges', 'n/a')}",
    ]
    if summary.get("solve_seconds") is not None:
        lines.append(f"Solve time: {summary['solve_seconds']:.1f} s")
    return "\n".join(lines)


def _nice_length(target: float) -> float:
    """Round down to 1, 2 or 5 times a power of ten (e.g. 0.37 -> 0.2)."""
    if target <= 0:
        return 1.0
    exp = np.floor(np.log10(target))
    for m in (5, 2, 1):
        if m * 10 ** exp <= target:
            return float(m * 10 ** exp)
    return float(10 ** exp)


def _add_scale_bar(ax, span_x: float, loc: str = "lower left"):
    """Bar in cable-cost units. Map distances equal cable cost exactly for
    turbines and junctions, so the bar reads like a distance scale."""
    length = _nice_length(span_x / 5)
    label = f"{length:g} M€ of cable"
    bar = AnchoredSizeBar(ax.transData, length, label, loc=loc, pad=0.6,
                          borderpad=0.8, sep=4, frameon=True, size_vertical=0,
                          color="black", fontproperties={"size": 8})
    bar.patch.set(facecolor="white", edgecolor="#999", alpha=0.85)
    bar.set_zorder(8)
    ax.add_artist(bar)


def plot_solution(case: str, base: Path = BASE, results_dir: Path | None = None,
                  out: Path | None = None, labels: bool | None = None,
                  recompute_layout: bool = False, show: bool = False,
                  tag: str | None = None, impact_max: float | None = None):
    """Draw the selected network for `case` and save it as a PNG.

    `tag` names the result files (<tag>_nodes.csv, ...) and defaults to `case`;
    use it for landscape-model runs such as tag="regionA_alpha0.5". `impact_max` fixes the
    top of the impact colour scale; pass the same value for every weight so the
    maps can be compared (default: the largest impact on this map).
    Returns (fig, ax, G). `labels=None` labels selected nodes when there are few.
    """
    tag = tag or case
    results_dir = Path(results_dir or base / "results")
    nodes = load_layout(case, base, results_dir, recompute_layout)
    G = build_graph(tag, nodes, results_dir)
    landscape = G.graph["landscape"]
    if not nx.is_tree(G):
        print(f"[warning] selected network for {tag} is not a tree")

    summary_file = results_dir / f"{tag}_summary.json"
    summary = json.loads(summary_file.read_text()) if summary_file.is_file() else {}

    pos = {int(r.node_id): (r.x, r.y) for r in nodes.itertuples()}
    selected = set(G.nodes)
    by_role = {role: nodes[nodes.role == role] for role in ("junction", "turbine", "substation")}

    # Main map on the left; summary and legend in a side panel so they never
    # cover nodes. Figure height follows the layout's aspect ratio.
    span_x = np.ptp(nodes.x) or 1.0
    span_y = np.ptp(nodes.y) or 1.0
    map_w = 9.0
    map_h = float(np.clip(map_w * span_y / span_x, 4.5, 9.0))
    fig = plt.figure(figsize=(map_w + 3.6, map_h + 1.3))
    gs = fig.add_gridspec(2, 2, width_ratios=[map_w, 3.6], height_ratios=[map_h, 0.25],
                          wspace=0.03, hspace=0.12)
    ax = fig.add_subplot(gs[0, 0])
    side = fig.add_subplot(gs[:, 1])
    side.axis("off")
    cax = fig.add_subplot(gs[1, 0])

    # Turbine marker size scales with annual energy.
    qmax = max(nodes["q_GWh"].max(), 1e-9)
    def tsize(q):
        return 40 + 260 * np.asarray(q) / qmax

    # Background: unselected junctions and candidate turbines.
    jb = by_role["junction"][~by_role["junction"].node_id.isin(selected)]
    ax.scatter(jb.x, jb.y, s=6, c=COLORS["junction_bg"], zorder=1, linewidths=0)
    tb = by_role["turbine"][~by_role["turbine"].node_id.isin(selected)]
    ax.scatter(tb.x, tb.y, s=tsize(tb.q_GWh), marker="^", facecolors="none",
               edgecolors=COLORS["candidate"], linewidths=1.0, zorder=2)

    # Cables.
    real = [(a, b) for a, b, d in G.edges(data=True) if not d["artificial"]]
    grid = [(a, b) for a, b, d in G.edges(data=True) if d["artificial"]]
    costs = np.array([G.edges[e]["cost"] for e in real]) if real else np.array([])
    widths = 1.2 + 2.8 * costs / costs.max() if len(costs) and costs.max() > 0 else 1.5
    if landscape:
        # One impact scale for cables (h) and turbines (s_turbine): both are terms
        # of the same Impact sum. The range covers every candidate turbine, so maps
        # for different weights share the turbine end of the scale.
        s_all = load_s_turbine(case, base)
        edge_imp = [G.edges[e]["impact"] for e in real]
        vmax = impact_max or max([*s_all.values(), *edge_imp, 1e-9])
        imp_norm = Normalize(0, vmax)
        cable_color = [IMPACT_CMAP(imp_norm(v)) for v in edge_imp]
    else:
        cable_color = COLORS["cable"]
    for edgelist, kw in ((real, dict(width=widths, edge_color=cable_color)),
                         (grid, dict(width=1.2, style="dashed", edge_color=COLORS["grid"]))):
        if edgelist:
            coll = nx.draw_networkx_edges(G, pos, edgelist=edgelist, ax=ax, **kw)
            coll.set_zorder(3)

    # Selected junctions (Steiner points).
    js = by_role["junction"][by_role["junction"].node_id.isin(selected)]
    ax.scatter(js.x, js.y, s=22, c=COLORS["junction_sel"], zorder=4)

    # Selected turbines: coloured by landscape impact (landscape model) or cost per GWh.
    ts = by_role["turbine"][by_role["turbine"].node_id.isin(selected)]
    if landscape:
        sc = ax.scatter(ts.x, ts.y, s=tsize(ts.q_GWh), marker="^",
                        c=[G.nodes[int(v)]["impact"] for v in ts.node_id],
                        cmap=IMPACT_CMAP, norm=imp_norm,
                        edgecolors="black", linewidths=0.6, zorder=5)
        cbar_label = "Landscape impact: cable h (colour of line), turbine s_turbine (colour of ▲)"
    else:
        cand = by_role["turbine"]
        eff_all = cand.w_million_EUR / cand.q_GWh.replace(0, np.nan)
        sc = ax.scatter(ts.x, ts.y, s=tsize(ts.q_GWh), marker="^",
                        c=ts.w_million_EUR / ts.q_GWh.replace(0, np.nan), cmap="viridis_r",
                        vmin=eff_all.min(), vmax=eff_all.max(),
                        edgecolors="black", linewidths=0.6, zorder=5)
        cbar_label = "Selected turbine cost per energy (M€ / GWh)"
    if len(ts) or (landscape and real):
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.set_label(cbar_label, fontsize=9)
        cb.ax.tick_params(labelsize=8)
    else:
        cax.axis("off")

    # Substations.
    sub = by_role["substation"]
    ax.scatter(sub.x, sub.y, s=160, marker="s", c=COLORS["substation"],
               edgecolors="black", linewidths=0.8, zorder=6)
    rt = sub[sub.is_root]
    ax.scatter(rt.x, rt.y, s=420, marker="s", facecolors="none",
               edgecolors="black", linewidths=1.8, zorder=6)

    if labels is None:
        labels = len(selected) <= 30          # Region B designs (about 60 vertices) are too dense to label
    if labels:
        for v in selected:
            x, y = pos[v]
            ax.annotate(str(v), (x, y), xytext=(4, 4), textcoords="offset points",
                        fontsize=7, zorder=7)

    side.text(0.04, 1.0, _summary_text(summary, G), transform=side.transAxes, va="top",
              ha="left", fontsize=9, family="monospace",
              bbox=dict(boxstyle="round", facecolor="white", edgecolor="#999"))

    sample = IMPACT_CMAP(0.6) if landscape else "#3b9a7a"
    legend = [
        Line2D([], [], marker="^", ls="", markersize=10, markerfacecolor=sample,
               markeredgecolor="black", label="Selected turbine (size ∝ GWh)"),
        Line2D([], [], marker="^", ls="", markersize=9, markerfacecolor="none",
               markeredgecolor=COLORS["candidate"], label="Unused candidate turbine"),
        Line2D([], [], marker="o", ls="", markersize=5, color=COLORS["junction_sel"],
               label="Selected junction"),
        Line2D([], [], marker="o", ls="", markersize=4, color=COLORS["junction_bg"],
               label="Unused junction"),
        Line2D([], [], marker="s", ls="", markersize=9, markerfacecolor=COLORS["substation"],
               markeredgecolor="black", label="Substation (outlined = root)"),
        Line2D([], [], color=sample if landscape else COLORS["cable"], lw=2.5,
               label="Cable (width ∝ cost, colour = impact)" if landscape
               else "Cable (width ∝ cost)"),
        Line2D([], [], color=COLORS["grid"], lw=1.2, ls="--",
               label="Existing grid link (artificial)"),
    ]
    side.legend(handles=legend, loc="upper left", bbox_to_anchor=(0.0, 0.62),
                fontsize=8.5, frameon=False)

    ax.set_aspect("equal", adjustable="datalim")
    ax.margins(0.04)
    _add_scale_bar(ax, span_x)
    ax.set_xticks([])
    ax.set_yticks([])
    title = f"{tag}: selected wind-farm network"
    if landscape:
        title += (f" (weights: cost {summary.get('cost_weight', 'n/a'):g}, "
                  f"impact {summary.get('impact_weight', 'n/a'):g})"
                  if isinstance(summary.get("cost_weight"), (int, float)) else " (landscape model)")
    ax.set_title(title, fontsize=13)
    ax.set_xlabel("Layout reconstructed from cable costs; "
                  "distances ∝ cable length, orientation arbitrary", fontsize=8)

    out = Path(out or results_dir / f"{tag}_solution.png")
    fig.savefig(out, dpi=200, bbox_inches="tight")
    print(f"[plot] saved {out}")
    table = write_turbine_table(G, out.with_name(f"{tag}_turbines.csv"))
    print(f"[table] saved {table}")
    if show:
        plt.show()
    return fig, ax, G


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("case", help='"tiny", "regionA" or "regionB"')
    p.add_argument("--tag", default=None,
                   help="result-file prefix if it differs from the case, "
                        "e.g. regionA_alpha0.5 (default: the case name)")
    p.add_argument("--results-dir", type=Path, default=None,
                   help="folder with <case>_nodes/edges/summary files (default: results/)")
    p.add_argument("--out", type=Path, default=None, help="output image path")
    p.add_argument("--labels", action=argparse.BooleanOptionalAction, default=None,
                   help="label selected nodes (default: only if <= 30 selected)")
    p.add_argument("--recompute-layout", action="store_true",
                   help="ignore the cached <case>_layout.csv")
    p.add_argument("--impact-max", type=float, default=None,
                   help="Landscape model: fixed top of the impact colour scale; use the same "
                        "value for every weight so the maps are comparable")
    p.add_argument("--show", action="store_true", help="open an interactive window")
    a = p.parse_args()
    if not a.show:
        plt.switch_backend("Agg")
    plot_solution(a.case, results_dir=a.results_dir, out=a.out, labels=a.labels,
                  recompute_layout=a.recompute_layout, show=a.show, tag=a.tag,
                  impact_max=a.impact_max)


if __name__ == "__main__":
    main()
