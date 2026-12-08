"""Build the four-page summary PDF from the saved VNS runs.

    python heuristics/make_summary.py          -> results/final/vns/vns_summary.pdf
"""
import glob
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "final" / "vns"

BLUE, ORANGE = "#257de0", "#f47230"            # series 1 (VNS / Region A), series 2 (first heuristic / Region B)
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
NEW_FILL, OLD_FILL = "#cce3fd", "#efefef"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 13, "text.color": INK,
                     "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})

# ---- numbers measured on this laptop (see heuristics/README.md) ----
URI_COST, URI_SECONDS = 260.5979, 43.4         # first heuristic notebook, rerun unchanged
START_COST = 260.2589                          # same steps + junction removal, no shake
LOWER_BOUND = URI_COST * (1 - 0.0115)          # ESTIMATE: assumes the reported 1.15% gap was against 260.5979
runs_b = [json.load(open(f)) for f in sorted(glob.glob(str(OUT / "regionB_seed*_summary.json")))]
runs_a = [json.load(open(f)) for f in sorted(glob.glob(str(OUT / "regionA_seed*_summary.json")))]
VNS_COST = runs_b[0]["cost"]
LIMIT_B = runs_b[0]["time_limit"]


def page(title, subtitle):
    fig = plt.figure(figsize=(11, 8.5))
    fig.text(0.06, 0.93, title, fontsize=19, fontweight="bold", va="top")
    fig.text(0.06, 0.865, subtitle, fontsize=13, color=INK2, va="top")
    return fig


def notes(fig, lines, y=0.17):
    for i, line in enumerate(lines):
        fig.text(0.06, y - i * 0.042, "•  " + line, fontsize=12.5, va="top")


def clean(ax, grid="x"):
    for side in ("top", "right", "left" if grid == "x" else "top"):
        ax.spines[side].set_visible(False)
    ax.grid(axis=grid, color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


# ------------------------------------------------------------------ page 1: the algorithm
def page_algorithm():
    fig = page("The method: first heuristic + junction cleanup + random shake",
               "Only the turbine set is searched. For a chosen set, the cheapest wiring is a minimum spanning tree.")
    ax = fig.add_axes([0.04, 0.2, 0.92, 0.62])
    ax.set_xlim(0, 100); ax.set_ylim(0, 60); ax.axis("off")

    def box(x, y, w, h, head, body, fill):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.5",
                                    facecolor=fill, edgecolor=AXIS, linewidth=1.2))
        ax.text(x + w / 2, y + h - 2.6, head, ha="center", va="top", fontsize=13.5, fontweight="bold")
        ax.text(x + w / 2, y + h - 7.6, body, ha="center", va="top", fontsize=11, color=INK2, linespacing=1.35)

    def arrow(p, q, rad=0.0):
        ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=18, linewidth=1.6,
                                     color=INK2, connectionstyle=f"arc3,rad={rad}"))

    box(1, 36, 27, 21, "1  Greedy build", "Add the turbine that is\ncheapest per GWh\n(turbine + cable to reach it)\nuntil the quota is met", OLD_FILL)
    box(36, 36, 27, 21, "2  Local search", "Try: drop, add, swap,\n2-for-1, 1-for-2.\nTake the best improvement,\nrepeat until none is left", OLD_FILL)
    box(71, 36, 28, 21, "3  Junctions", "Add the junction that shortens\nthe cables most, repeat.\nThen remove junctions\nthat stopped helping (new)", OLD_FILL)
    box(71, 4, 28, 21, "Cheaper than best?", "Yes: keep it, set k = 1\nNo: set k = k + 1\n(after k = 6, back to 1)", NEW_FILL)
    box(36, 4, 27, 21, "4  Shake", "Swap k random built turbines\nfor k random unbuilt ones.\nRefill greedily if the\nquota is missed", NEW_FILL)
    arrow((28.8, 46.5), (35.2, 46.5)); arrow((63.8, 46.5), (70.2, 46.5))
    arrow((85, 35.2), (85, 25.8)); arrow((70.2, 14.5), (63.8, 14.5)); arrow((49.5, 25.8), (49.5, 35.2))
    ax.text(51, 30.5, "then steps 2 and 3 again", fontsize=10.5, color=INK2, va="center")
    ax.text(12, 16, "Repeat until the\ntime limit.\nReport the best\ndesign found.", fontsize=12, color=INK2, ha="center", va="center", linespacing=1.4)
    ax.legend(handles=[Patch(facecolor=OLD_FILL, edgecolor=AXIS, label="From the first heuristic (Uri)"),
                       Patch(facecolor=NEW_FILL, edgecolor=AXIS, label="New: the VNS loop")],
              loc="lower left", bbox_to_anchor=(0.0, -0.08), ncol=2, frameon=False, fontsize=11.5)
    notes(fig, ["Why an MST: the data has a direct cable between every pair of points, and a detour is never cheaper.",
                "Every design is checked from the raw data: connected, no cycles, quota met, cost recomputed."], y=0.13)
    return fig


# ------------------------------------------------------------------ page 2: cost on Region B
def page_cost():
    gap_uri = (URI_COST - LOWER_BOUND) / URI_COST * 100
    gap_vns = (VNS_COST - LOWER_BOUND) / VNS_COST * 100
    fig = page(f"Region B: {URI_COST - VNS_COST:.2f} M€ cheaper than the first heuristic, same {LIMIT_B:.0f} s",
               "Investment cost of each design, same laptop. Horizontal axis is zoomed in: it does not start at zero.")
    ax = fig.add_axes([0.33, 0.3, 0.6, 0.47])
    rows = [("First heuristic\n(Uri's notebook)", URI_COST, ORANGE),
            ("+ remove unhelpful junctions\n(no shake)", START_COST, BLUE),
            ("VNS with shake\n(all 5 seeds)", VNS_COST, BLUE)]
    for i, (label, cost, color) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.plot([LOWER_BOUND, cost], [y, y], color=GRID, linewidth=5, solid_capstyle="round", zorder=1)
        ax.plot(cost, y, "o", markersize=15, color=color, markeredgecolor="white", markeredgewidth=2, zorder=3)
        ax.text(cost + 0.12, y, f"{cost:.2f}", va="center", fontsize=14, fontweight="bold")
    ax.axvline(LOWER_BOUND, color=INK2, linewidth=1.5, linestyle=(0, (4, 3)))
    ax.text(LOWER_BOUND + 0.05, 2.62, f"lower bound ≈ {LOWER_BOUND:.1f}\n(estimate, see note)", fontsize=10.5, color=INK2, va="center")
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=12.5, color=INK)
    ax.set_xlim(257.2, 261.3); ax.set_ylim(-0.6, 3.0)
    ax.set_xlabel("Total cost (M€)")
    clean(ax, "x")
    ax.text(259.1, 2.0, f"gap {gap_uri:.2f}%", ha="center", va="bottom", fontsize=11.5, color=INK2)
    ax.text(259.0, 0.0, f"gap {gap_vns:.2f}%", ha="center", va="bottom", fontsize=11.5, color=INK2)
    notes(fig, [f"Gap = how far a design is above the lower bound (the proven floor): {gap_uri:.2f}% → {gap_vns:.2f}%. Smaller is better.",
                "The lower bound is an estimate (assumes 1.15% was measured against 260.5979). Use Uri's exact number.",
                "Where the 0.57 comes from: 0.09 one more junction, 0.25 removing unhelpful junctions, 0.23 the shake.",
                "Region A: the VNS returns 54.9492, the optimum proved by Gurobi, on all 5 seeds."], y=0.2)
    return fig


# ------------------------------------------------------------------ page 3: convergence
def page_convergence():
    slowest = max(r["time_to_best"] for r in runs_b)
    fig = page(f"Region B: every seed reaches the same design within {slowest:.0f} s",
               f"Best cost found so far against search time, 5 random seeds, {LIMIT_B:.0f} s limit. Vertical axis is zoomed in.")
    ax = fig.add_axes([0.1, 0.3, 0.8, 0.5])
    for r in runs_b:
        t = [h[0] for h in r["history"]] + [LIMIT_B]
        c = [h[1] for h in r["history"]] + [r["history"][-1][1]]
        ax.step(t, c, where="post", color=BLUE, linewidth=2, alpha=0.75)
        ax.plot(t[0], c[0], "o", color=BLUE, markersize=5)
    ax.plot(URI_SECONDS, URI_COST, "o", markersize=13, color=ORANGE, markeredgecolor="white", markeredgewidth=2, zorder=3)
    ax.text(URI_SECONDS - 1.2, URI_COST, f"First heuristic: {URI_COST:.2f} after {URI_SECONDS:.0f} s", ha="right", va="center", fontsize=12)
    ax.text(14, START_COST + 0.035, f"start, no shake: {START_COST:.2f} at 1.4 s", fontsize=11.5, color=INK2)
    ax.text(LIMIT_B, VNS_COST + 0.035, f"VNS, 5 seeds: {VNS_COST:.2f}", ha="right", fontsize=12, fontweight="bold")
    ax.set_xlim(0, LIMIT_B + 3); ax.set_ylim(259.9, 260.72)
    ax.set_xlabel("Search time (seconds)"); ax.set_ylabel("Best cost so far (M€)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=1); ax.set_axisbelow(True); ax.tick_params(length=0)
    notes(fig, ["All 5 seeds end with the identical design: 46 turbines, 6 junctions, 301.04 GWh (quota 300).",
                "A 150-second run with larger shakes found nothing cheaper, so the search looks converged.",
                "It may be the optimum or a strong local optimum. Only a tighter lower bound can tell."])
    return fig


# ------------------------------------------------------------------ page 4: variants
def page_variants():
    fig = page("Extra ideas from the literature did not lower the cost",
               "Seeds (out of 10) that reached the best known cost in a short run: 5 s on Region A, 30 s on Region B.")
    ax = fig.add_axes([0.36, 0.3, 0.56, 0.45])
    variants = [("Random-swap shake\n(the method we keep)", 8, 8),
                ("+ add a group of\nneighbouring turbines", 8, 8),
                ("Cut a branch,\nrefill greedily", 0, 10),
                ("Cut a branch,\nrefill by knapsack", 0, 10),
                ("All of them together", 6, 10)]
    h = 0.34
    for i, (label, a, b) in enumerate(variants):
        y = len(variants) - 1 - i
        ax.barh(y + h / 2 + 0.02, a, height=h, color=BLUE)
        ax.barh(y - h / 2 - 0.02, b, height=h, color=ORANGE)
        ax.text(a + 0.15, y + h / 2 + 0.02, str(a), va="center", fontsize=12)
        ax.text(b + 0.15, y - h / 2 - 0.02, str(b), va="center", fontsize=12)
    ax.set_yticks(range(len(variants))); ax.set_yticklabels([v[0] for v in variants][::-1], fontsize=12, color=INK)
    ax.set_xlim(0, 11); ax.set_xticks([0, 2, 4, 6, 8, 10])
    ax.set_xlabel("Seeds reaching the best known cost (out of 10)")
    clean(ax, "x")
    ax.legend(handles=[Patch(color=BLUE, label="Region A (optimum 54.9492)"), Patch(color=ORANGE, label="Region B (260.0254)")],
              loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=False, fontsize=12)
    notes(fig, ["No variant found a cheaper design on either region. They differ only in how often they get there quickly.",
                "Cutting a branch never escapes on Region A: the greedy refill rebuilds the same design.",
                "With the full time limits the simple method reached the best cost on 5 of 5 seeds, so we keep it."])
    return fig


def main():
    pages = [page_algorithm(), page_cost(), page_convergence(), page_variants()]
    with PdfPages(OUT / "vns_summary.pdf") as pdf:
        for fig in pages:
            pdf.savefig(fig)
    if len(sys.argv) > 1:                       # optional: also write PNG previews to a folder
        for i, fig in enumerate(pages, 1):
            fig.savefig(Path(sys.argv[1]) / f"page{i}.png", dpi=80)
    print("wrote", (OUT / "vns_summary.pdf").relative_to(ROOT))


if __name__ == "__main__":
    main()
