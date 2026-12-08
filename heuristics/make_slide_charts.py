"""Charts for the presentation slides (transparent PNGs).

    python heuristics/make_slide_charts.py     -> results/final/vns/slides/*.png
"""
import glob
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "results" / "final" / "vns"
OUT = RUNS / "slides"
OUT.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE = "#257de0", "#f47230"           # ours / the first heuristic
INK, INK2, GRID, AXIS = "#14213d", "#4a5568", "#dcdfe4", "#b4b9c2"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 20, "text.color": INK,
                     "axes.edgecolor": AXIS, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2})

URI_COST = 260.5979                            # first heuristic notebook, rerun unchanged on this laptop
START_COST = 260.2589                          # same steps + junction cleanup, no shake
VNS_COST = json.load(open(sorted(glob.glob(str(RUNS / "regionB_seed*_summary.json")))[0]))["cost"]
LOWER_BOUND = URI_COST * (1 - 0.0115)          # ESTIMATE: assumes the reported 1.15% gap was against 260.5979


def junction_steps():
    """Cost after each junction change, starting from the first heuristic's nine junctions."""
    steps = [("First heuristic\n9 junctions", 260.5979), ("add\n590", 260.5112), ("remove\n295", 260.4624),
             ("remove\n292", 260.3125), ("remove\n831", 260.2589)]
    fig, ax = plt.subplots(figsize=(11, 6.6))
    x = list(range(len(steps)))
    y = [c for _, c in steps]
    ax.plot(x, y, "-", color=AXIS, linewidth=2.5, zorder=1)
    ax.plot(x[1:], y[1:], "o", markersize=19, color=BLUE, markeredgecolor="white", markeredgewidth=2.5, zorder=3)
    ax.plot(x[0], y[0], "o", markersize=19, color=ORANGE, markeredgecolor="white", markeredgewidth=2.5, zorder=3)
    for i, c in enumerate(y):
        ax.text(i + 0.11, c + 0.012, f"{c:.2f}", ha="left", va="bottom", fontsize=21, fontweight="bold")
        if i:
            ax.text(i - 0.5, (y[i - 1] + c) / 2 - 0.022, f"−{y[i - 1] - c:.2f}", ha="center", va="top", fontsize=18, color=INK2)
    ax.set_xticks(x)
    ax.set_xticklabels([s for s, _ in steps], fontsize=18, color=INK)
    ax.set_ylim(260.18, 260.70)
    ax.set_xlim(-0.55, len(steps) - 0.05)
    ax.set_ylabel("Total cost (M€)")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="y", color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    fig.tight_layout()
    fig.savefig(OUT / "junction_steps.png", dpi=120, transparent=True)


def cost_comparison():
    """Region B cost of the three designs against the (estimated) lower bound."""
    rows = [("First heuristic", URI_COST, ORANGE), ("+ junction cleanup", START_COST, BLUE), ("+ shake (VNS)", VNS_COST, BLUE)]
    fig, ax = plt.subplots(figsize=(11, 6.2))
    for i, (label, cost, color) in enumerate(rows):
        yy = len(rows) - 1 - i
        ax.plot([LOWER_BOUND, cost], [yy, yy], color=GRID, linewidth=7, solid_capstyle="round", zorder=1)
        ax.plot(cost, yy, "o", markersize=21, color=color, markeredgecolor="white", markeredgewidth=2.5, zorder=3)
        ax.text(cost + 0.13, yy, f"{cost:.2f}", va="center", fontsize=22, fontweight="bold")
        gap = (cost - LOWER_BOUND) / cost * 100
        ax.text((LOWER_BOUND + cost) / 2, yy + 0.12, f"gap {gap:.2f}%", ha="center", va="bottom", fontsize=17, color=INK2)
    ax.axvline(LOWER_BOUND, color=INK2, linewidth=2, linestyle=(0, (4, 3)))
    ax.text(LOWER_BOUND + 0.06, 2.62, f"lower bound ≈ {LOWER_BOUND:.1f} (estimate)", fontsize=16, color=INK2, va="center")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=20, color=INK)
    ax.set_xlim(257.2, 261.5)
    ax.set_ylim(-0.5, 2.95)
    ax.set_xlabel("Total cost (M€), axis zoomed in")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=1)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)
    fig.tight_layout()
    fig.savefig(OUT / "cost_comparison.png", dpi=120, transparent=True)


if __name__ == "__main__":
    junction_steps()
    cost_comparison()
    print("wrote", OUT.relative_to(ROOT))
