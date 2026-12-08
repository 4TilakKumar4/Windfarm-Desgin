"""Analyse a finished solver-settings study and write the citable summary.

Reads   results/experiments/<study>/   (raw runs, gitignored)
Writes  results/final/<study>/         (tracked):
    per_run_metrics.csv     one row per run with every derived metric
    summary_by_setting.csv  medians with 95% bootstrap CIs, success rates
    paired_vs_<base>.csv    each setting against the baseline on the same seeds
    SUMMARY.md              readable summary of the above
    fig_convergence.png     median gap and bound over time (IQR bands)
    fig_time_to_optimal.png share of runs proved optimal by time t
    fig_gap_checkpoints.png every run's gap at fixed times

Statistics
    Seeds are the unit of replication. Medians get 95% percentile-bootstrap CIs
    (10,000 resamples of seeds). Runs that hit their time limit are censored:
    their time to optimality is only known to exceed the limit, so it is
    treated as +inf. A median (or CI end) that lands on a censored value is
    reported as "> limit" instead of a number. Paired comparisons resample
    seeds jointly, and a two-sided exact sign test checks who wins per seed.

Usage (from experiments/):
    python analyze_experiments.py configs/night1_mipfocus.json
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(BASE / "scripts"))
from gurobi_log import metrics_from_progress  # noqa: E402

CHECKPOINTS = (60, 120, 300, 600, 900)
GAP_TARGETS = (0.10, 0.05, 0.01)
N_BOOT = 10_000
# Reference categorical palette, slots 1-4 in fixed order (validated for
# adjacent pairs). Three slots are below 3:1 contrast on white, so every
# line is also labelled directly.
PALETTE = ["#257de0", "#f47230", "#00b894", "#f2a600"]
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"


def boot_median(x, rng, n_boot=N_BOOT):
    """Median and 95% percentile-bootstrap CI; x may contain +inf (censored)."""
    x = np.asarray(x, dtype=float)
    if len(x) == 0:
        return math.nan, math.nan, math.nan
    idx = rng.integers(0, len(x), size=(n_boot, len(x)))
    meds = np.median(x[idx], axis=1)
    # No interpolation, so censored (+inf) resamples never produce inf - inf = nan.
    lo, hi = np.percentile(meds, [2.5, 97.5], method="inverted_cdf")
    return float(np.median(x)), float(lo), float(hi)


def sign_test(wins: int, losses: int) -> float:
    """Two-sided exact sign test p-value (ties dropped)."""
    n = wins + losses
    if n == 0:
        return 1.0
    k = min(wins, losses)
    p = sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n
    return min(1.0, 2 * p)


def fmt_time(v, limit=None):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "n/a"
    if math.isinf(v):
        return f"> {limit:.0f} s" if limit else "censored"
    return f"{v:.0f} s"


def fmt_pct(v, digits=2):
    return "n/a" if v is None or math.isnan(v) else f"{100 * v:.{digits}f}%"


def physical_design_hash(sol_file: Path, substations: set) -> str:
    """Hash of the real cables only: links between substations are free and
    interchangeable, so they must not make identical networks look different."""
    e = pd.read_csv(sol_file)
    keep = [(min(a, b), max(a, b)) for a, b in zip(e.u.astype(int), e.v.astype(int))
            if not (a in substations and b in substations)]
    key = ";".join(f"{a}-{b}" for a, b in sorted(keep))
    return hashlib.sha1(key.encode()).hexdigest()[:12]


def load_runs(study_dir: Path, cfg: dict) -> tuple[pd.DataFrame, dict]:
    from visualize_solution import data_path, parse_dat
    substations = set(parse_dat(data_path(cfg["case"], BASE)).get("F", []))
    rows, progress = [], {}
    for f in sorted(study_dir.glob("*/seed_*/run.json")):
        rec = json.loads(f.read_text())
        if rec.get("state") != "complete":
            continue
        p = pd.read_csv(f.parent / "progress.csv")
        progress[(rec["config"], rec["seed"])] = p
        rows.append(rec)
    df = pd.DataFrame(rows)
    opt = df[df.stop_reason == "optimal"]
    best_known = float(opt.final_incumbent.min()) if len(opt) else float(df.final_incumbent.min())

    metrics = []
    for rec in rows:
        p = progress[(rec["config"], rec["seed"])]
        m = metrics_from_progress(p, rec, best_known, CHECKPOINTS, GAP_TARGETS)
        solved = rec.get("stop_reason") == "optimal"
        m.update(config=rec["config"], seed=rec["seed"], time_limit=rec["time_limit"],
                 proved_optimal=solved,
                 time_to_optimal_s=rec["gurobi_runtime_s"] if solved else math.inf,
                 final_gap=rec.get("final_gap"), final_bound=rec.get("final_bound"),
                 final_incumbent=rec.get("final_incumbent"), nodes=rec.get("nodes"),
                 work_units=rec.get("work_units"), peak_gurobi_mb=rec.get("peak_gurobi_mb"),
                 root_bound=rec.get("root_bound"), validated=rec.get("validated"),
                 physical_design=physical_design_hash(
                     study_dir / "solutions" / f"{rec['solution_hash']}.csv", substations))
        metrics.append(m)
    out = pd.DataFrame(metrics)
    # Time-to-gap targets are censored too when never reached.
    for g in GAP_TARGETS:
        col = f"time_to_gap_{g:g}_s"
        out[col] = out[col].fillna(math.inf)
    return out.sort_values(["config", "seed"]).reset_index(drop=True), {
        "best_known": best_known, "progress": progress}


def summarise(m: pd.DataFrame, names: list[str], common_limit: float, rng) -> pd.DataFrame:
    rows = []
    for name in names:
        d = m[m.config == name]
        lim = float(d.time_limit.max())
        r = {"setting": name, "runs": len(d), "time_limit_s": lim,
             "proved_optimal": int(d.proved_optimal.sum()),
             f"proved_within_{common_limit:.0f}s": int((d.time_to_optimal_s <= common_limit).sum())}
        for col, label in [("time_to_optimal_s", "time_to_optimal"),
                           *[(f"time_to_gap_{g:g}_s", f"time_to_gap_{g:g}") for g in GAP_TARGETS],
                           *[(f"gap_at_{t}s", f"gap_at_{t}s") for t in CHECKPOINTS],
                           ("time_best_incumbent_s", "time_best_incumbent"),
                           ("primal_integral", "primal_integral"),
                           ("peak_gurobi_mb", "peak_mb"), ("nodes", "nodes")]:
            med, lo, hi = boot_median(d[col].to_numpy(dtype=float), rng)
            r.update({f"{label}_median": med, f"{label}_ci_lo": lo, f"{label}_ci_hi": hi})
        rows.append(r)
    return pd.DataFrame(rows)


def paired(m: pd.DataFrame, base: str, names: list[str], rng) -> pd.DataFrame:
    rows = []
    b = m[m.config == base].set_index("seed")
    for name in names:
        if name == base:
            continue
        o = m[m.config == name].set_index("seed")
        seeds = b.index.intersection(o.index)
        tb, to = b.loc[seeds, "time_to_optimal_s"], o.loc[seeds, "time_to_optimal_s"]
        both_inf = np.isinf(tb) & np.isinf(to)
        wins = int(((to < tb) & ~both_inf).sum())
        losses = int(((to > tb) & ~both_inf).sum())
        ratio = np.where(both_inf, np.nan, to / tb)
        ratio = ratio[~np.isnan(ratio)]
        med, lo, hi = boot_median(ratio, rng)
        r = {"setting": name, "baseline": base, "paired_seeds": len(seeds),
             "faster_than_baseline": wins, "slower_than_baseline": losses,
             "sign_test_p": sign_test(wins, losses),
             "time_ratio_median": med, "time_ratio_ci_lo": lo, "time_ratio_ci_hi": hi}
        for t in CHECKPOINTS:
            diff = (o.loc[seeds, f"gap_at_{t}s"] - b.loc[seeds, f"gap_at_{t}s"]).dropna()
            dm, dlo, dhi = boot_median(diff.to_numpy(), rng)
            r.update({f"gap_diff_at_{t}s_median": dm, f"gap_diff_at_{t}s_ci_lo": dlo,
                      f"gap_diff_at_{t}s_ci_hi": dhi})
        rows.append(r)
    return pd.DataFrame(rows)


def step_on_grid(p: pd.DataFrame, col: str, grid: np.ndarray, proved: bool, final_value):
    """Value of `col` at each grid time (last log line at or before t). After a
    proof the final value holds; after a time-limit stop the run has no value."""
    t = p.time_s.to_numpy()
    v = p[col].to_numpy(dtype=float)
    k = np.searchsorted(t, grid, side="right") - 1
    out = np.where(k >= 0, v[np.clip(k, 0, None)], np.nan)
    out[grid > t[-1]] = final_value if proved else np.nan
    return out


def _style(ax):
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(colors=INK2, labelsize=9)


def _place_labels(ax, items, min_sep_px=13):
    """Direct labels [(x, y, text, color)] with a dot at each point; labels that
    would overlap are pushed apart vertically (in screen pixels)."""
    fig = ax.figure
    fig.canvas.draw()
    to_px = ax.transData.transform
    pts = sorted(((to_px((x, y)), x, y, t, c) for x, y, t, c in items), key=lambda r: r[0][1])
    placed = []
    for (px, py), x, y, text, color in pts:
        ty = py
        for qx, qy in placed:
            if abs(qx - px) < 150 and abs(ty - qy) < min_sep_px:
                ty = qy + min_sep_px
        placed.append((px, ty))
        ax.plot([x], [y], "o", ms=5, color=color, mec="white", mew=1.5, zorder=5)
        ax.annotate(text, (x, y), xytext=(7, ty - py), textcoords="offset pixels",
                    va="center", fontsize=9, color=INK, zorder=6)


def fig_convergence(m, extra, names, colors, out):
    max_t = float(m.time_limit.max())
    grid = np.linspace(0, max_t, 721)
    best = extra["best_known"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5.2))
    labels = {a1: [], a2: []}
    for name in names:
        d = m[m.config == name]
        G, B = [], []
        for r in d.itertuples():
            p = extra["progress"][(name, r.seed)].sort_values("time_s")
            G.append(step_on_grid(p, "gap", grid, r.proved_optimal, 0.0))
            B.append(step_on_grid(p, "bound", grid, r.proved_optimal, r.final_bound))
        for ax, A, scale in ((a1, np.array(G), 100), (a2, np.array(B), 1)):
            # Only plot while at least half the runs still have a value.
            valid = np.sum(~np.isnan(A), axis=0) >= max(1, len(d) / 2)
            with np.errstate(all="ignore"), warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns past the limit
                med = np.nanmedian(A, axis=0) * scale
                q1 = np.nanpercentile(A, 25, axis=0) * scale
                q3 = np.nanpercentile(A, 75, axis=0) * scale
            gx, gm = grid[valid], med[valid]
            ax.fill_between(gx, q1[valid], q3[valid], color=colors[name], alpha=0.15, lw=0)
            ax.plot(gx, gm, color=colors[name], lw=2)
            # Label where the median first reaches its final value (the proof),
            # not at the right edge where finished lines would pile up.
            k = int(np.argmax(np.isclose(gm, gm[-1], rtol=0, atol=1e-6 * max(1, abs(gm[-1])))))
            labels[ax].append((gx[k], gm[k], name, colors[name]))
    a1.set_ylim(0, 16)
    a1.set_ylabel("MIP gap (%)", color=INK)
    a1.set_title("Median gap over time (band = middle 50% of seeds)", fontsize=11, color=INK)
    a2.axhline(best, color=INK2, lw=1, ls="--")
    a2.annotate(f"optimum {best:.3f} M€", (max_t * 0.55, best), xytext=(0, -12),
                textcoords="offset points", fontsize=8, color=INK2)
    a2.set_ylim(48, best + 1)
    a2.set_ylabel("Best bound (M€)", color=INK)
    a2.set_title("Median lower bound over time", fontsize=11, color=INK)
    for ax in (a1, a2):
        _style(ax)
        ax.set_xlim(0, max_t * 1.12)
        ax.set_xlabel("Gurobi time (s)", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    for ax in (a1, a2):
        _place_labels(ax, labels[ax])
    fig.legend(handles=[plt.Line2D([], [], color=colors[n], lw=2, label=n) for n in names],
               loc="upper center", ncol=len(names), frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out, dpi=150)
    plt.close(fig)


def fig_time_to_optimal(m, names, colors, out):
    max_t = float(m.time_limit.max())
    fig, ax = plt.subplots(figsize=(9, 5))
    items = []
    for name in names:
        d = m[m.config == name]
        t = np.sort(d.time_to_optimal_s[np.isfinite(d.time_to_optimal_s)].to_numpy())
        lim = float(d.time_limit.max())
        xs = np.concatenate([[0], t, [lim]])
        ys = np.concatenate([[0], np.arange(1, len(t) + 1), [len(t)]]) / len(d) * 100
        ax.step(xs, ys, where="post", color=colors[name], lw=2)
        items.append((lim, ys[-1], f"{name}: {len(t)}/{len(d)}", colors[name]))
    ax.axvline(960, color=INK2, lw=0.8, ls=":")
    ax.annotate("16 min", (960, 50), xytext=(4, 0), textcoords="offset points", fontsize=8,
                color=INK2)
    _style(ax)
    ax.set_xlim(0, max_t * 1.25)
    ax.set_ylim(-2, 105)
    ax.set_xlabel("Gurobi time (s)", color=INK)
    ax.set_ylabel("Runs proved optimal (%)", color=INK)
    ax.set_title("Share of seeds proved optimal by time t (each line ends at its time limit)",
                 fontsize=11, color=INK)
    ax.legend(handles=[plt.Line2D([], [], color=colors[n], lw=2, label=n) for n in names],
              loc="center right", frameon=False, fontsize=9)
    fig.tight_layout()
    _place_labels(ax, items)
    fig.savefig(out, dpi=150)
    plt.close(fig)


def fig_gap_checkpoints(m, names, colors, out, times=(300, 600, 900)):
    fig, axes = plt.subplots(1, len(times), figsize=(13, 4.6), sharey=True)
    rng = np.random.default_rng(1)
    for ax, t in zip(axes, times):
        for i, name in enumerate(names):
            g = m.loc[m.config == name, f"gap_at_{t}s"].dropna().to_numpy() * 100
            x = i + rng.uniform(-0.18, 0.18, size=len(g))
            ax.scatter(x, g, s=36, color=colors[name], edgecolors="white", linewidths=1,
                       zorder=3)
            if len(g):
                med = np.median(g)
                ax.plot([i - 0.3, i + 0.3], [med, med], color=INK, lw=2, zorder=4)
        ax.set_xticks(range(len(names)), names, fontsize=9)
        ax.set_title(f"at {t} s", fontsize=11, color=INK)
        _style(ax)
        ax.grid(axis="x", visible=False)
    axes[0].set_ylabel("MIP gap (%)  (0 = proved optimal)", color=INK)
    fig.suptitle("Gap of every run at fixed times (black bar = median)", fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def write_markdown(cfg, m, summ, pair, extra, base, common_limit, out):
    names = list(summ.setting)
    designs = m.physical_design.nunique()
    seeds = sorted(m.seed.unique())
    L = [f"# {cfg['study']}: results summary", "",
         cfg.get("description", ""), "",
         f"- Instance: {cfg['case']}; {len(m)} runs = {len(names)} settings × "
         f"{len(seeds)} seeds ({seeds[0]}–{seeds[-1]}); {cfg['threads']} threads; "
         f"base options `{cfg['base_options']}`.",
         f"- Optimum: **{extra['best_known']:.4f} M€** (best proved objective).",
         f"- Network: every run returned the same physical cable network "
         f"({designs} distinct design{'s' if designs != 1 else ''} after ignoring the free, "
         f"interchangeable links between substations)."
         if designs == 1 else
         f"- Network: {designs} distinct physical cable networks across runs.",
         f"- All runs passed independent validation: {bool(m.validated.all())}.",
         "", "## By setting", "",
         "Medians with 95% bootstrap CIs over seeds. Censored = hit the time limit "
         "without proving optimality.", "",
         f"| Setting | Limit | Proved optimal | Within {common_limit:.0f} s | Time to optimal "
         f"| Gap at 300 s | Gap at 900 s | Time to 1% gap | Peak memory |",
         "|---|---|---|---|---|---|---|---|---|"]
    for _, r in summ.iterrows():  # dict-style access: some column names contain dots
        lim = r["time_limit_s"]

        def ci_t(prefix):
            v, lo, hi = (r[f"{prefix}_{k}"] for k in ("median", "ci_lo", "ci_hi"))
            return f"{fmt_time(v, lim)} [{fmt_time(lo, lim)}, {fmt_time(hi, lim)}]"

        def ci_g(prefix):
            v, lo, hi = (r[f"{prefix}_{k}"] for k in ("median", "ci_lo", "ci_hi"))
            return f"{fmt_pct(v)} [{fmt_pct(lo)}, {fmt_pct(hi)}]"
        within = r[f"proved_within_{common_limit:.0f}s"]
        L.append(f"| {r['setting']} | {lim:.0f} s | {r['proved_optimal']}/{r['runs']} "
                 f"| {within}/{r['runs']} | {ci_t('time_to_optimal')} | {ci_g('gap_at_300s')} "
                 f"| {ci_g('gap_at_900s')} | {ci_t('time_to_gap_0.01')} "
                 f"| {r['peak_mb_median']:.0f} MB |")
    L += ["", f"## Against {base} on the same seeds", "",
          "Time ratio = setting's time to optimal ÷ baseline's (below 1 = faster). "
          "Gap difference = setting − baseline (negative = better).", "",
          "| Setting | Faster / slower seeds | Sign test p | Median time ratio [95% CI] "
          "| Gap difference at 300 s | at 900 s |", "|---|---|---|---|---|---|"]
    for r in pair.itertuples():
        def rt(v):
            return "n/a" if math.isnan(v) else ("> limit" if math.isinf(v) else f"{v:.2f}×")

        def gd(t):
            g = [getattr(r, f"gap_diff_at_{t}s_{k}") for k in ("median", "ci_lo", "ci_hi")]
            return f"{100 * g[0]:+.2f} pp [{100 * g[1]:+.2f}, {100 * g[2]:+.2f}]"
        L.append(f"| {r.setting} | {r.faster_than_baseline} / {r.slower_than_baseline} "
                 f"| {r.sign_test_p:.2g} | {rt(r.time_ratio_median)} "
                 f"[{rt(r.time_ratio_ci_lo)}, {rt(r.time_ratio_ci_hi)}] | {gd(300)} | {gd(900)} |")
    L += ["", "## Figures", "",
          "- `fig_convergence.png`: median gap and bound over time with interquartile bands.",
          "- `fig_time_to_optimal.png`: share of seeds proved optimal by each time.",
          "- `fig_gap_checkpoints.png`: every run's gap at 300, 600 and 900 s.", "",
          "## Method notes", "",
          "- Seeds are the unit of replication; settings share seeds, so comparisons are paired.",
          "- CIs: 10,000 percentile-bootstrap resamples of seeds.",
          "- Censoring: a run stopped by its time limit has time to optimal > limit; "
          "medians and CI ends that land on such runs are shown as \"> limit\".",
          "- Gurobi is deterministic for a fixed seed and thread count, so a run that "
          "proved optimality at a shorter limit is identical under a longer one.",
          f"- Settings with different limits are compared at common times "
          f"(≤ {common_limit:.0f} s) and by success within {common_limit:.0f} s.", ""]
    out.write_text("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("config", type=Path)
    ap.add_argument("--baseline", default=None, help="setting to compare against (default: first)")
    a = ap.parse_args()
    cfg = json.loads(a.config.read_text())
    study_dir = BASE / "results" / "experiments" / cfg["study"]
    out_dir = BASE / "results" / "final" / cfg["study"]
    out_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(12345)

    m, extra = load_runs(study_dir, cfg)
    names = [n for n in cfg["configs"] if n in set(m.config)]
    base = a.baseline or names[0]
    colors = dict(zip(names, PALETTE))
    common_limit = float(cfg["time_limit"])

    summ = summarise(m, names, common_limit, rng)
    pair = paired(m, base, names, rng)
    m.to_csv(out_dir / "per_run_metrics.csv", index=False)
    summ.to_csv(out_dir / "summary_by_setting.csv", index=False)
    pair.to_csv(out_dir / f"paired_vs_{base}.csv", index=False)
    fig_convergence(m, extra, names, colors, out_dir / "fig_convergence.png")
    fig_time_to_optimal(m, names, colors, out_dir / "fig_time_to_optimal.png")
    fig_gap_checkpoints(m, names, colors, out_dir / "fig_gap_checkpoints.png")
    write_markdown(cfg, m, summ, pair, extra, base, common_limit, out_dir / "SUMMARY.md")
    print((out_dir / "SUMMARY.md").read_text())
    print(f"[analysis] wrote {out_dir}")


if __name__ == "__main__":
    main()
