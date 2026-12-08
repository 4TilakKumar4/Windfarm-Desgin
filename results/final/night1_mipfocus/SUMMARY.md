# night1_mipfocus: results summary

Region A baseline: effect of Gurobi MIPFocus on time vs. gap. 4 settings x paired seeds 1-30, 11 threads, run sequentially. Time limit 16 min, except mipfocus3 at 30 min (it is close to proving optimality at 16 min; mipfocus1 is not, so it stays at 16 min).

- Instance: regionA; 120 runs = 4 settings × 30 seeds (1–30); 11 threads; base options `mip:bestbound=1 mipgap=0.0001`.
- Optimum: **54.9492 M€** (best proved objective).
- Network: every run returned the same physical cable network (1 distinct design after ignoring the free, interchangeable links between substations).
- All runs passed independent validation: True.

## By setting

Medians with 95% bootstrap CIs over seeds. Censored = hit the time limit without proving optimality.

| Setting | Limit | Proved optimal | Within 960 s | Time to optimal | Gap at 300 s | Gap at 900 s | Time to 1% gap | Peak memory |
|---|---|---|---|---|---|---|---|---|
| mipfocus0 | 960 s | 30/30 | 30/30 | 244 s [214 s, 279 s] | 0.00% [0.00%, 0.00%] | 0.00% [0.00%, 0.00%] | 240 s [212 s, 270 s] | 1381 MB |
| mipfocus1 | 960 s | 0/30 | 0/30 | > 960 s [> 960 s, > 960 s] | 8.28% [7.96%, 8.47%] | 6.86% [6.58%, 7.09%] | > 960 s [> 960 s, > 960 s] | 2500 MB |
| mipfocus2 | 960 s | 30/30 | 30/30 | 272 s [231 s, 295 s] | 0.00% [0.00%, 0.00%] | 0.00% [0.00%, 0.00%] | 265 s [225 s, 280 s] | 1457 MB |
| mipfocus3 | 1800 s | 22/30 | 13/30 | 1115 s [680 s, 1552 s] | 1.99% [1.77%, 2.11%] | 0.49% [0.01%, 0.91%] | 635 s [436 s, 828 s] | 2971 MB |

## Against mipfocus0 on the same seeds

Time ratio = setting's time to optimal ÷ baseline's (below 1 = faster). Gap difference = setting − baseline (negative = better).

| Setting | Faster / slower seeds | Sign test p | Median time ratio [95% CI] | Gap difference at 300 s | at 900 s |
|---|---|---|---|---|---|
| mipfocus1 | 0 / 30 | 1.9e-09 | > limit [> limit, > limit] | +7.97 pp [+7.69, +8.39] | +6.86 pp [+6.58, +7.09] |
| mipfocus2 | 13 / 17 | 0.58 | 1.10× [0.91×, 1.33×] | +0.00 pp [+0.00, +0.00] | +0.00 pp [+0.00, +0.00] |
| mipfocus3 | 1 / 29 | 5.8e-08 | 4.49× [3.42×, 6.12×] | +1.77 pp [+1.34, +1.99] | +0.49 pp [+0.01, +0.91] |

## Figures

- `fig_convergence.png`: median gap and bound over time with interquartile bands.
- `fig_time_to_optimal.png`: share of seeds proved optimal by each time.
- `fig_gap_checkpoints.png`: every run's gap at 300, 600 and 900 s.

## Method notes

- Seeds are the unit of replication; settings share seeds, so comparisons are paired.
- CIs: 10,000 percentile-bootstrap resamples of seeds.
- Censoring: a run stopped by its time limit has time to optimal > limit; medians and CI ends that land on such runs are shown as "> limit".
- Gurobi is deterministic for a fixed seed and thread count, so a run that proved optimality at a shorter limit is identical under a longer one.
- Settings with different limits are compared at common times (≤ 960 s) and by success within 960 s.
