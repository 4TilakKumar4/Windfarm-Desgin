# Computation times

All runs on one Apple Silicon Mac: 11 threads, 18 GB RAM, Gurobi 14.0.0 through AMPL. Times are wall-clock seconds as recorded in each run's summary file or log. For the heuristics, the time is mostly a fixed budget (the time limit), so **time to best** (when the final design was first found) is the better measure of speed.

## 1. Cost-only problem

| Region | Method | Settings | Time | Result | Source |
|---|---|---|---|---|---|
| tiny | Gurobi (base model) | default | 0.06 s | 8.0, optimal | final/baseline/tiny_summary.json |
| A | Gurobi (base model) | MIPFocus=1, limit 3600 s | 2,369 s | 54.9492, gap 4.77% (not proven) | final/baseline/regionA_summary.json |
| A | Gurobi, solver-settings study | MIPFocus=0 (default), 30 seeds | median 244 s to proven optimum (95% CI 214–279 s) | 54.9492, 30/30 proven | final/night1_mipfocus/ |
| A | Gurobi, solver-settings study | MIPFocus=2, 30 seeds | median 272 s (CI 231–295 s) | 30/30 proven | final/night1_mipfocus/ |
| A | Gurobi, solver-settings study | MIPFocus=3, limit 1800 s, 30 seeds | median 1,115 s (CI 680–1,552 s) | 22/30 proven | final/night1_mipfocus/ |
| A | Gurobi, solver-settings study | MIPFocus=1, limit 960 s, 30 seeds | > 960 s | 0/30 proven, gap 6.9% at 900 s | final/night1_mipfocus/ |
| A | Savings heuristic | — | 2.9 s | 54.9492 (optimal) | final/heuristics/regionA_savings_summary.json |
| A | VNS | 3 seeds × 30 s | 90 s total; time to best 0.2–2.2 s per seed | 54.9492 (optimal), every seed | final/heuristics/vns_seeds/regionA_runs.csv |
| B | Savings heuristic | VND local search | 120 s | 260.5979 | final/heuristics/regionB_savings_summary.json |
| B | VNS | 3 seeds × 120 s | 361 s total | 260.0254 | final/heuristics/regionB_vns_summary.json |
| B | VNS, seed study | 5 seeds × 120 s | 120 s per seed; time to best 2.0–7.0 s | 260.0254, every seed | final/heuristics/vns_seeds/regionB_runs.csv |

Checking one heuristic design in AMPL (fix the design, solve, validate) takes about 6 s for Region B.

## 2. Landscape study (alpha * Cost + (1 - alpha) * Impact)

### Region A, Gurobi (weighted sweep, all proven optimal)

| alpha | 1 | 0.9 | 0.75 | 0.5 | 0.25 | 0.1 | 0 |
|---|---|---|---|---|---|---|---|
| time (s) | 248.1 | 187.3 | 112.9 | 72.1 | 31.4 | 42.6 | 31.2 |

Total: 726 s. Source: landscape_sweep/regionA_alpha*_summary.json.

### Heuristics per alpha (seconds)

| Region | Method | Budget | 1 | 0.9 | 0.75 | 0.5 | 0.25 | 0.1 | 0 | Total |
|---|---|---|---|---|---|---|---|---|---|---|
| A | savings | — | 2.0 | 1.3 | 2.7 | 2.5 | 2.0 | 2.2 | 2.4 | 15 s |
| A | VNS | 3 × 10 s | 30 | 30 | 30 | 30 | 30 | 30 | 30 | 210 s |
| B | savings | — | 118 | 97 | 104 | 104 | 131 | 96 | 96 | 747 s |
| B | VNS (overnight) | 3 × 300 s | 903 | 903 | 903 | 902 | 903 | 903 | 903 | 6,319 s (1.8 h) |
| B | VNS (first run) | 3 × 30 s | 90 | 90 | 90 | 90 | 90 | 90 | 90 | 633 s |

Region A heuristics match the Gurobi optimum at every alpha in both runs. Sources: landscape_heuristics/ and landscape_heuristics_prev/ (`<region>_alpha_sweep.csv`).

## 3. Attempts that did not finish

| Run | Time | Outcome | Source |
|---|---|---|---|
| Region B landscape model, Gurobi, alpha 1, with presolve | 117 s | presolve took 116 s, then the memory limit was reached | landscape_sweep/regionB_alpha1_try1_presolve_memlimit.log |
| Region B landscape model, no presolve, concurrent LP | stopped at 7.7 s (last logged segment) | interrupted, bound 0 | landscape_sweep/regionB_alpha1_try2_nopresolve_concurrentLP.log |
| Region B landscape model, no presolve, dual simplex | stopped at 7.2 s (last logged segment) | interrupted, bound 0 | landscape_sweep/regionB_alpha1_try3_nopresolve_dualsimplex.log |

## Overall

| Work | Total time |
|---|---|
| Solver-settings study (120 Gurobi runs, Region A) | 21.8 h of solver time (MIPFocus 0: 2.1 h, 1: 8.0 h, 2: 2.3 h, 3: 9.4 h), run over more than one session |
| Region A landscape: Gurobi sweep | 0.2 h |
| Heuristics, cost-only, both regions | about 10 min |
| Heuristics, landscape, both regions, both runs | about 2.1 h |
