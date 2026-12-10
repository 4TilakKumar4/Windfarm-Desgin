# Windfarm-Desgin

OR7310 project: choose which wind turbines to build and how to connect them with cables so that a yearly energy quota is met at the lowest investment cost.

- **Cost-only problem:** develop and evaluate a method for selecting turbines and cable connections that meets the energy target at low cost.
- **Landscape problem:** extend the method to account for landscape impact and study the trade-off between cost and scenic disruption.

The course handout (data, baseline AMPL model, starter notebook and solution checker) is kept unchanged in `Provided Materials/`; read its README for the problem definition and data dictionary. Everything we build lives at the repository root.

## Repository layout

```
Windfarm-Desgin/
├── start_here.ipynb        main notebook: load a case, solve, validate, export results
├── models/
│   ├── quota_steiner.mod             cost-only model (from the handout)
│   └── quota_steiner_landscape.mod   landscape model: minimise alpha*Cost + (1-alpha)*Impact
├── datasets/
│   ├── tiny/               4-node example (tiny.dat, tiny.run), objective 8
│   ├── regionA/            regionA.dat, regionA_landscape.dat
│   └── regionB/            regionB.dat, regionB_landscape.dat (not in git, see Setup)
├── scripts/
│   ├── project_helpers.py         solution checker and result export (from the handout)
│   ├── heuristics.py              savings heuristic and VNS
│   ├── landscape_heuristics.py    savings + VNS over the alpha sweep, both regions
│   ├── visualize_solution.py      map of a solved network
│   └── visualize_instance.py      plots of the problem data itself
├── experiments/            batch runner for solver-settings studies, analysis, phone alerts
├── results/
│   ├── final/              everything cited in the report (see "For the report" below)
│   └── experiments/        raw solver-settings runs
└── Provided Materials/     original course handout, untouched
```

## Setup

1. Create and activate a virtual environment, then install the dependencies:
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate          # Windows: .venv\Scripts\activate
   pip install -r requirements.txt
   ```
2. AMPL and Gurobi: use the licensed course installation. In the notebook, set `AMPL_FOLDER` to the AMPL folder, or leave it as `None` if AMPL is on your PATH or installed through `amplpy.modules`. Never commit license files.
3. Region B data (about 36 MB per file) is not tracked at the root. Copy it from the handout once:
   ```bash
   cp "Provided Materials/datasets/regionB/"*.dat datasets/regionB/
   ```
4. Open the **repository root** in VS Code, open `start_here.ipynb` and select the `.venv` kernel. Run all cells with `CASE = "tiny"` first (expected objective 8), then `regionA`.

## Running things

All commands are run from the repository root (on Windows use `.venv\Scripts\python`).

| What | Command | Output |
|---|---|---|
| Exact model (notebook) | `start_here.ipynb` | `results/<case>_nodes.csv`, `_edges.csv`, `_summary.json` |
| Cost-only heuristics | `.venv/bin/python scripts/heuristics.py regionB --method vns --time 120 --seeds 1 2 3` | `results/<case>_<method>_*` |
| Landscape heuristics | `.venv/bin/python scripts/landscape_heuristics.py regionB --vns-time 300` | `results/landscape_heuristics/` |
| Publish landscape heuristics | `.venv/bin/python scripts/landscape_heuristics.py regionA --publish` | `results/final/landscape_heuristics/` |
| Solution map | `.venv/bin/python scripts/visualize_solution.py regionA --tag regionA_vns` | `results/<tag>_solution.png` |
| Problem-data plots | `.venv/bin/python scripts/visualize_instance.py regionA` | `results/instance/` |
| AMPL console only | `cd datasets/tiny && ampl tiny.run` | |

Every heuristic design is written back into the AMPL model (its variables fixed to the design), solved by Gurobi and passed through the handout's checker `export_and_validate`, so heuristic results are validated exactly like exact ones.

### Solver-settings experiments

`experiments/` runs a set of solver settings across many random seeds, one after another, and records every run. It can run unattended overnight.

```bash
cd experiments
../.venv/bin/python run_experiments.py configs/night1_mipfocus.json --dry-run   # show the queue
./start_overnight.sh configs/night1_mipfocus.json                              # start in background
../.venv/bin/python run_experiments.py configs/night1_mipfocus.json --watch     # follow Gurobi logs live
../.venv/bin/python analyze_experiments.py configs/night1_mipfocus.json         # write results/final/<study>/
```

- **Config files** set the case, the settings to compare, the seeds, time limits and a hard stop.
- **Resuming:** re-running the same command skips finished runs; if a time limit is raised, only runs stopped by the old limit are repeated.
- **Keep the Mac awake:** `start_overnight.sh` blocks sleep with `caffeinate`. Keep the lid open and the charger connected.
- **Stop a study:** `pkill -f run_experiments.py; pkill -x gurobi`.
- **Phone alerts (optional):** `notify_server.py` relays progress to the [ntfy](https://ntfy.sh) app; each person sets their own topic in `~/.windfarm_notify.json`.

## Methods (for the report)

**Exact model.** The handout's single-commodity flow formulation (`models/quota_steiner.mod`): binary vertex and edge variables, flow from a root substation with capacity M = |V| − 1 on every selected edge, and the energy quota. The landscape model (`models/quota_steiner_landscape.mod`) adds the impact data (cable impact `h`, turbine scenicness `s_turbine`) and minimises alpha·Cost + (1 − alpha)·Impact for alpha in {1, 0.9, 0.75, 0.5, 0.25, 0.1, 0}.

**Heuristics** (`scripts/heuristics.py`). Both build a tree from the substations and price it as turbine costs + minimum spanning tree over the selected vertices.
- *Savings:* greedy cost-per-GWh and knapsack starts, local search over the turbine set (drop, add, swap, 2→1, 1→2), then junction insertion.
- *VNS:* the same building blocks plus random "shakes" of growing size (up to 6) to escape local optima; run with several seeds, best design kept.
- For the landscape problem the same code runs on blended prices: cable alpha·c + (1 − alpha)·h, turbine alpha·w + (1 − alpha)·s.

**Maps.** The data have no coordinates, only pairwise cable costs. Turbines and junctions are placed by classical multidimensional scaling of the cable-cost matrix; substations, whose zero-cost links are not distances, are placed afterwards by least-squares trilateration. Both steps are closed-form, so the layout is computed once per region and reused by every map. The costs between turbines and junctions embed exactly in two dimensions (third eigenvalue 0, median distance error 0.00%); substations fit less well (worst median error 17.5% in Region A, 15.5% in Region B). The map is a planar embedding of the cost data, not a geographic map: it assumes cost proportional to straight-line distance and has no elevation, scale in M€ of cable, and arbitrary orientation. It is used only for illustration.

## Results (for the report)

All costs in M€; impact in the units of the supplied landscape data.

### Cost-only

| | Region A | Region B |
|---|---|---|
| Gurobi, exact model | **54.9492, proven optimal** (9 turbines, 70.09 GWh) | no solution: the model (~4 M rows) exceeds memory |
| Savings | 54.9492 (2.9 s) | 260.5979 (120 s) |
| VNS | 54.9492, every seed (best found in ≤ 2.2 s) | **260.0254**, every one of 5 seeds (best found in ≤ 7 s), 46 turbines |

**Solver settings** (`night1_mipfocus`, Region A, Gurobi MIPFocus 0–3 × 30 seeds; [SUMMARY](results/final/night1_mipfocus/SUMMARY.md)):

| Setting | Proved optimal | Median time to prove optimality |
|---|---|---|
| MIPFocus 0 (default) | 30/30 | 244 s |
| MIPFocus 2 | 30/30 | 272 s (statistically tied with default) |
| MIPFocus 3 | 22/30 within 30 min | about 4.5× slower |
| MIPFocus 1 | 0/30 within 16 min | gap still about 6.9% at 900 s |

The optimal design is found within the first minute; the remaining time goes into proving it. Every run returned the same physical cable network.

### Landscape, Region A

Savings, VNS and Gurobi give the **same, proven optimal** design at every alpha:

| alpha | Objective | Cost | Impact | Turbines |
|---|---|---|---|---|
| 1 | 54.95 | 54.95 | 132.25 | 9 |
| 0.9 | 62.51 | 55.35 | 126.99 | 9 |
| 0.75 | 71.50 | 57.14 | 114.59 | 10 |
| 0.5 | 85.83 | 57.77 | 113.89 | 10 |
| 0.25, 0.1, 0 | 99.15, 106.99, 112.21 | 59.96 | 112.21 | 10 |

- **Trade-off:** +5.0 M€ (+9%) cuts impact by 15%; most of it comes early (alpha 0.75: +2.2 M€ for −13%).

### Landscape, Region B

| alpha | Savings objective | VNS objective | VNS cost | VNS impact | VNS turbines |
|---|---|---|---|---|---|
| 1 | 260.60 | 260.03 | 260.03 | 699.17 | 46 |
| 0.9 | 308.51 | 304.12 | 260.27 | 698.76 | 46 |
| 0.75 | 373.70 | 369.66 | 260.24 | 697.91 | 46 |
| 0.5 | 482.08 | 478.28 | 263.27 | 693.29 | 46 |
| 0.25 | 589.30 | 585.04 | 263.26 | 692.30 | 46 |
| 0.1 | 651.07 | 648.69 | 268.32 | 690.95 | 46 |
| 0 | 693.64 | 690.12 | 275.93 | 690.12 | 47 |

- **VNS beats savings at every alpha** (0.2–1.5% lower objective).
- **The Region B trade-off is flat:** impact falls only 1.3% (699.2 → 690.1) while cost rises 6% (260.0 → 275.9).
- **More VNS time changed little:** 300 s per seed reproduced the 30 s results except at alpha = 0.
- **The exact landscape model cannot be solved for Region B:** presolve alone takes ~2 min and then the 18 GB machine runs out of memory.

### Computation times

Every run's time, with its source file: [results/final/computation_times.md](results/final/computation_times.md).

## For the report: where things are

| Report item | File |
|---|---|
| Problem data figures (site map, turbine economics, connections, landscape) | `results/final/instance/` |
| Cost-only optimum, Region A (map, solution) | `results/final/baseline/regionA_*` |
| Cost-only heuristic designs (maps, nodes, edges, turbine tables) | `results/final/heuristics/` |
| VNS seed study | `results/final/heuristics/vns_seeds/region*_runs.csv` |
| Solver-settings study (tables, figures) | `results/final/night1_mipfocus/` |
| Landscape sweep, Gurobi, Region A (trade-off, maps) | `results/final/landscape_sweep/` |
| Landscape sweep, heuristics, both regions (tables, trade-off plots, maps) | `results/final/landscape_heuristics/` |
| Computation times | `results/final/computation_times.md` |

## Sources

The instance data accompany the wind-farm quota Steiner tree study by Pedersen, Rehfeldt, Weinand and Syranidou:

- Paper: https://arxiv.org/abs/2304.09658
- Dataset: https://doi.org/10.5281/zenodo.10600575
