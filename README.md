# Windfarm-Desgin

OR7310 project: choose which wind turbines to build and how to connect them with cables so that a yearly energy quota is met at the lowest investment cost.

- **Part A:** develop and evaluate a method for selecting turbines and cable connections that meets the energy target at low cost.
- **Part B:** extend the method to account for landscape impact and study the trade-off between cost and scenic disruption.

The course handout (data, baseline AMPL model, starter notebook and solution checker) is kept unchanged in `Provided Materials/`; read its README for the problem definition, data dictionary and Part B instructions. Everything we build lives at the repository root.

## Repository layout

```
Windfarm-Desgin/
├── start_here.ipynb        main notebook: load a case, solve, validate, export results
├── models/
│   └── quota_steiner.mod   baseline integer programming model (from the handout)
├── datasets/
│   ├── tiny/               4-node example (tiny.dat, tiny.run), objective 8
│   ├── regionA/            regionA.dat, regionA_landscape.dat
│   └── regionB/            regionB.dat, regionB_landscape.dat (not in git, see Setup)
├── scripts/
│   ├── project_helpers.py      solution checker and result export (from the handout)
│   ├── visualize_solution.py   map of a solved network
│   └── visualize_instance.py   plots of the problem data itself (no solution needed)
├── experiments/            batch runner for solver-settings studies, analysis, phone alerts
│   └── configs/            one JSON file per study
├── results/                solutions, figures and study outputs
│   ├── experiments/        raw study runs (logs, per-run metrics)
│   └── final/              summaries and figures to cite in the report
│       ├── baseline/       cost-only solutions (tiny, Region A) and the Region B heuristic
│       └── instance/       problem-data figures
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

**Notebook.** `start_here.ipynb` solves the selected case and writes `results/<case>_nodes.csv`, `_edges.csv` and `_summary.json`. It uses Gurobi's default search settings, which the study below found to be the fastest.

**Solution map.** Draws the solved network from those result files:
```bash
.venv/bin/python scripts/visualize_solution.py regionA      # -> results/regionA_solution.png
```

**Problem-data plots.** Site map, turbine economics, connection costs and Part B landscape data:
```bash
.venv/bin/python scripts/visualize_instance.py regionA      # -> results/instance/
```

The data has no coordinates, so both scripts rebuild a map from the cable costs (cable cost is proportional to length). The map is exact for turbines and junctions, approximate for substations, has arbitrary orientation, and is scaled in M€ of cable rather than kilometres.

**AMPL console only.** `cd datasets/tiny && ampl tiny.run`

## Solver-settings experiments

`experiments/` runs a set of solver settings across many random seeds, one after another, and records every run. It can run unattended overnight.

```bash
cd experiments
../.venv/bin/python run_experiments.py configs/night1_mipfocus.json --dry-run   # show the queue
./start_overnight.sh configs/night1_mipfocus.json                              # start in background
../.venv/bin/python run_experiments.py configs/night1_mipfocus.json --watch     # follow Gurobi logs live
../.venv/bin/python analyze_experiments.py configs/night1_mipfocus.json         # write results/final/<study>/
```

- **Config files** set the case, the settings to compare, the seeds, time limits (one default plus optional per-setting overrides) and a hard stop.
- **Resuming:** re-running the same command skips finished runs. If a time limit is raised, only runs that were stopped by the old limit are repeated.
- **Keep the Mac awake:** `start_overnight.sh` blocks sleep with `caffeinate`. Keep the lid open and the charger connected.
- **Stop a study:** `pkill -f run_experiments.py; pkill -x gurobi`. The second command ends the current solve so the runner can exit.
- **Phone alerts (optional):** `notify_server.py` relays progress and problems to the [ntfy](https://ntfy.sh) app. Each person picks their own topic in `~/.windfarm_notify.json` (outside the repo). Test it with `python notify_server.py --test`.

The analysis reports medians with 95% bootstrap confidence intervals over seeds. Runs that hit their time limit are treated as censored, not dropped, and each setting is compared with the baseline on the same seeds.

## Results so far

**Region A, baseline model**
- **Optimum:** 54.9492 M€, proved optimal: 9 turbines, 70.09 GWh against the 70 GWh quota.
- **The cable network is the same in every run.** Every seed and setting returned the same physical network. Runs differ only in which zero-cost links between substations they list, and those links are interchangeable.

**Study `night1_mipfocus`:** Gurobi MIPFocus 0–3 × 30 seeds, 11 threads. Full write-up: [results/final/night1_mipfocus/SUMMARY.md](results/final/night1_mipfocus/SUMMARY.md).

| Setting | Proved optimal | Median time to prove optimality |
|---|---|---|
| MIPFocus 0 (default) | 30/30 | 244 s |
| MIPFocus 2 | 30/30 | 272 s (statistically tied with default) |
| MIPFocus 3 | 22/30 within 30 min | about 4.5× slower than default |
| MIPFocus 1 | 0/30 within 16 min | gap still about 6.9% at 900 s |

The best design is found within the first minute; the remaining time goes into proving no better design exists. The default setting does that fastest, so the notebook uses it.

**What the data shows** (see `results/final/instance/`):
- **Turbine cost is almost constant** (4.33–4.37 M€ in Region A), so what separates sites is their energy output and their distance from the network. Cables are about 30% of the optimal cost.
- **Region B is much harder.** Its quota is 74% of all available energy (Region A's is 44%), and it has about 125 times as many possible cables.

## Sources

The instance data accompany the wind-farm quota Steiner tree study by Pedersen, Rehfeldt, Weinand and Syranidou:

- Paper: https://arxiv.org/abs/2304.09658
- Dataset: https://doi.org/10.5281/zenodo.10600575
