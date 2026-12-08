# Variable neighborhood search (Part A)

`vns.py` is a metaheuristic for the cost-only problem. It keeps the team's first heuristic (greedy build, turbine moves, junction insertion) and adds two things: junction removal and a random shake. It needs Python 3 and `numpy` only (no AMPL, no Gurobi).

```bash
python heuristics/vns.py regionA --time 20 --seeds 1 2 3 4 5
python heuristics/vns.py regionB --time 43 --seeds 1 2 3 4 5
```

Each run writes to `results/vns/`:

| File | Content |
|---|---|
| `<case>_seed<k>_nodes.csv` | chosen vertices (turbines, junctions, substations) |
| `<case>_seed<k>_edges.csv` | chosen cables and their costs |
| `<case>_seed<k>_summary.json` | cost, energy, turbine and junction IDs, times, settings, cost-over-time history |
| `<case>_runs.csv` | one line per seed |

`results/` is ignored by git. The runs reported below were copied to `results/final/vns/`, which is tracked.

## The method in plain words

**The fact everything rests on.** The data has a direct cable between every pair of vertices, and a direct cable is never more expensive than a detour (checked on both regions). So once the set of vertices is fixed, the cheapest wiring is the minimum spanning tree (MST) on them. The search therefore only decides **which turbines to build**; the cables follow. The substations are already linked for free, so they are treated as one point, "the grid".

**Steps**

1. **Greedy build** (Uri). Keep adding the turbine with the lowest (turbine cost + cable to the nearest built vertex) per GWh until the quota is met.
2. **Local search** (Uri's five moves). Try changes to the turbine set, price each by MST, take the best improving one. The kinds of change are tried from simplest to largest, and after any improvement the search goes back to the simplest:

   | # | Move | What it does |
   |---|---|---|
   | 1 | drop | remove one turbine |
   | 2 | add | add one turbine |
   | 3 | swap | replace one turbine by an unbuilt one |
   | 4 | two for one | replace two turbines by one unbuilt one |
   | 5 | one for two | replace one turbine by two unbuilt ones |

3. **Junctions.** Add the single junction that shortens the cables the most and repeat (Uri). Then remove every junction that stopped helping (new, from the literature).
4. **VNS loop** (new). The local search stops at a local optimum. To escape it:
   - **shake**: swap `k` random built turbines for `k` random unbuilt ones (refill greedily if the quota is missed);
   - run steps 2 and 3 again;
   - if the result is cheaper, keep it and set `k = 1`; otherwise `k = k + 1` (back to 1 after `k_max = 6`);
   - stop at the time limit.

Every finished design is checked from the raw data: all cables exist, all substations are in, the network is connected with no cycles, the quota is met, and the cost is recomputed.

## Results

All runs on the same laptop, single process, seeds 1 to 5. Data loading (about 1 s for Region B) is not included in the times.

### Region B, same time budget

The first heuristic notebook (Uri's branch, unchanged) was rerun on this laptop: 5.8 s to load the data and build the graph, 43.4 s of search, cost 260.5979. The VNS was given the same 43 s.

| Method | Cost (M€) | Turbines | Junctions | Time to reach it |
|---|---|---|---|---|
| First heuristic (Uri's notebook) | 260.5979 | 45 | 9 | 43.4 s |
| Same steps in `vns.py`, plus junction removal, no shake | 260.2589 | 45 | 7 | 1.4 s |
| VNS, 43 s limit, 5 seeds | **260.0254** on every seed | 46 | 6 | 2.8–10.7 s |

The VNS design costs 0.57 M€ (0.22%) less than the first heuristic: cables 60.80 + turbines 199.23, energy 301.04 GWh against the 300 GWh quota. All five seeds returned the same design.

Where the 0.57 M€ comes from:

- 0.09 from trying one more junction than the notebook's candidate list reached;
- 0.25 from removing junctions that stopped helping;
- 0.23 from the shake (it changes which turbines are built: 46 instead of 45, with shorter cables).

**Gap.** Gap = (our cost − lower bound) / our cost. The lower bound itself is not in the repository yet. If the reported 1.15% was measured against 260.5979, the lower bound is about 257.60 and the VNS design is within about 0.93% of it. Replace this with the exact number once the lower bound is available.

### Region A

| Method | Cost (M€) | Time |
|---|---|---|
| Baseline MILP (Gurobi, Tilak's study, different computer) | 54.9492, proved optimal | about 244 s |
| Steps 1 to 3 without the shake | 57.1218 | under 0.1 s |
| VNS, 20 s limit, 5 seeds | **54.9492** on every seed | 0.3–11.4 s |

The VNS returns the same network as the proven optimum (turbines 123, 126, 129, 130, 131, 133, 136, 137, 139 and junctions 76, 82).

### Why Region A needs the shake

The local search trades high-energy turbines for cheaper-to-connect ones until the design sits exactly on the quota with 10 turbines. From there no single move can get down to 9 turbines, although the optimum has 9. A random swap of several turbines breaks out of that state.

## Ideas that were tested and not kept

Ten seeds each, 5 s on Region A and 30 s on Region B, five variants running in parallel (so these times are slower than the tables above).

| Variant | Region A: seeds at the optimum | Region B: seeds at 260.0254 |
|---|---|---|
| Random-swap shake (the method above) | 8 / 10 | 8 / 10 |
| + "group" move: add a turbine with its nearest unbuilt neighbours, then drop | 8 / 10 | 8 / 10 |
| Destroy and repair: cut a branch of the tree, refill greedily | 0 / 10 | 10 / 10 |
| Destroy and repair: cut a branch, refill by an exact knapsack | 0 / 10 | 10 / 10 |
| All of the above together | 6 / 10 | 10 / 10 |

No variant found a design cheaper than 260.0254 on Region B or cheaper than the optimum on Region A. They differ only in how often they get there within a short time limit. With the full time limits above, the simple method reached the best cost on all seeds, so the extra moves were left out.

Also tested without any gain:

- **Remove `k` random turbines and refill greedily** (large neighborhood search). Stuck at 57.01 on Region A in every run: the greedy refill is deterministic and rebuilds the same kind of design.
- **Remove a geographic cluster and refill greedily.** Same result.
- **More junction candidates** (all 1,566 instead of the nearest 200) and **moving a junction to a neighbouring one.** No change on Region B.
- **Pricing turbine moves with the current junctions kept in place.** No change on Region B.
- **A 150 s run with larger shakes** (`k_max = 12`). Still 260.0254.
- **Clarke-Wright savings.** The savings table in the first notebook is informative but is not used to build a design; the MST already shares cables in the best way for a given set of vertices.

## Where the ideas come from

Collected in a short literature review; check each reference before citing it in the report.

- Basic VNS with `k` random moves as the shake, as used for wind-farm cable routing: Cazzaro, Fischetti and Fischetti (2020), Applied Energy 278, https://doi.org/10.1016/j.apenergy.2020.115617
- Vertex insert, remove and swap priced by MST: Fu and Hao (2017), Knowledge-Based Systems 128, https://doi.org/10.1016/j.knosys.2017.04.010
- Removing several vertices and reinserting several at once, with a knapsack to choose them (the tested branch and knapsack variants): Fu and Hao (2015), INFORMS Journal on Computing 27(2), https://doi.org/10.1287/ijoc.2014.0622
- Junction insertion and elimination: Uchoa and Werneck (2012), ACM Journal of Experimental Algorithmics, https://doi.org/10.1145/2133803.2184448
- The problem and data: Pedersen, Weinand, Syranidou and Rehfeldt (2024), https://arxiv.org/abs/2304.09658
