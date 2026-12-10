# Landscape sweep with the heuristics

Cost against landscape impact for the savings heuristic and VNS (scripts/landscape_heuristics.py). Objective: alpha * Cost + (1 - alpha) * Impact, so alpha = 1 is cost only and alpha = 0 is impact only. Every design was fixed in models/quota_steiner_landscape.mod and checked by export_and_validate.

## regionA

Trade-off plot: `regionA_tradeoff.png`. Full table: `regionA_alpha_sweep.csv`. Maps: `maps/regionA_<method>_alpha<a>_solution.png`.

| alpha | method | cost (M EUR) | impact | objective | turbines | seconds | Gurobi objective | above Gurobi |
|---|---|---|---|---|---|---|---|---|
| 1 | savings | 54.9492 | 132.2542 | 54.9492 | 9 | 2 | 54.9492 | +0.000% |
| 1 | vns | 54.9492 | 132.2542 | 54.9492 | 9 | 30 | 54.9492 | +0.000% |
| 0.9 | savings | 55.3489 | 126.9886 | 62.5129 | 9 | 1 | 62.5129 | +0.000% |
| 0.9 | vns | 55.3489 | 126.9886 | 62.5129 | 9 | 30 | 62.5129 | +0.000% |
| 0.75 | savings | 57.1379 | 114.5913 | 71.5012 | 10 | 3 | 71.5012 | +0.000% |
| 0.75 | vns | 57.1379 | 114.5913 | 71.5012 | 10 | 30 | 71.5012 | +0.000% |
| 0.5 | savings | 57.7672 | 113.8947 | 85.8309 | 10 | 3 | 85.8309 | +0.000% |
| 0.5 | vns | 57.7672 | 113.8947 | 85.8309 | 10 | 30 | 85.8309 | +0.000% |
| 0.25 | savings | 59.9568 | 112.2144 | 99.1500 | 10 | 2 | 99.1500 | +0.000% |
| 0.25 | vns | 59.9568 | 112.2144 | 99.1500 | 10 | 30 | 99.1500 | +0.000% |
| 0.1 | savings | 59.9568 | 112.2144 | 106.9886 | 10 | 2 | 106.9886 | +0.000% |
| 0.1 | vns | 59.9568 | 112.2144 | 106.9886 | 10 | 30 | 106.9886 | +0.000% |
| 0 | savings | 59.9568 | 112.2144 | 112.2144 | 10 | 2 | 112.2144 | +0.000% |
| 0 | vns | 59.9568 | 112.2144 | 112.2144 | 10 | 30 | 112.2144 | +0.000% |

Largest gap to the Gurobi optimum over all runs: 0.000%.

## regionB

Trade-off plot: `regionB_tradeoff.png`. Full table: `regionB_alpha_sweep.csv`. Maps: `maps/regionB_<method>_alpha<a>_solution.png`.

| alpha | method | cost (M EUR) | impact | objective | turbines | seconds |
|---|---|---|---|---|---|---|
| 1 | savings | 260.5979 | 716.2917 | 260.5979 | 45 | 118 |
| 1 | vns | 260.0254 | 699.1703 | 260.0254 | 46 | 903 |
| 0.9 | savings | 264.3913 | 705.5863 | 308.5108 | 45 | 97 |
| 0.9 | vns | 260.2694 | 698.7591 | 304.1183 | 46 | 903 |
| 0.75 | savings | 264.1839 | 702.2623 | 373.7035 | 45 | 104 |
| 0.75 | vns | 260.2410 | 697.9138 | 369.6592 | 46 | 903 |
| 0.5 | savings | 267.2804 | 696.8791 | 482.0797 | 45 | 104 |
| 0.5 | vns | 263.2720 | 693.2930 | 478.2825 | 46 | 902 |
| 0.25 | savings | 269.8803 | 695.7742 | 589.3008 | 45 | 131 |
| 0.25 | vns | 263.2565 | 692.3009 | 585.0398 | 46 | 903 |
| 0.1 | savings | 267.9894 | 693.6382 | 651.0733 | 46 | 96 |
| 0.1 | vns | 268.3228 | 690.9494 | 648.6868 | 46 | 902 |
| 0 | savings | 267.9894 | 693.6382 | 693.6382 | 46 | 96 |
| 0 | vns | 275.9309 | 690.1151 | 690.1151 | 47 | 903 |
