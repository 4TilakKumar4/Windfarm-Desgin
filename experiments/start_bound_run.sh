#!/bin/bash
# Long Gurobi run on Region B, started from the VNS design, to find a lower bound.
#
# What it does:
#   1. Works out a Gurobi time limit so the solve stops at STOP_AT (default 07:45),
#      leaving time to validate and save the result before 08:00.
#   2. Runs scripts/heuristics.py: VNS (one seed, 20 s) builds the starting design,
#      then Gurobi improves it with the faster root settings:
#        presolve=0         presolve removed nothing on this model and took 2 minutes
#        method=2           barrier only, instead of three LP methods sharing the threads
#        crossover=0        requested, but Gurobi ignores it for a MIP root (log warning)
#        softmemlimit=17    Gurobi stops cleanly (keeping its result) above 17 GB (of 18);
#                           14 GB was too low: crossover after the root barrier needed more
#        nodefilestart=3    branch-and-bound nodes beyond 3 GB are written to disk
#   3. Keeps the Mac awake with caffeinate while the run lasts.
#   4. Starts watch_overnight.py, which pushes progress to ntfy.
#
# Both processes run detached, so closing the terminal does not stop them.
# Keep the charger connected and the lid open.
#
# Usage (from the repository root):  experiments/start_bound_run.sh [HH:MM]
# Stop it:                            pkill -f "tag regionB_vns_overnight"; pkill -x gurobi

set -euo pipefail
cd "$(dirname "$0")/.."

STOP_AT="${1:-07:45}"
TAG="regionB_vns_overnight"
NODEDIR="$PWD/results/nodefiles"
mkdir -p "$NODEDIR"

stop_epoch=$(date -j -f "%Y-%m-%d %H:%M" "$(date +%Y-%m-%d) $STOP_AT" +%s)
now=$(date +%s)
if [ "$stop_epoch" -le "$now" ]; then
    stop_epoch=$((stop_epoch + 86400))           # the stop time is tomorrow
fi
# About 1 minute goes to loading the data and running VNS before Gurobi starts.
limit=$((stop_epoch - now - 60))
echo "Gurobi time limit: $limit s (stops about $STOP_AT)"

nohup caffeinate -ims .venv/bin/python scripts/heuristics.py regionB --method vns \
    --seeds 1 --time 20 --gurobi-time "$limit" --tag "$TAG" \
    --gurobi-options "presolve=0 method=2 crossover=0 softmemlimit=17 nodefilestart=3 nodefiledir=$NODEDIR" \
    > "results/${TAG}_run.out" 2>&1 &
run_pid=$!
echo "Run started: pid $run_pid, output in results/${TAG}_run.out"

nohup .venv/bin/python experiments/watch_overnight.py --pid "$run_pid" \
    --log "results/${TAG}_gurobi.log" --mem-alert 16 > "results/${TAG}_watch.out" 2>&1 &
echo "Watcher started: pid $!, output in results/${TAG}_watch.out"
