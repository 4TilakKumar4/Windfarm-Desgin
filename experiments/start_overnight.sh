#!/bin/zsh
# Start the notification server and an experiment study in the background.
# Both survive closing VS Code or the terminal. caffeinate keeps the Mac awake
# while the study runs (the lid must stay open and the charger connected).
#
#   ./start_overnight.sh                       # runs configs/night1_mipfocus.json
#   ./start_overnight.sh configs/other.json
set -e
cd "$(dirname "$0")"
PY=../.venv/bin/python
CONFIG=${1:-configs/night1_mipfocus.json}
STUDY=$($PY -c "import json,sys; print(json.load(open(sys.argv[1]))['study'])" "$CONFIG")
OUT=../results/experiments/$STUDY
mkdir -p "$OUT"

if ! curl -s -o /dev/null http://127.0.0.1:8765/status; then
  nohup $PY -u notify_server.py >> "$OUT/notify_server.out" 2>&1 &
  sleep 2
  echo "Notification server started (log: $OUT/notify_server.out)"
else
  echo "Notification server already running"
fi

nohup caffeinate -ims $PY -u run_experiments.py "$CONFIG" >> "$OUT/runner.out" 2>&1 &
echo "Study '$STUDY' started, runner PID $!"
echo
echo "Watch live Gurobi logs:  $PY run_experiments.py $CONFIG --watch"
echo "Runner output:           tail -f $OUT/runner.out"
echo "Status page:             http://localhost:8765/"
echo "Stop the study:          pkill -f run_experiments.py; pkill -x gurobi   (the second command ends the current solve so the runner can exit)"
