#!/bin/bash
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
SECS=${1:-200}
LIMIT=${2:-10000}
$PY -B -W error 03_search86.py --mode gauge_sa --seconds "$SECS" --seed 860101 --tag gsA > ../outputs/logs/03_gsA.log 2>&1 &
P1=$!
$PY -B -W error 03_search86.py --mode wide_ils --seconds "$SECS" --seed 860202 --tag wiA > ../outputs/logs/03_wiA.log 2>&1 &
P2=$!
$PY -B -W error 03_search86.py --mode beam_evo --seconds "$SECS" --seed 860303 --tag beA > ../outputs/logs/03_beA.log 2>&1 &
P3=$!
$PY -B -W error 03_search86.py --mode col_sa --seconds "$SECS" --seed 860404 --tag csA > ../outputs/logs/03_csA.log 2>&1 &
P4=$!
for id in 0 1 2 3; do
  $PY -B -W error 02b_pairrepl.py --tag "pe$id" --mode exhaust --limit "$LIMIT" --workers 4 --worker-id "$id" --audit 12 > "../outputs/logs/02b_pe$id.log" 2>&1 &
done
wait
echo "ALL_WORKERS_DONE $(date +%H:%M:%S)"
