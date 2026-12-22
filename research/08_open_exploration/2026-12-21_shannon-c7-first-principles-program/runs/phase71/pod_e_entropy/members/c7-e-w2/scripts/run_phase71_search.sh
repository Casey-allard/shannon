#!/bin/bash
# Launch Phase71 w2 multi-role search ensemble under pinned Python.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(dirname "$HERE")"
OUT="$ROOT/outputs"
cd "$ROOT" || exit 1
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
SECONDS_BUDGET="${1:-420}"
$PY -B -W error scripts/03_search_n18.py --seconds "$SECONDS_BUDGET" --roles 0,1,2,3,6 --tag phase71w2 > outputs/03_run.log 2>&1 &
P1=$!
$PY -B -W error scripts/04_order_sa.py --seconds "$SECONDS_BUDGET" --seed 2026127108 --index 8 > outputs/04_run_8.log 2>&1 &
P2=$!
$PY -B -W error scripts/04_order_sa.py --seconds "$SECONDS_BUDGET" --seed 2026127118 --index 18 > outputs/04_run_18.log 2>&1 &
P3=$!
$PY -B -W error scripts/05_lift_peer_n15.py --seconds "$SECONDS_BUDGET" > outputs/05_run.log 2>&1 &
P4=$!
wait $P1; E1=$?
wait $P2; E2=$?
wait $P3; E3=$?
wait $P4; E4=$?
echo "ALLDONE direct=$E1 order8=$E2 order18=$E3 lift=$E4 wall=$(date +%s)"
