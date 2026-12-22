#!/bin/bash
# Phase74 Pod E w1 post-phase: complete low-count column enumeration and run
# the exhaustive small-neighbourhood sweeps with free cores after main search.
set -u
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
SECS="${1:-240}"
PYX="$(dirname "$(readlink -f "$PY" 2>/dev/null || echo "$PY")")/python3"
rm -f outputs/queue/presweep.jsonl outputs/states/state_presweep.json
echo "POST-PHASE LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_post_launch.txt
"$PY" -u -B -W error scripts/02b_presweep_p74.py > outputs/logs/presweep.log 2>&1 &
echo "presweep exit=$? $(date +%H:%M:%S)" >> outputs/logs/_post_exits.txt
C1=$("$PY" -c "import json;print(json.load(open('outputs/states/state_colfull1.json'))['colfull']['0']['tested'])" 2>/dev/null || echo 0)
C2=$("$PY" -c "import json;print(json.load(open('outputs/states/state_colfull2.json'))['colfull']['14']['tested'])" 2>/dev/null || echo 0)
echo "resume col0=$C1 col14=$C2" >> outputs/logs/_post_launch.txt
"$PY" -u -B -W error scripts/02c_colfull_tail_p74.py --role colfull_tailA --cols 20,4,3,10,8,16,11,15 --seconds "$SECS" > outputs/logs/colfull_tailA.log 2>&1 &
echo "tailA exit=$? $(date +%H:%M:%S)" >> outputs/logs/_post_exits.txt
"$PY" -u -B -W error scripts/02c_colfull_tail_p74.py --role colfull_tailB --cols 2,9 --seconds "$SECS" > outputs/logs/colfull_tailB.log 2>&1 &
echo "tailB exit=$? $(date +%H:%M:%S)" >> outputs/logs/_post_exits.txt
"$PY" -u -B -W error scripts/02c_colfull_tail_p74.py --role colfull_tailC --cols 0 --resume "colfull1:0:$C1" --seconds "$SECS" > outputs/logs/colfull_tailC.log 2>&1 &
echo "tailC exit=$? $(date +%H:%M:%S)" >> outputs/logs/_post_exits.txt
"$PY" -u -B -W error scripts/02c_colfull_tail_p74.py --role colfull_tailD --cols 14 --resume "colfull2:14:$C2" --seconds "$SECS" > outputs/logs/colfull_tailD.log 2>&1 &
echo "tailD exit=$? $(date +%H:%M:%S)" >> outputs/logs/_post_exits.txt
wait
echo "POST ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_post_exits.txt
