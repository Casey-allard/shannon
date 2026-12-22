#!/bin/bash
# Phase76 Pod E w1: deep multi-start search from the current n21 D7633 record
# (R_phi Decimal70 .96067973174180403964..., rank7, piv[0,1,2,3,4,5,13],
# bad0/823542).  Usage: bash scripts/02_run_all.sh [seconds]
set -u
cd "$(dirname "$0")/.."
SECS="${1:-300}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history
run() { local role="$1" seed="$2"; shift 2; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits.txt; }
rm -f outputs/logs/_exits.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch.txt
run order1 761001 scripts/03_search_p74.py --role order1 --seconds "$SECS" --seed 761001 &
run order2 762002 scripts/03_search_p74.py --role order2 --seconds "$SECS" --seed 762002 &
run order3 763003 scripts/03_search_p74.py --role order3 --seconds "$SECS" --seed 763003 &
run annealorder1 764004 scripts/03_search_p74.py --role annealorder1 --seconds "$SECS" --seed 764004 &
run colorder1 765005 scripts/03_search_p74.py --role colorder1 --seconds "$SECS" --seed 765005 &
run colsa1 766006 scripts/03_search_p74.py --role colsa1 --seconds "$SECS" --seed 766006 &
run presweep 76002 scripts/02b_presweep_p76.py --seconds "$SECS" --mode all --seed 76002 &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits.txt
