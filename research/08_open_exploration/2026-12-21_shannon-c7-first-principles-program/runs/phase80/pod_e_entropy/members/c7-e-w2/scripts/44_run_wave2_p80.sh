#!/bin/bash
# Phase80 Pod E w2 wave2: peer-lift + second fresh random-gauge structural wave
# + exhaustive single-column replacement continuation (cols 0,20 remainder;
# col 3/6 partial shards) from the D7721 baseline. Fresh seeds 801013-801022.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-160}"
BEST=outputs/00_baseline_D7721.json
PEER="${2:-outputs/peer_poll/best_peer_candidate.json}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS peer=$PEER" > outputs/logs/_launch_wave2.txt
SEED_SRC="$BEST"
if [ -n "$PEER" ] && [ -f "$PEER" ]; then SEED_SRC="$PEER"; fi
# ---- peer-lift from w1 poll best (fresh seeds 801013-801015) ----
run l_colord1 scripts/03_search_p78g.py --role colorderg1 --seconds "$SECS" --seed 801013 --gauge --widepolish --init-candidate "$SEED_SRC" &
run l_anneal1 scripts/03_search_p78g.py --role anneal1 --seconds "$SECS" --seed 801014 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$SEED_SRC" &
run l_wide scripts/13_deep_order.py --role wide --tag w2_l_wide --seconds "$SECS" --seed 801015 --candidate "$SEED_SRC" &
run l_colord_r2 scripts/03_search_p78g.py --role colorderg2 --seconds "$SECS" --seed 801021 --gauge --widepolish --init-candidate outputs/00_peer_order_candidate_R2_p78.json &
# ---- continuation fresh-gauge structural search from baseline (801016-801020) ----
run c_colord1 scripts/03_search_p78g.py --role colorderg1 --seconds "$SECS" --seed 801016 --gauge --widepolish --init-candidate "$BEST" &
run c_anneal1 scripts/03_search_p78g.py --role anneal1 --seconds "$SECS" --seed 801017 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$BEST" &
run c_colsa1 scripts/03_search_p77.py --role colsa1 --candidate "$BEST" --seconds "$SECS" --seed 801018 &
run c_lahc scripts/13_deep_order.py --role lahc --tag w2_c_lahc --seconds "$SECS" --seed 801019 --candidate "$BEST" &
run c_evo2 scripts/13_deep_order.py --role evo2 --tag w2_c_evo2 --seconds "$SECS" --seed 801020 --candidate "$BEST" &
# ---- exhaustive column replacement continuation (tstart after phase78 frontier) ----
run cf0_rem_a scripts/14_colfull_shard.py --tag w2_cf0_rem_a --cols "0" --shard 0/2 --tstart 690 --seconds "$((SECS-2))" &
run cf0_rem_b scripts/14_colfull_shard.py --tag w2_cf0_rem_b --cols "0" --shard 1/2 --tstart 690 --seconds "$((SECS-2))" &
run cf20_rem_a scripts/14_colfull_shard.py --tag w2_cf20_rem_a --cols "20" --shard 0/2 --tstart 650 --seconds "$((SECS-2))" &
run cf20_rem_b scripts/14_colfull_shard.py --tag w2_cf20_rem_b --cols "20" --shard 1/2 --tstart 650 --seconds "$((SECS-2))" &
run cf3_a scripts/14_colfull_shard.py --tag w2_cf3_a --cols "3" --shard 0/2 --tend 2500 --seconds "$((SECS-2))" &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
