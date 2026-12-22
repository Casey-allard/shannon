#!/bin/bash
# Phase78 Pod E w2 wave2: complete exact shear/single sweep, colfull shards for
# remaining small/medium cols, peer-R2-order seeded gauge/anneal/colsa.
set -u
cd "$(dirname "$0")/.."
SECS="${1:-140}"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
BEST=outputs/00_baseline_D7721.json
PEER=outputs/00_peer_order_candidate_R2.json
mkdir -p outputs/logs outputs/states outputs/queue outputs/history outputs/peer_poll
run() { local role="$1"; shift; "$PY" -u -B -W error "$@" > "outputs/logs/${role}.log" 2>&1; echo "$role exit=$? $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt; }
rm -f outputs/logs/_exits_wave2.txt
echo "LAUNCH $(date +%H:%M:%S) secs=$SECS" > outputs/logs/_launch_wave2.txt
run sh_shearA scripts/13_exact_sweep.py --mode shear --jrange 0:11 --tag shearA --seconds "$SECS" &
run sh_shearB scripts/13_exact_sweep.py --mode shear --jrange 11:21 --tag shearB --seconds "$SECS" &
run sh_single scripts/13_exact_sweep.py --mode single --jrange 0:21 --tag single --seconds "$SECS" &
run cf0_a scripts/14_colfull_shard.py --tag w2_cf0a --cols "0" --shard 0/2 --seconds "$((SECS-3))" &
run cf0_b scripts/14_colfull_shard.py --tag w2_cf0b --cols "0" --shard 1/2 --seconds "$((SECS-3))" &
run cf20_a scripts/14_colfull_shard.py --tag w2_cf20a --cols "20" --shard 0/2 --seconds "$((SECS-3))" &
run cf20_b scripts/14_colfull_shard.py --tag w2_cf20b --cols "20" --shard 1/2 --seconds "$((SECS-3))" &
run cf_med scripts/14_colfull_shard.py --tag w2_cf_med --cols "10,2,18" --shard 0/1 --seconds "$((SECS-3))" &
run g_colord_peer scripts/03_search_p78g.py --role colorderg1 --seconds "$SECS" --seed 783001 --gauge --widepolish --init-candidate "$PEER" &
run g_anneal_peer scripts/03_search_p78g.py --role anneal1 --seconds "$SECS" --seed 783002 --gauge --widepolish --wide-thresh 0.012 --bigkick --init-candidate "$PEER" &
run colsa_peer scripts/03_search_p77.py --role colsa1 --candidate "$PEER" --seconds "$SECS" --seed 783003 &
run o_wide_peer scripts/13_deep_order.py --role wide --tag w2_o_wide_peer --seconds "$SECS" --seed 783004 --candidate "$PEER" &
wait
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_wave2.txt
