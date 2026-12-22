#!/bin/bash
cd "$(dirname "$0")"
PY="/opt/homebrew/opt/python@3.15/bin/python3"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OUT="../outputs"
run() {
  tag="$1"; mode="$2"; seed="$3"; sec="$4"; fp="$5"
  "$PY" -u -B -W error 03_search90.py --mode "$mode" --seconds "$sec" --seed "$seed" --tag "$tag" --fresh-prob "$fp" > "$OUT/03_${tag}.log" 2>&1 &
  echo $! >> "$OUT/03_wave_pids.txt"
}
: > "$OUT/03_wave_pids.txt"
run wA_gs  gauge_sa   907101 430 0.0
run wB_wi  wide_ils   907202 430 0.05
run wC_be  beam_evo   907303 430 0.0
run wD_cs  col_sa     907404 430 0.03
run wE_pi  polish_ils 907505 430 0.05
run wF_oi  order_ils  907606 430 0.0
run wG_cs2 col_sa     907707 430 0.0
wait
echo ALL_DONE > "$OUT/03_wave_done.txt"
