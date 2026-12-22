#!/bin/bash
set -u
cd "$(dirname "$0")/.."
mkdir -p outputs/cpp_chunks
N=58825; K=8
pids=()
for i in $(seq 0 $((K-1))); do
  start=$(( i*N/K )); end=$(( (i+1)*N/K ))
  ./scripts/n21_scan_fast "$start" "$end" "outputs/cpp_chunks/chunk_${i}.csv" 2> "outputs/cpp_chunks/log_${i}.txt" &
  pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
echo "ALL_DONE fail=$fail"
wc -l outputs/cpp_chunks/chunk_*.csv
tail -n1 outputs/cpp_chunks/log_*.txt
