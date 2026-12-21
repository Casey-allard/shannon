#!/usr/bin/env bash
# Bounded polling loop: refresh Pod-6 verifier results and the independent exact
# Round-2 witness audit every SLEEP seconds. Writes only inside this directory.
set -uo pipefail
cd "$(dirname "$0")"

PY="/opt/homebrew/opt/python@3.15/bin/python3"
N="${1:-12}"
SLEEP="${2:-45}"
run() {
  CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    "$PY" -B -W error "$@"
}

for i in $(seq 1 "$N"); do
  {
    echo "===== poll_iteration=$i at $(date -u +%Y-%m-%dT%H:%M:%SZ) ====="
    run pod6_audit.py > pod6_audit_output.txt 2>&1
    echo "pod6_audit_exit=$?"
    cat pod6_audit_output.txt
    old=$(jq 'length' scan_history_round2.json 2>/dev/null || echo 0)
    next=$((old + 1))
    run audit_round2.py > "scan_output_round2_${next}.txt" 2>&1
    echo "audit_round2_exit=$? scan_index=${next}"
    cat "scan_output_round2_${next}.txt"
  } | tee -a poll_log.txt
  if [ "$i" -lt "$N" ]; then
    sleep "$SLEEP"
  fi
done
echo "===== poll loop finished at $(date -u +%Y-%m-%dT%H:%M:%SZ) ====="
