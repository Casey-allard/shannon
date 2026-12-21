#!/bin/bash
# Poll the concurrently-written Pod A directory for new content for ~10 minutes.
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
OUT="$ROOT/runs/phase0/pod_v_verify/c7-v-w5/outputs/pod_a_poll.log"
PA="$ROOT/runs/phase0/pod_a_algebraic"
echo "=== poll start $(date) ===" >> "$OUT"
prev=""
for i in $(seq 1 30); do
  cur=$(find "$PA" -type f -not -path '*/__pycache__/*' -exec stat -f '%m %z %N' {} \; 2>/dev/null | sort)
  if [ "$cur" != "$prev" ]; then
    echo "--- $(date '+%H:%M:%S') snapshot $i ---" >> "$OUT"
    echo "$cur" | sed "s#$PA/##" >> "$OUT"
    prev="$cur"
  fi
  sleep 20
done
echo "=== poll end $(date) ===" >> "$OUT"
