#!/bin/bash
# Poll phase1 Pod A directory for new/changed content; 60 iterations x 15s = 15 min.
ROOT="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program"
OUT="$ROOT/runs/phase1/pod_v_verify/c7-v-w5/outputs/pod_a_poll.log"
PA="$ROOT/runs/phase1/pod_a_algebraic"
echo "=== poll start $(date) ===" >> "$OUT"
prev=""
for i in $(seq 1 60); do
  cur=$(find "$PA" -type f -not -path '*/__pycache__/*' -exec stat -f '%m %z %N' {} \; 2>/dev/null | sort)
  if [ "$cur" != "$prev" ]; then
    echo "--- $(date '+%H:%M:%S') snapshot $i ---" >> "$OUT"
    if [ -z "$cur" ]; then echo "(pod_a dir absent or empty)" >> "$OUT"; else echo "$cur" | sed "s#$PA/##" >> "$OUT"; fi
    prev="$cur"
  fi
  sleep 15
done
echo "=== poll end $(date) ===" >> "$OUT"
