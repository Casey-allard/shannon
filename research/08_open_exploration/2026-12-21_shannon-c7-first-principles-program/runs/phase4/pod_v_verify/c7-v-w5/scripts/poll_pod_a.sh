#!/bin/bash
D="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$D/../../../.." && pwd)"
while true; do
  echo "===== $(date '+%H:%M:%S') =====" >> "$D/outputs/pod_a_poll.log"
  find "$ROOT/runs/phase4/pod_a_algebraic" -type f -exec stat -f '%Sm %z %N' -t '%H:%M:%S' {} \; 2>/dev/null | sort >> "$D/outputs/pod_a_poll.log"
  sleep 20
done
