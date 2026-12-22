#!/bin/bash
# c7-e-w5 Phase-67 peer-output watcher: logs metadata of peer files as they appear.
# Writes only under members/c7-e-w5/outputs/.
RUNS="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase67/pod_e_entropy/members"
OUT="$RUNS/c7-e-w5/outputs"
LOG="$OUT/peer_watch.log"
MARK="$OUT/.peer_watch_marker"
touch "$MARK"
echo "watch_start $(date '+%Y-%m-%dT%H:%M:%S%z')" >> "$LOG"
for i in $(seq 1 240); do
  sleep 10
  for d in c7-e-w1 c7-e-w2 c7-e-w3 c7-e-w4 c7-pod-e; do
    find "$RUNS/$d" -type f -newer "$MARK" 2>/dev/null | while read -r f; do
      echo "$(date '+%Y-%m-%dT%H:%M:%S%z') NEW_OR_MOD $f size=$(stat -f '%z' "$f" 2>/dev/null)" >> "$LOG"
    done
  done
  touch "$MARK"
done
echo "watch_end $(date '+%Y-%m-%dT%H:%M:%S%z')" >> "$LOG"
