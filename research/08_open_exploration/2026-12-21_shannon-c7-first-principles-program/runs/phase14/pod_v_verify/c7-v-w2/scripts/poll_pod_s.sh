#!/bin/bash
# Poll Pod S directory every INTERVAL seconds for DURATION seconds; log to LOG.
POD="$1"; LOG="$2"; DUR="${3:-1500}"; INTERVAL="${4:-20}"
mkdir -p "$(dirname "$LOG")"
END=$((SECONDS + DUR))
while [ "$SECONDS" -lt "$END" ]; do
  {
    echo "=== poll $(date '+%Y-%m-%d %H:%M:%S %Z') ==="
    if [ -d "$POD" ]; then
      find "$POD" -type f -exec stat -f '%Sm %z %N' -t '%H:%M:%S' {} \; 2>/dev/null | sort -k3
    else
      echo "(pod dir missing)"
    fi
  } >> "$LOG"
  sleep "$INTERVAL"
done
echo "=== poller done $(date '+%H:%M:%S') ===" >> "$LOG"
