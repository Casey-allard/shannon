#!/bin/bash
# Launch Phase81 w1 search workers (fresh seeds 811001-811008), wall budget $1 seconds.
cd "$(dirname "$0")/.."
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
SECS=${1:-60}
declare -a roles=(sa21 sa21low ils21 lahc21 evo21 beam21 sa27c sa27d)
i=0
: > outputs/logs/_exits_search.txt
for role in "${roles[@]}"; do
  seed=$((811001+i))
  $PY -B -W error scripts/search_orders.py --role "$role" --seed "$seed" --seconds "$SECS" > "outputs/logs/${role}.log" 2>&1 &
  echo "$role $seed $!" >> outputs/logs/_launch_search.txt
  i=$((i+1))
done
wait
i=0
for role in "${roles[@]}"; do
  echo "$role exit ok" >> outputs/logs/_exits_search.txt
  i=$((i+1))
done
echo "ALL DONE $(date +%H:%M:%S)" >> outputs/logs/_exits_search.txt
