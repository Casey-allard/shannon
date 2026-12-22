#!/bin/bash
cd "$(dirname "$0")/.."
PY="/opt/homebrew/opt/python@3.15/bin/python3"
SECS="${1:-180}"
LOGS=outputs/search/logs
mkdir -p "$LOGS"
run() {
  role="$1"; strat="$2"; seed="$3"; k="${4:-5}"
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 "$PY" -B -W error scripts/05_search.py --role "$role" --strategy "$strat" --seed "$seed" --seconds "$SECS" --k "$k" > "$LOGS/${role}_${seed}.log" 2>&1 &
}
run w1ls1 ls 81001 &
run w1ls2 ls 81002 &
run w1ils1 ils 81003 &
run w1ils2 ils 81004 &
run w1sa1 sa 81005 &
run w1sa2 sa 81006 &
run w1evo1 evo 81007 &
run w1sub1 subset 81008 5 &
wait
echo done > outputs/search/wave1.done
