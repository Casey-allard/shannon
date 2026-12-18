#!/bin/sh
# Reproduce the gadget-seat checks. Run from anywhere; writes generated/.
set -eu
cd "$(dirname "$0")"
trap 'rm -f exact_mis cycle_dp' EXIT
g++ -O3 -march=native -std=c++17 -o exact_mis exact_mis.cpp
g++ -O3 -march=native -std=c++17 -o cycle_dp cycle_dp.cpp
python3 -B gadget_checks.py summary
for g in c5 c5sq c7 c7sq c7barsq g27 c7xc5 c7xc7bar c7xkm2 c7xkm3 kneser_5_2 kneser_6_2 kneser_7_2 kneser_7_3 c7xkneser_5_2 c7xkneser_6_2 c7xkneser_7_2; do
  python3 -B gadget_checks.py emit "$g" >/dev/null
  ./exact_mis "generated/$g.edgelist" | tee "generated/${g}_alpha.json"
done
python3 -B g27_slice_dp.py
python3 -B division_table.py >/dev/null
echo "ALL GADGET CHECKS DONE"
