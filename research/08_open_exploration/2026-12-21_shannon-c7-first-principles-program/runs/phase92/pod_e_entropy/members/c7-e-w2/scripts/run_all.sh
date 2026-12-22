#!/bin/sh
# Reproduce p92-w2 results (from member dir; pinned python, no bytecode, -W error).
set -e
PY="env CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error"
$PY scripts/01_explore.py > outputs/01_explore.log 2>&1
clang++ -O3 -std=c++17 -pthread -mcpu=native scripts/dp_closed.cpp -o outputs/dp_closed
./outputs/dp_closed outputs/D21.txt outputs/dp_closed_result.json 8 3 > /dev/null 2> outputs/dp_closed.log
$PY scripts/02_tight_highprec.py > outputs/02_tight_highprec.log 2>&1
$PY scripts/03_extra_checks.py > outputs/03_extra_checks.log 2>&1
$PY scripts/04_propagation.py > outputs/04_propagation.log 2>&1
# n12 validation
clang++ -O3 -std=c++17 -pthread -mcpu=native -DNVAL=12 scripts/dp_closed.cpp -o outputs/dp_closed_n12
./outputs/dp_closed_n12 outputs/D12.txt outputs/dp_closed_n12_result.json 8 3 > /dev/null 2> outputs/dp_closed_n12.log
