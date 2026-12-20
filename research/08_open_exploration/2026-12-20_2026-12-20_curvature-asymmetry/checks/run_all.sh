#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export CUDA_VISIBLE_DEVICES=""
export PYTHONDONTWRITEBYTECODE=1
python3 -B -W error verify_rank_homotopy.py
python3 -B -W error verify_combinatorial_candidates.py
python3 -B -W error verify_convex_corner_candidates.py
