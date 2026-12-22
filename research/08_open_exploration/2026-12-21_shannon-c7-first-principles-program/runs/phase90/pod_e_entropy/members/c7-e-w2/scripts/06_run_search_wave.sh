#!/bin/bash
# p90-w2 deep fresh search wave: 8 workers x 420s (FULL budget), seeds 900101..900108
# distinct from prior phase blocks (87xxxx/88xxxx/89xxxx). Fresh random-gauge moves
# (GL(3,7) row perturbations / shears / scalings / multi-column / order / polish).
set -u
PY="env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error"
SECONDS_BUDGET="${1:-420}"
run() { local tag="$1"; shift; $PY scripts/05_search90.py --tag "$tag" --seconds "$SECONDS_BUDGET" "$@" > "outputs/05_${tag}.log" 2>&1 & }
run p90_w2_sa_wide_900101 --strategy sa --wide --seed 900101 --T0 0.03 --T1 0.0001
run p90_w2_struct_900102 --strategy struct --seed 900102 --T0 0.03 --T1 0.0002
run p90_w2_colsa_900103 --strategy colsa --seed 900103 --q 8 --T0 0.03 --T1 0.0001 --restart 20000
run p90_w2_ils_wide_900104 --strategy ils --wide --seed 900104 --samples 100 --T0 0.03 --T1 0.0001
run p90_w2_beam_wide_900105 --strategy beam --seed 900105 --beam 24 --beam_k 6 --beam_mode wide
run p90_w2_evo_900106 --strategy evo --seed 900106 --popsize 20
run p90_w2_polish_900107 --strategy polish --seed 900107 --wide --T0 0.03 --T1 0.0001
run p90_w2_order_900108 --strategy order --seed 900108 --T0 0.03 --T1 0.0001 --restart 20000
wait
echo "p90_w2 wave complete budget=${SECONDS_BUDGET}s"
