#!/bin/bash
# p89-w2 deep fresh search wave: 7 workers x 300s, seeds 891101..891107 (distinct from w1 890xxx block)
set -u
PY="env CUDA_VISIBLE_DEVICES='' PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error"
run() { local tag="$1"; shift; $PY scripts/05_search89.py --tag "$tag" --seconds 300 "$@" > "outputs/05_${tag}.log" 2>&1 & }
run p89_w2_sa_wide_891101 --strategy sa --wide --seed 891101 --T0 0.02 --T1 0.0002
run p89_w2_struct_891102 --strategy struct --seed 891102 --T0 0.02 --T1 0.0005
run p89_w2_colsa_891103 --strategy colsa --seed 891103 --q 6 --T0 0.02 --T1 0.0002 --restart 30000
run p89_w2_ils_wide_891104 --strategy ils --wide --seed 891104 --samples 80 --T0 0.02 --T1 0.0002
run p89_w2_beam_wide_891105 --strategy beam --seed 891105 --beam 20 --beam_k 6 --beam_mode wide
run p89_w2_evo_891106 --strategy evo --seed 891106 --popsize 16
run p89_w2_colsa_q10_891107 --strategy colsa --seed 891107 --q 10 --T0 0.03 --T1 0.0003 --restart 20000
wait
