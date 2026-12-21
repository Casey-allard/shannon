#!/bin/bash
R2="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod3_d10_push/agents/qd-p3-w06"
W="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
cd "$R2"
for bits in 14636 14414 14123 12531 11619 16807; do
  echo "=== launching bits $bits at $(date +%T)"
  CUDA_VISIBLE_DEVICES="" timeout 55 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/local_highs_r2.py \
    --witness "$W" --tag "M134753_bits${bits}" --bits "$bits" --time 45 --mode partial \
    --out "outputs/milp_M134753_bits${bits}_partial.json" > "outputs/milp_M134753_bits${bits}_partial.log" 2>&1
  echo "exit bits $bits = $? at $(date +%T)"
done
echo ALL_DONE
