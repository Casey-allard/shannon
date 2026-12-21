#!/bin/bash
R2="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod3_d10_push/agents/qd-p3-w06"
W="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod3_lower_bound/agents/qd-p3-w02/witness_d10_M134753_canonicalPS.json"
cd "$R2"
for spec in "14981:(0, 0, 0, 6, 3)" "14636:(0, 0, 5, 2, 1)" "14414:(0, 2, 1, 1, 2)" "14123:(0, 0, 1, 5, 5)" "12531:(0, 3, 5, 6, 5)" "11619:(3, 4, 0, 3, 5)"; do
  bits="${spec%%:*}"; ex="${spec##*:}"
  echo "=== launching bits $bits at $(date +%T)"
  CUDA_VISIBLE_DEVICES="" timeout 150 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/local_highs_r2.py \
    --witness "$W" --tag "M134753_bits${bits}" --bits "$bits" --time 130 --mode partial \
    --out "outputs/milp_M134753_bits${bits}_partial.json" > "outputs/milp_M134753_bits${bits}_partial.log" 2>&1
  echo "exit bits $bits = $?"
done
echo ALL_DONE
