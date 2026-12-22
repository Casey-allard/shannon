# Submission — c7-pod-s/c7-s-w4, solve-phase102

**Scope:** `runs/phase102/pod_s_spectral/w4_independent_fullgain/` only. Prior dirs read-only.

## Results

- Exact D/weights: n24new D22755,span14,Z10.509473441956604;n30new D355543,span19,Z18.92239902041133. Full cost uses R21(c*t*) scalar table and target21γ=.946584634992052.
- Independent rank1 full-cost search: n24new Phase101 P1 v has full cost=.951597682026 (bad ±2 cosets; far above target); best full-cost is coordinate j13 cost=.9466020152669323,P1=.4968534945908391, above target1.738e−5. n30new best coordinate j22 cost=.9465940752991431,P1=.510190441133538, above target9.4403e−6. No full-cost<target or P1>p* found; factor structure covered in all-v search; no new map.
- Coverage: SA/ILS/known seeds not exhaustive rational BnB proof over all v; no rigorous full-gain upper bound closed; no counterexample; recurrence-only; no Rphi<=0; no Θ overclaim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_fullgain_search.py`; `outputs/01_fullgain_search.json`.
