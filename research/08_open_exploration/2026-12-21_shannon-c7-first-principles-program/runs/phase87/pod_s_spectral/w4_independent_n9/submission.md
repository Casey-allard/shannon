# Submission — c7-pod-s/c7-s-w4, solve-phase87

**Scope:** `runs/phase87/pod_s_spectral/w4_independent_n9/` only. Prior dirs read-only.

## Results

- Full-kernel MITM4+5 D rebuild/full hitting342 per accepted; D allowed change; no D-slicing. Baseline D41,rank3,hitbad0,Rphi=.4296827911491292 (lead.429682791149131,diff−1.8e−15 rounding),R2=.26145148765147996.
- Deep search:48 orders+12 rowGL3/column gauges+all162 single-entry edits (47 accepted)+10000 SA/ILS attempts (3639 accepted)=3746 full evals,wall23.5s; none lower; identity baseline best.
- No genuine lower/Rphi≤0. n30 M+C additive1.3765806013172502 lowers by anyΔ>0; throws below B² min1.3749699121019736 only if Δ>.001610689215; no lower found. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n9_deep_search.py`; `outputs/01_n9_deep_search.json`.
