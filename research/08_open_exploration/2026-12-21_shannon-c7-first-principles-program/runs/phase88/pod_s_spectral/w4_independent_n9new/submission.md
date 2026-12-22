# Submission — c7-pod-s/c7-s-w4, solve-phase88

**Scope:** `runs/phase88/pod_s_spectral/w4_independent_n9new/` only. Prior dirs read-only.

## Results

- Full-kernel MITM4+5 D rebuild/full hitting342 per accepted; D allowed change; no D-slicing. Baseline K9new D41,rank3,hitbad0,Rphi=.4270261299565197 (lead.42702612995651834,diff1.4e−15),R2=.24943751747963439.
- Fresh deep search:48 orders+12 gauges+all162 single-entry (65 accepted)+10000 SA/ILS attempts (3415 accepted)=3540 full evals,wall18.1s; none lower; baseline identity best.
- No genuine lower/Rphi≤0. n30 M+C new record1.3739239401246374 lowers by any genuine Δ>0; no lower found. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n9new_deep_search.py`; `outputs/01_n9new_deep_search.json`.
