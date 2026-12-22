# Submission — c7-pod-s/c7-s-w4, solve-phase90

**Scope:** `runs/phase90/pod_s_spectral/w4_independent_n9_kopt/` only. Prior dirs read-only.

## Results

- Full-kernel MITM4+5 D rebuild/full hitting342 every candidate; D/rank allowed change; no D-slicing. Seeds A and B independently verified identical D47,rank3,hitbad0, Rphi=.41896528721671067 (lead.41896528721671098,diff−3e−16),R2=.1427565657923504.
- Deep fresh search around both A,B:56 orders+12 gauges+all324 single-entry edits (92 accepted)+12000 SA/ILS attempts (3232 accepted, alternating A/B restarts, larger neighborhoods)=3392 full evals,wall25.0s; none lower; baseline A best.
- No genuine lower/Rphi≤0. Propagation if lowerΔ: n30 1.3658630973848302, n48 2.186011801045, n51 2.312760907553 each lower byΔ; no update. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n9AB_deep_search.py`; `outputs/01_n9AB_deep_search.json`.
