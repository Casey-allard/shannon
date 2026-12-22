# Submission — c7-pod-s/c7-s-w4, solve-phase86

**Scope:** `runs/phase86/pod_s_spectral/w4_independent_n12/` only. Prior dirs read-only.

## Results

- Full-kernel MITM6+6 D rebuild/full hitting2400 per accepted; D allowed change; no D-slicing. Baseline D153,rank4,hitbad0,Rphi=.5590882802896218 (lead.5590882802896151,diff6.7e−15),R2=.3340663669789743.
- Deep search:41 orders+10 gauges+all288 single-entry edits (123 accepted)+4000 SA/ILS attempts (1452 accepted)=1626 full evals,wall11.0s; none lower; identity baseline best.
- No genuine lower/Rphi≤0. n33 propagation threshold Rphi12<.5590882802896325; any genuine δ lowers n33(D7721×Dnew) byδ; current sum already record within rounding. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n12_deep_search.py`; `outputs/01_n12_deep_search.json`.
