# Submission — c7-pod-s/c7-s-w4, solve-phase85

**Scope:** `runs/phase85/pod_s_spectral/w4_independent_n15/` only. Prior dirs read-only.

## Results

- Full-kernel MITM7+8 D rebuild+full hitting16806 per accepted candidate; D allowed change; no D-slicing. Baseline D563,rank5,hitbad0,Rphi=.6874849560509926 (lead.6874849560509868,diff5.8e−15),R2=.4250354480634222.
- Run1:44 orders+10 gauges+260 structural attempts ->92 accepted full MITM,146 total evals,wall2.0s; no lower. Run2 deeper:44 orders+10 gauges+1600 SA attempts ->550 accepted full MITM,604 total evals,wall12.8s; no lower; identity baseline best.
- No genuine lower Rphi/no Rphi≤0. n30=n15² current sum1.3749699121019736 at record within rounding; any genuine δ lowers n30 by2δ; n36=n21+n15 current sum1.634382766219106 at record within rounding; threshold n15<.687484956051013. No propagation improvement. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_n15_gauge_search.py`, `scripts/02_n15_deep_sa.py`; `outputs/01_n15_gauge_search.json`, `outputs/02_n15_deep_sa.json`.
