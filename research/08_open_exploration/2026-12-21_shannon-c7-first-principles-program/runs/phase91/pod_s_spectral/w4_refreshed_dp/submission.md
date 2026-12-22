# Submission — c7-pod-s/c7-s-w4, solve-phase91

**Scope:** `runs/phase91/pod_s_spectral/w4_refreshed_dp/` only. Prior dirs read-only.

## Results

- Refreshed additive DP n=0..240 with primitives L3,F6,C9new,A12,B15,N18,M21; full metrics/ranks/D/Z/Cfull in outputs/01_refreshed_dp.json.
- n57=2M+B Rphi=2.581280576387225 (expected exact); n60=2M+N Rphi=2.713944323996268 exact. Both identical in noC DP (same decomposition), so newly recorded prior additive minima, NOT new improvements. Prior search phase69-90 found no explicit additive n57/n60/n69/n90 minima (phase84 n57 was audit count; phase89 says n60+ not targeted).
- n27old=M+F 1.243745214509477, n27new=N+C 1.2391139908767408, improvement .004631223632736. Explicit blockdiag 9x27 rank9,D97243,Z14.101930717569,hitting via product blocks all7^27-1.
- n27-driven n=27+21k (k=2..10,n69..237) decomp [N18,C9new]+k*M21; constant improvement vs noC .004631223632736; n69=3.132909611212979,n90=4.079807421381099,n111=5.026705231549217,n132=5.973603041717336,n153=6.920500851885455,n174=7.867398662053574,n195=8.814296472221693,n216=9.761194282389813,n237=10.708092092557932; all D/rank/Z/Cfull/R2/RJ/Rfull/E/target in JSON.
- Distinct n30/C9-driven sequence n=9+21k (n30,51,72..219) decomp C9new+k*M21; improvement vs noC .009106814717144. No Rphi≤0; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_refreshed_dp.py`; `outputs/01_refreshed_dp.json`.
