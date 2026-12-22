# Submission — c7-pod-s/c7-s-w4, Phase 43 (task-198)

**Scope:** `runs/phase43/pod_s_spectral/w4_P5_local_search/` only. Prior dirs read-only.

## Results

- Enumerated all2801 projective F7^5 lines;1360 hitting. Evaluated all dim1 hitting-line crystals (D5∩K⊥ recursion).
- New lower line minima than reference line(1,2,3,0,0) R2=1.488450032659,Rphi=1.632356445116,D27:
  - best R2 line [0,1,3,2,2]: R2=1.286922578024,Rphi=1.501033679800,RJ=1.235223732407,Rfull=1.406787399908,D33;
  - best Rphi line [1,3,2,2,2]: Rphi=1.486162931279,R2=1.306001904161,RJ=1.244529935737,Rfull=1.451641301183,D33.
- Coset-simplex local mixtures/kernel perturbations: 3 lines (reference/bestR2/bestRphi) ×142 tests (6 cosets×7 eps +100 random Dirichlet q over7 cosets)=426; all strictly above baseline; δ0 local min along every coset direction.
- Distinct-line crystal mixtures: 3 pairs (topR2/topRphi/reference) ×5 t=15 arbitrary-P5 evaluations; all much worse (R2 1.5338–2.0230,Rphi1.7746–2.2089). No improvement.
- Known n5 product baseline H×p2 R2=.392719957157,Rphi=.584176013899 remains much lower; best line does not beat product; **no R2/Rphi≤0, no drop below product min, no counterexample.** P5 LP vertices unavailable in time (w2 timeout180s; none from w1/w2); no vertex evaluations/mutations here. No finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_p5_lines_cosets.py`; `outputs/01_p5_lines_cosets.json`, `outputs/02_p5_line_pairs.json`.
