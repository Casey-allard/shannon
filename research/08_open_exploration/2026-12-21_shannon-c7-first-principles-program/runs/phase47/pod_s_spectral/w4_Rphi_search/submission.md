# Submission — c7-pod-s/c7-s-w4, Phase 47 (task-210)

**Scope:** `runs/phase47/pod_s_spectral/w4_Rphi_search/` only. Prior dirs read-only.

## Results

- **New n12 Rphi best .5692533082091198** (below prior .5738991436263481) via permutation `[0,1,8,4,5,3,6,7,2,9,10,11]` of Phase29 best-Rphi K; R2=.3415892356811643, D141, rank4, hitting2400 bad0. Full Kperm in outputs/01_Rphi_perms.json, independently verified dense evaluator.
- n12 other seeds: D149 best Rphi .620013995135/R2 .203270037697; D171 .592597002804/R2 .169548168221; tensor n6Rphimin² baseline .593694808683 unchanged; K*×Rphimin .609010513787; Rphimin×K* .609010513787; K*² .624326218892. All above new best/n9.
- n9 best-Rphi seed permutations: remains .4296827911491299 (no lower). New n12 best still .13957 above n9; no Rphi below .42968 or ≤0.
- Single-entry edits around new n12 best: 288 tried,104 hitting rank4 evaluated; none improves Rphi (best equal base .569253308209).
- ~15,504 evals; no Rphi≤0 counterexample; no R2/Rphi≤0 found. n15/n18 tensor baselines higher; no runs needed; no finite-only Θ(C7) claim.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_Rphi_perms.py`; `outputs/01_Rphi_perms.json`, `outputs/02_bestphi_edits.json`.
