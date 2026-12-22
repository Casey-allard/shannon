# Submission — c7-pod-s/c7-s-w4, Phase 46 (task-207)

**Scope:** `runs/phase46/pod_s_spectral/w4_independent_search/` only. Prior dirs read-only.

## BREAKING RESULT: R2 negative at n12

- Baseline D171 revalidated exactly: D171,R2=.013283064285295687,Rphi=.6382588223950361,RJ=−.0598217110584458,Rfull=−.20070418698672698, rank4, hitting2400 bad0.
- **Best permutation `[0,1,3,4,9,11,6,7,8,5,10,2]` of D171 witness gives R2=−.0257393370316725** (<0, below target), Rphi=.6134937233564277,RJ=−.09247457572033069,Rfull=−.20070418698672698,D171,rank4,hittingbad0. Independently recomputed dense D12 (script02) gives −.025739337031672527, difference2.5e−16.
- **Single-entry edit [3,7]=5 (row3 col8) also gives negative R2=−.012314902274765505**, Rphi=.6582381080606767,RJ=−.05320755704881153,Rfull=−.09618511177123912,D149,rank4,hittingbad0; independently revalidated.
- Full K12 matrices in outputs/02_verify_negative.json (`best_perm.K`,`best_single_edit.K`). These counterexamples to empirical R2>0 require w1/w2/w3/w5 audit; evaluator matches all known baselines.
- No Rphi≤0; best permutation Rphi=.592597002804 > target .573899143626/n9 .429682791149.

## Other coverage

- Permutations: 3000 random +2500 swaps R2 +2500 swaps Rphi from D171; negative R2 found.
- Single-entry edits from D171: all288 tried,82 rank4+hitting ->82 evaluated; negative R2 edit best; best Rphi baseline .638258822395.
- All343 shears of plain K9 bestgap rows+line (without D171 extra row3 col6=5): best R2 .019390791170 at s[4,2,2]; best Rphi .616798631253 at s[1,0,6]; no negative. D171's row3 edit is outside this plain shear family.
- No Rphi below target/zero; no R2 below negative best found.

## Files

`README.md`, `submission.md`, `submission.json`; `scripts/01_D171_search.py`, `scripts/02_verify_negative.py`; `outputs/01_D171_search.json`, `outputs/02_verify_negative.json`.
