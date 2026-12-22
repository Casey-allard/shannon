# w5_phase30_audit — Phase 30 local optimization final audit

**Worker:** `c7-s-w5` · **task-159** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase30/pod_s_spectral/w5_phase30_audit/`.
**Status:** re-audit complete; **`pass:true`, `audit_complete:true`**, early audit superseded; discrepancies empty.

## Files
- `scripts/phase30_audit.py` — independent n9 D-trie evaluator; `outputs/phase30_audit.json`.
- `outputs/phase30_audit.log`, `outputs/verify_phase30_audit.json`.

## Certified baseline K9
Rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: rank3,|K|343,342 nonzero,**0 hitting failures**,K∩D9=0; D39; Z=2.4159773526158608; uniform K⊥ size7⁶ exact P9.
- Ea=2.801243955545724,target=1.6495478150368095,C_full=.1915275531742883.
- **R_J=−.02082257009973043,R2=.006290758767102833,R_phi=.5164315747890063,R_full=.003175784868794329,H−L=.8821039061113574.** All match expected.

## Worker audit
- **w1 exact permutation DP (all 9! claim):** baseline global min R2=.006290758767; min Rphi=.464045191372 at perm [6,1,0,2,3,4,5,7,8]. **Independently recomputed that order:** K343,bad0,D39,R_J=.169364808792,R2=.261294197358,**R_phi=.464045191372**,R_full=.0031757848688 (positive); matches w1. min RJ=−.020822570100; max RJ=.437852308674; 512 sign flips invariant (w1 claim). w5 did not rerun full362880 DP; exact coverage is w1 subset-DP claim.
- **w2 162 single-entry edits (41 hitting):** best R2 remains baseline .006290758767; best single Rphi .477095115040; R2 hillclimb steps0/evals5184/best baseline; 300 multiedits no improvement; Rphi hill candidate rows [[0,0,0,0,0,0,3,6,2],[4,6,3,3,3,5,4,3,5],[6,4,5,0,2,0,2,3,3]] independently verified K343,bad0,D43,R_J=.126981557527,R2=.213198690232,R_phi=.47284029742659595,R_full=−.124882544109; matches w2. Above w1 perm-min and n9 min.
- **w4 strong search 13909:** best R2 baseline .006290758767; negative_R2_count0; lower_than_baseline_R2_count0. best Rphi rows [[0,2,4,0,1,0,6,1,3],[6,3,2,4,4,2,2,2,4],[0,0,0,0,0,0,1,2,3]] independently verified K343,bad0,D41,Z2.415977352616,R_J=.202629573138,R2=.261451487651,R_phi=.429682791149,R_full=−.047144442521; matches w4 and same value as Phase28 best Rphi. No R2 below baseline or nonpositive R2/Rphi.
- **w3:** baseline checks match; 200 random orderings best R2 .12357>baseline; consistent.
- **Conclusion:** baseline R2=.006290758767 is lowest R2 across w1 exact permutation DP, w2 edits/hillclimb, w4 13909 search; lowest Rphi=.429682791149 (w4, same Phase28 value); w1 perm-min .464045191372; w2 .472840297426. R_J negative at baseline (−.020822570100); R_full negative in w2 hill/w4 bestRphi candidates but positive baseline .003175784869. All R2/Rphi positive across tested; no nonpositive candidate. Float64 finite sums/DP; no exact interval/rational cert; no finite-only Θ claim.
