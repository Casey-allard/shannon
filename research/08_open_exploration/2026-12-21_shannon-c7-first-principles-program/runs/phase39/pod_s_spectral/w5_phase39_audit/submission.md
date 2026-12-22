# w5_phase39_audit — Phase 39 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-186** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded; full823542 hitting enumeration trusted from w1/lead.

## Deliverables
`README.md`, `submission.md`, outputs `phase39_audit.json`, `verify_phase39_audit.json`.

## Known baselines
n9 R2=.006290758767102833/Rφ.516431574789; n21 direct AB R2=.09383272862286/Rφ1.18535381253169; direct C/D D4719 R2=.05020162321796/Rφ1.171275675179 (RJ C−.015467806188,D−.029714103487,Rfull.099518007026); seven_lines D2187 R2=RJ=Rfull=.568758477621,Rφ1.067434640676; Phase36 shear best R2=.121268174000908,Rφ1.157844119309,D4563 (not independently re-evaluated).

## Pending
No Phase39 general/shear 7×21 generator or hitting/rank/D/R2/Rφ/RJ/Rfull/candidate outputs or w3 theory at audit time. Cannot exact-check823542 nonzero or drops/negatives. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (ALL PHASE39 WORKER OUTPUTS)
- **w1 general systematic greedy G 7×21 verified:** independent rank7; saved D shape9533×21; max(GD^T mod7)=0; Z=7.832192218161073; independent D-trie recompute **Ea=8.334282935661,target=4.907747566648,C=.018688330382717,RJ=.786685063193153,R2=1.08231786002850,Rφ=1.59458073867251,Rfull=−.92789157302535** matches w1~1e−12. w1/lead report all823542 nonzero hitting bad0; w5 verified rank/D orthogonality, did not rerun full enumeration. R2/Rφ huge positive; RJ positive; Rfull negative allowed; H−L positive. No drop/negative R2/Rφ.
- **w1 JSON:** 02_verify_hitting_eval initially trailing comma invalid; w1 reports canonical rewritten validated; summary/01 parsed and stats independently verified.
- **w2:** direct perm211 best R2 .050201623218 unchanged,best Rφ1.123714700; new keys baseline .147117508/1.134756814; best R2 .077637068596 at D4719,Rφ1.143765982,RJ−.014846/−.043339,Rfull.079237544; above direct best; no drop/negative.
- **w4:** random greedy no new hitting G, residual222 bad.
- **w3:** set-cover U823542, columns cover2/7, systematic reduction; qualitative no proof.
- **Semi-audit pass true/audit_complete true;** hitting full enumeration from w1/lead not independently rerun by w5; no finite-only Θ claim.
