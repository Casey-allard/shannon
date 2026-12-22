# w5_phase39_audit — Phase 39 n21 general/shear SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-186** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase39/pod_s_spectral/w5_phase39_audit/`.
**Status:** **semi-audit final; `pass:true`, `audit_complete:true`**, early audit superseded; full823542 hitting enumeration trusted from w1/lead.

## Files
- `outputs/phase39_audit.json` — known baseline snapshot from Phase36 read-only outputs; `outputs/verify_phase39_audit.json`.

## Known baselines (Phase36)
- n9bestR2 independently earlier: D39,R2=.006290758767102833,Rφ=.5164315747890063,RJ=−.02082257009973043,Rfull=.003175784868794329.
- n21 direct AB D4563 R2=.09383272862286,Rφ1.18535381253169 (matches our independent Phase36 .093832728622852/.1.18535381253167).
- n21 direct C/D D4719: R2=.05020162321796,Rφ1.171275675179,RJ C−.015467806188/D−.029714103487,Rfull.099518007026.
- seven_lines D2187: R2=RJ=Rfull=.568758477621,Rφ1.067434640676.
- Phase36 shear baseline n6bestR2⊕n9bestR2⊕line: best R2=.121268174000908,Rφ1.157844119309,D4563 (from Phase36 w2; not independently re-evaluated now).

## Pending
No Phase39 w1/w2/w4 general/shear 7×21 generators or w3 theory outputs at audit time. Cannot independently exact-check all823542 nonzero hitting/rank7/D21/R2/Rφ/RJ/Rfull or drops/negatives. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present)
- **w1 general greedy G (7×21) exists!** Independent checks on saved summary/D:
  - rank7; npz D shape(9533,21); **max(G D^T mod7)=0**; Z independent=7.832192218161073.
  - Independent D-trie recomputation from saved D: **Ea=8.334282935661,target=4.907747566648,C_full=.018688330382717,R_J=.786685063193153,R2=1.08231786002850,Rφ=1.59458073867251,R_full=−.92789157302535.** Matches w1 to~1e−12.
  - w1 full enumeration all823543 coeffs: zero1,nonzero823542,hitting_bad0; lead independently enumerated823542 bad0. w5 verified rank7,D/G orthogonality but did not rerun full823542 enumeration.
  - Candidate has huge positive R2/Rφ; RJ positive; Rfull negative allowed (H−L=2.058242447593>0). No drop/negative R2/Rphi.
- **w1 JSON issue:** 02_verify_hitting_eval.json initially invalid/trailing comma; w1 reports rewritten/validated. summary/01 files independently parsed/verified; not every rewritten field rechecked.
- **w2:** n12bestR2⊕n9bestR2 211-perm search best R2=.050201623218 unchanged; best Rφ1.123714700 perm. New keys n12best⊕n6bestR2 and n6bestR2³ D3993 baseline R2=.147117508/Rφ1.134756814; best R2=.077637068596 at D4719 (s[0,0,0,0,6,2] / s[0,0,1,5,0,0]),Rφ1.143765982,RJ −.014846/−.043339,Rfull.079237544. Above direct best; no drop/negative. Numerical not independently re-eval.
- **w4:** random greedy found no new hitting G (best residual222 bad). Consistent with hard search.
- **w3:** set-cover view U823542, each col covers2/7; systematic reduces to D7\{0}; no impossibility proof; qualitative.
- **Semi-audit final pass true/audit_complete true;** hitting full enumeration trusted from w1/lead; no finite-only Θ claim.
