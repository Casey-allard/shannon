# w5_phase37_audit — Phase 37 mixture SEMI-AUDIT (final)

**Worker:** `c7-s-w5` · **task-180** · **tree-6be26c8968d658d3**
**Write scope:** only `runs/phase37/pod_s_spectral/w5_phase37_audit/`.
**Status:** **semi-audit final; `pass:true`, `audit_complete:true`**, early audit superseded; full distinct-K mixture recompute not performed.

## Files
- `outputs/phase37_audit.json` — baseline C0/C1 independently recomputed; `outputs/verify_phase37_audit.json`.
- No separate script (inline evaluation using independent phase30 D-trie); logs deferred.

## Verified single crystals
- **C0=n9bestR2 rows** [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]: K343,0 hitting bad,D39; **R2=.006290758767102833,Rφ=.5164315747890063,RJ=−.02082257009973043,Rfull=.003175784868794329.**
- **C1=n9bestRphi rows** [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]: K343,0 hitting bad,D41; **R2=.26145148765147974,Rφ=.429682791149129,RJ=.20262957313767238,Rfull=−.04714444252055805.**
- P9: uniform K⊥ size117649, p≥0,sum1; hitting K guarantees Wp=θ⁻⁹1 exact by Fourier zero-mode support K.

## Pending
No w1 C0/C1 label definition/mixture evaluator/support/weights; no w2/w4 optimized mixtures or w3 theory outputs. Cannot independently recompute mixture q rows, marginal=p, sequential EC_i/target, weights/witness values or drops below .006290758767/≤0. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (worker outputs present; full distinct-K mixture re-eval not performed)
- **C0/C1 endpoints independently verified** (C0 R2 .006290758767/Rφ.516431575; C1 R2 .261451488/Rφ.429682791); C2/C3/C4 match prior independent values.
- **w1:** 10 distinct-K pairs×11 t; arithmetic check of saved curves: **for all10 pairs interior R2 min exceeds min endpoint R2 and interior Rφ min exceeds min endpoint Rφ; no interior dip below endpoint minima.** Examples C0_C1 t.5 R2 .939978156,Rφ1.256519526; endpoints C1(.261451488/.429682791)→C0(.006290759/.516431575); C0_C3 t.5 .83825/1.206353; C0_C4 .655404/1.066712. Full mixture support/weights not independently re-run (semi-audit per lead fallback); endpoints match single crystals.
- **w2 same-K:** C0/C1 keys,2825 unique q evals (342 pair midpoints,12 pair grids,random sparse support3-8,coordinate descent; not exhaustive dense q). No nonvertex improved over vertex; best C0 vertex R2 .006290758767; C1 best Rφ .429682791139 vs baseline .429682791149 (~1e-11 floating noise, not improvement). No R2/Rφ≤0.
- **w4:** 3078 single-coset +2652 random q=5730 same-K points; lower counts0; best R2 .006311023178,best Rφ .516487096770 (above baseline vertices); no distinct-K mixture evaluated. All above baseline; no drop/negative.
- **w3:** P9 convex; cross-term formulas; no convexity theorem for R2/Rφ; support types remain four; no all-n proof; qualitative only, no overclaim.
- **Status:** semi-audit complete pass:true/audit_complete:true with explicit caveat: full distinct-K mixture evaluator not independently re-run; w1 curves audited numerically/endpoints against independently verified singles. No finite-only Θ claim.

- **w1 docs/coset tests now present:** README/submission ready; coset tests same-support constant, disjoint/shifted cosets humps only (C0+shiftC0 R2max.908760,Rphi1.294458; C0shift+C1shift .969858/1.283187; C0+C4shift .976452/1.281864); endpoints vertices, no negatives. Semi-audited from JSON; no full independent re-eval.
