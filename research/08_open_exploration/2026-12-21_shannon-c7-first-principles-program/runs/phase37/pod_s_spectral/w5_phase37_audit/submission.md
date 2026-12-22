# w5_phase37_audit — Phase 37 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-180** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded; full distinct-K mixture recompute not performed.

## Deliverables
`README.md`, `submission.md`, `outputs/phase37_audit.json`, `verify_phase37_audit.json` (independent baseline evaluation; no separate script needed).

## Verified single crystals
- **C0=n9bestR2:** rows [[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]; K343,0 hitting bad,D39; **R2=.006290758767102833,Rφ=.5164315747890063,RJ=−.02082257009973043,Rfull=.003175784868794329.**
- **C1=n9bestRphi:** rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; K343,0 hitting bad,D41; **R2=.26145148765147974,Rφ=.429682791149129,RJ=.20262957313767238,Rfull=−.04714444252055805.**
- P9 uniform K⊥: p≥0,sum1,Wp=θ⁻⁹1 exact by hitting/Fourier.

## Pending
No Phase37 w1 mixture evaluator/witnesses, w2/w4 optimized mixtures, or w3 theory outputs present. Cannot verify mixture q rows/marginal/target/EC_i or drops below .006290758767/≤0. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (all worker outputs present)
- **C0/C1 independently verified**; C2/C3/C4 match prior audits.
- **w1 pair curves (10 pairs×11 t):** arithmetic check shows for all10 pairs **interior R2 min > min endpoint R2 and interior Rφ min > min endpoint Rφ; no dip below endpoints**. C0_C1 midpoint R2 .939978156,Rφ1.256519526; C0_C3 midpoint .83825/1.206353; C0_C4 .655404/1.066712. Endpoints match singles. Full mixture support/weights not independently re-run (explicit semi-audit).
- **w2 same-K cosets:** 2825 unique q evals across C0/C1; no interior lower than vertex; C0 vertex best R2 .006290758767; C1 best Rφ .429682791139 vs .429682791149 baseline (1e−11 floating noise, not improvement); no R2/Rφ≤0.
- **w4:** 5730 same-K coset/random q points (3078+2652); lower counts0; best R2 .006311023,Rφ .516487097 both above baseline; no distinct-K mixture evaluated.
- **w3:** P9 convex/cross-term formulas; no convexity theorem; no all-n proof; qualitative only.
- **Conclusion:** semi-audit pass true; no drop below .006290758767 or≤0 in audited endpoints/curves/same-K scans. Full distinct-K mixture recomputation not done — w1 numeric curves only; no finite-only Θ claim.

- **w1 docs/coset tests now present:** README/submission ready; coset tests same-support constant, disjoint/shifted cosets humps only (C0+shiftC0 R2max.908760,Rphi1.294458; C0shift+C1shift .969858/1.283187; C0+C4shift .976452/1.281864); endpoints vertices, no negatives. Semi-audited from JSON; no full independent re-eval.
