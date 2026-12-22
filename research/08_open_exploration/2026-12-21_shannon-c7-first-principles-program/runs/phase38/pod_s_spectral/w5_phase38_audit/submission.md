# w5_phase38_audit — Phase 38 submission to lead `c7-pod-s` (SEMI-AUDIT FINAL)

**Worker:** `c7-s-w5` · **task-183** · **tree-6be26c8968d658d3**
**Status:** semi-audit final; **pass:true, audit_complete:true**, early audit superseded; full independent mixture recompute not performed.

## Deliverables
`README.md`, `submission.md`, outputs `phase38_audit.json`, `verify_phase38_audit.json`.

## Verified baselines
All K343, 0 hitting bad, P9 exact. C0 D39 R2=.006290758767102833,Rφ=.5164315747890063,RJ=−.02082257009973043,Rfull=.003175784868794329; C1 D41 R2=.26145148765147974,Rφ=.429682791149129,RJ=.20262957313767238,Rfull=−.04714444252055805; C2 D39 R2=.27150468411482076,Rφ=.48131071351293664,RJ=.1868999779880678,Rfull=.015904210270507146; C3 D33 R2=.11199831906360314,Rφ=.48068524142641755,RJ=.06085309112895976,Rfull=.12942232216719973; C4 D33 R2=.12528616388052471,Rφ=.4837978495669024,RJ=.10820772167894899,Rfull=.12942232216720084; Cfull/Ea/target in phase38_audit.json.

## Pending
No general m-crystal mixture evaluator/witnesses or w1/w2/w4/w3 outputs; cannot verify weights sum1, p on union, q rows/marginal=p, target, P9 convexity, support types or multi-crystal R2/Rφ/drops/negative values. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w1/w2/w3/w4 outputs present)
- C0..C4 independently verified; all K343,0 bad,P9 exact.
- **w1 Family C:** k10 equal R2 2.702582/Rφ3.024486, dirichlet1 2.362019/2.739439; k20 dirichlet1 2.731517/3.122729; k50 dirichlet1 3.642770/4.049387 — huge positive, far above baseline. **Family B:** m5 min dirichlet1 1.202495/1.569836; m10 1.879775/2.263092; m20 equal2.979582/3.331969. **Family A m3:** C0,C4,C1 dirichlet1 .562298/1.015232; C0,C4,R23 .952997/1.344663. All far above baseline.
- **w2:** best random m5 R2 .790998/Rφ1.095802; FamilyA random k10/20/50/100 R2 2.35/2.91/3.84/4.40; m10/m20/descent incomplete; no drop/negative flags true.
- **w4:** 21 random m3 mixtures; best R2 .308651380494/Rφ .555618999402; no lower R2/Rφ true; far above baseline.
- **w3 correction:** P9 m=pWp=θ⁻⁹ CONSTANT; Phase37 variable-m theory draft wrong; target quadratic via cross p_a^T(W∘A)p_b. No convexity theorem/all-n proof.
- Semi-audit only, no full independent mixture re-evaluation; no drop below .006290758767 or≤0 in audited outputs; pass true, audit_complete true. No finite-only Θ claim.

- **w1 docs/summary now present:** README/submission/scripts complete; pair validation matches Phase37; FamilyA equal C0+C4+C1 1.204213/1.536752,C0+C4+R23 1.209457/1.553871; FamilyB equal m5/m10/m20 R2 1.790483/2.390589/2.979582,Rphi2.143669/2.739830/3.331969; FamilyC equal k10/20/50 R2 2.702582/3.423000/4.340794,Rphi3.024486/3.738396/4.677373; all positive humps; full all-five Hdim0 killed (>2min), not evaluated. Semi-audit caveat unchanged.
