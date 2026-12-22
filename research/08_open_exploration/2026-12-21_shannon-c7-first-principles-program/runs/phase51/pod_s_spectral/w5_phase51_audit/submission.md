# w5_phase51_audit — Phase 51 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-222** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Known baselines recorded; no Phase51 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase51_baselines.json`, `outputs/verify_phase51_audit.json` (valid JSON).

## Known baselines
D141 n12 Rφ .5692533082091198,D141,R2 .341589235681; prior/identity order .573899143626/.348599872351; n9 Rφ .429682791149129; n15 product R2 .028246190992525122,D429; n18 product R2 .012581517534207887,Rφ1.0328631495780098,D1521. Phase46: R2≤0 known n12.

## Pending
No Phase51 w1/w2/w4 n15/n18 shear/twist candidates/params/transformations or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (current; w1 partial,w4 pending)
w1 n15 partial200 rows best Rφ s0 .7217439711627698,D423,R2 .422840446769817; bestR2 .4088446711 s[0,3,4,3],Rφ .809969052,D549; none below .569253. **D discrepancy: w1 D423 correct; w3 D625 metadata wrong — true D15=141*3=423 by block diag K12+L3; w3 metrics same as w1 valid, printed len(D) stale bug.** w3 ranks split K15 rank5,rankA12=4,rankB3=1,MI0; shear example rankB3=2,MI ln7; neighbors min Rφ .774837. w2 n18 D141⊕K6min baseline Rφ .866100712543,D1551,R2 .513544025631; twist234 no improvement; no Rφ<.569253/≤0. w4 pending; semi-audit; no finite-only Θ claim.

## w1 n15 FULL scan finalized
FULL2401 s complete293.36s,D403–651; K12 D141 validated. Best Rφ s0 .7217439711627698,D423,R2 .422840446770 (improves prior .72638980658, above n12 .569253308209). Best R2 .378597393832 at s[5,5,0,0],D429,Rφ .771842871391. K15 rank5,hitting16806 bad0. D423=3*141 exact; w3 D625 not reproduced metadata bug. No local rescans; L-choice covered up to syndrome reparam. No Rφ≤0; no finite-only Θ claim.
