# w5_phase52_audit — Phase 52 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-225** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Baselines recorded; no Phase52 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase52_baselines.json`, `outputs/verify_phase52_audit.json` (valid JSON).

## Baselines
D141 Rφ=.5692533082091198,R2=.341589235681; n15 Rφ=.7217439711627707,D423,R2=.422840446770 (prior best .72638980658); n18 baseline Rφ=.8661007125431222,D1551,R2=.513544025631. Targets genuine Rφ<.5692533082091198 or n18 record<.8661007125431222, or≤0; distinguish noise.

## Pending
No Phase52 w1/w2/w4 n18 candidates/params/transformations or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3 present; w1/w4 pending)
w2 all2401 n15 shears confirm s0 Rφ .7217439711493414 (canonical .7217439711627707 diff1.34e−11 rounding noise),D423,N16 record; bestR2 .37859739383186586 s[2,2,0,0],Rφ .771842871385. K6star/K6bestR2 .89744788666/.896675358382; two_lines .874234634102;random twists no improve; prior n18 n9φ² .859365582278 < D141⊕K6min .8661007125431222. w3 n18 s0 D1269 .874234634116/.504091657858; neighbor s[0,0,0,0,2] D1551 .8661007125504803/.5135440256307309 diff7e−12 rounding NOT new record; random min1.02335. No Rφ<.569253/≤0. w1/w4 pending; semi-audit; no finite-only Θ claim.

## w4 n18 sampled shears output audited
1454/1454 sampled structured broad (NOT full16807),120.92s; s0 D1269 .874234634116/.504091657858; best Rφ s[0,0,0,0,2],D1551,.8661007125504838 matches baseline .8661007125431222 within rounding NOT new record; best R2 s[2,2,0,0,0],D1287,.4598486049205146,Rφ .9243335343449184; flags all false. n18 global best remains n9φ² .859365582278 Phase47. w1 only scripts/no output. No Rφ<.569253/≤0; semi-audit; no finite-only Θ claim.

## w1 n18_from_n15 targeted outputs audited
Full D15 preimage map (3^15=14.35M,D15kernel423) but targeted39 s only; D18 1269–2423. Best Rφ s[0,0,0,0,5],D1551,.8661007125505029,R2 .5135440256307668,RJ .4142342499632,Rfull .0008692617393 matches baseline .8661007125431222 within1e−11 rounding NOT new record; rank6,hitting117648 bad0. w3 neighbor essentially same; s0 D1269 .874234634116/.504091657858. No beat n18 .859365582278/n12 .569253308209; no Rφ≤0. w1 targeted39/w4 sampled1454 partial; semi-audit; no finite-only Θ claim.
