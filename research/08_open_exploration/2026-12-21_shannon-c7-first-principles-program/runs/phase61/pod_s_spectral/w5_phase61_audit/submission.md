# w5_phase61_audit — Phase 61 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-243** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. D153 baseline independently recomputed; no Phase61 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase61_baseline_recompute.json`, `outputs/verify_phase61_audit.json` (valid JSON).

## D153 baseline
K rows [[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]; rank4,hitting2400 bad0,D153,Z3.241831803464918. Independent Rφ .5650165430524439,R2 .34329714899081676,RJ .2573691867855956,Rfull−.14757344989641386; lead canonical .5650165430592486/.3432971489908265/.25736918678560894 same Rfull within~6.8e−12 rounding. EC first6 [.556706433843,.591846534834,.541617478245,.924832076191,.547904651756,.794501520745].

## Pending
No Phase61 w1/w2/w4 candidates/order/local searches or w3 structure outputs present. Pass false pending outputs; no finite-only Θ claim.

## URGENT ADDENDUM — TWO WITNESSES INDEPENDENTLY VERIFIED
w2 ordered perm[0,1,2,4,5,9,3,8,11,6,7,10],Kordered rows [[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]: rank4,hitting2400 bad0,D153, **Rφ=.5642481330892419,R2=.33927419078881726,RJ=.25570378195422494,Rfull−.1475734498964143** (matches w2~6.6e−12); new record beats .5650165430592486 by.00076840997; still>n9 .429682791149129; Rφ>0 no≤0. w4 K rows [[1,0,4,1,5,6,0,0,1,6,0,6],[0,1,2,2,4,2,0,0,1,6,0,2],[0,0,0,0,0,0,1,0,0,3,3,5],[0,0,0,0,0,0,0,1,5,3,0,1]]: rank4,hitting2400 bad0,D173, **R2−.09185907847529506,Rφ=.6263511276327378,RJ−.15613534055480205,Rfull−.2079607924803506**; beats Phase46 R2 min by~.00020475; Rφ positive no≤0. w1 running; semi-audit; no finite-only Θ claim.

## w1 anneal_D153 outputs audited — NEW n12 Rφ record .5590882802896164
K rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]; independent rank4,hitting2400 bad0,D153,Z3.2418318034649185; w5 exact match: **Rφ=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull−.1444046802902026**,Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937. Beats D153 .5650165430592486 by.00592826277,D141 by.01016502792,w2 ordered .5642481330958686; still>n9 .429682791149129; Rφ>0 no≤0. Provenance SA74446 proposals/22165 valid/21701 unique,36 chains,163.18s; exact order DP identity min; stochastic not global proof; semi-audit; no finite-only Θ claim.
