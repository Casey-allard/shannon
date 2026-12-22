# w5_phase52_audit — Phase 52 n18 extensions/shears/twists/orders audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-225** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase52/pod_s_spectral/w5_phase52_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines recorded; no Phase52 worker outputs at audit time.

## Known baselines
- **D141 n12 Rφ-min .5692533082091198**, D141, R2=.341589235681.
- **n15 Rφ-min .7217439711627707**, D423, R2=.422840446770, RJ=.349594441602,Rfull=.033949361749,s=[0,0,0,0] (Phase51 w1 full scan; prior best .72638980658).
- **n18 baseline Rφ=.8661007125431222**, D1551, R2=.513544025631 (Phase51 w2 D141⊕K6min).

Targets: genuine Rφ<.5692533082091198 or ≤0; genuine n18 record <.8661007125431222; distinguish rounding noise.

## Pending
No Phase52 w1/w2/w4 n18 extensions/shears/twists/orders candidates, rank/hitting/D/R2/Rφ/RJ/Rfull/params or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (w2/w3 present; w1/w4 pending)
- **w2 all2401 D141→n15 shears:** confirms s0 best Rφ=.7217439711493414,R2=.4228404467698206,D423,Rfull=.03394936174938 — diff from canonical .7217439711627707 is **1.34e−11 rounding noise**, not improvement. Best R2=.37859739383186586 at s[2,2,0,0],Rφ=.771842871385. K6star/K6bestR2 direct .89744788666/.896675358382; two_lines .874234634102;40 random Φ twists/K6 no improve. Note prior Phase47 n18 n9φ² .859365582278 is already below D141⊕K6min .8661007125431222.
- **w3 n18:** s0 D1269,Rφ=.874234634116,R2=.504091657858;24 single-coordinate neighbors min s=[0,0,0,0,2],D1551,Rφ=.8661007125504803,R2=.5135440256307309,RJ=.41423424996314,Rfull=.000869261739274485 ≈ baseline .8661007125431222 within7e−12 **rounding, NOT new record**;15 random shears min1.02335.
- **No Rφ<.569253 and no Rφ≤0.** w1/w4 pending; semi-audit; no finite-only Θ claim.

## w4 n18 sampled shears output audited
- tested **1454/planned1454 sampled structured broad (NOT full16807)**, wall120.92s. s0 D1269,Rφ=.8742346341164233,R2=.5040916578584702.
- **Best Rφ s=[0,0,0,0,2],D1551,Rφ=.8661007125504838,R2=.51354402563073,RJ=.41423424996312264,Rfull=.000869261739274485** = D141⊕K6min baseline .8661007125431222 within rounding, **NOT new record**.
- Best R2 s[2,2,0,0,0],D1287,R2=.4598486049205146,Rφ=.9243335343449184,Rfull=.048114763230082236. Flags below_n12 false, below_prior_n18 false, Rφ≤0 false.
- **n18 best overall remains Phase47 n9φ² .859365582278.** w1 only scripts/no output at wrap. No Rφ<.569253 and no Rφ≤0; semi-audit; no finite-only Θ claim.

## w1 n18_from_n15 targeted outputs audited
- Full D15 preimage map built (3^15=14.35M,D15kernel423,preimage393–1020,32.71s), but **only targeted39 s evaluated** (s0,w3 neighbor[0,0,0,0,2],30 coordinate directions,8 random;33.97s); D18 range1269–2423. **Full16807 NOT completed**; no local orders/L variants.
- Best Rφ s=[0,0,0,0,5],D1551,Rφ=.8661007125505029,R2=.5135440256307668,RJ=.4142342499632,Rfull=.0008692617393,Ea5.5826729892022,target3.2874273635369,Cfull.0373173607381 — matches baseline .8661007125431222 within1e−11 rounding, **NOT new record**. w3 neighbor .8661007125505034 essentially same; s0 D1269 .874234634116/.504091657858.
- Best K18 rows validated **rank6,hitting all117648 nonzero bad0**; fast vectorized stats validated against p36.stats.
- No beat n18 overall .859365582278 or n12 .569253308209; no Rφ≤0. Both w1 targeted39 and w4 sampled1454 partial; semi-audit; no finite-only Θ claim.
