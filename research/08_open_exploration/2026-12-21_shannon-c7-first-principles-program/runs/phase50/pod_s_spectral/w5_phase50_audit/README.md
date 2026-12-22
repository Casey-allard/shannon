# w5_phase50_audit — Phase 50 low-Rphi candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-219** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase50/pod_s_spectral/w5_phase50_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known baselines recorded; no Phase50 worker outputs at audit time.

## Baselines
- **n12 Rφ-min (Phase47): .5692533082091198**, D141, R2=.341589235681, RJ=.017489409077. w1 final order [0,1,8,4,5,2,3,6,7,9,10,11]; earlier lead order [0,1,8,4,5,3,6,7,2,9,10,11] same values, discrepancy flagged Phase47.
- prior n12 .573899143626; n9 Rφ-min .429682791149129,R2=.26145148765147974,D41.
- Phase46 context: n12 R2≤0 witness R2=−.09165432488815961,Rφ=.6311841667604474,D171; R2≤Rφ; Rφ positivity separate.
Targets: genuine Rφ<.5692533082091198 or Rφ≤0.

## Pending
No Phase50 w1/w2/w4 low-Rφ shears/edits/orders candidates/witness integrity/R2/Rφ/RJ/Rfull or w3 structure/theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT (current Phase50 results; w4/n12 pending)
- **w2 D141:** valid288 edits (104 hitting)+66 swaps+greedy; no Rφ improvement; baseline .5692533082091198; w2 eval .5692533081966 differs by1.25e−11 = rounding noise, not improvement. No Rφ≤0.
- **w3 D141:** reproduced D141,rank4; rank first9=4,last3=3 ⇒ **MI=3ln7=5.837730447** (general non-block/non-shear/non-product); D141,Z3.241831803464918,hist. Identity order R2=.348599872351,Rφ=.573899143626; perm order R2=.341589235681,Rφ=.569253308209; gaps Eφ−Elog=.225299271/.227664073. Negative-h deterministic-tail levels but weighted Rφ positive; R2≤Rφ. Semi-audit.
- **w1 n9 screen:**2405/2400 unique n9 bases best n9bestRphi .42968279,next random .449338067; n12 shear/local pending.
- **w4 pending.** No Rφ≤0; no genuine Rφ<.569253308209; R2≤0 already known n12 Phase46. No finite-only Θ claim.

## FINAL ADDITIONS (w1/w4 complete)
- **w4 exhaustive:**343 s ×8 hitting L3 lines ×8 n9 bases=21,952 n12 evals (~75s); best Rφ=.5821734541027817 at n9Rphibest,h3=(1,2,3),s[0,0,0],R2=.287143139921. No beat baseline .569253308209; no Rφ≤0/R2≤0.
- **w1 screen:**2405/2400 unique n9 bases best n9bestRphi .42968279,next random .449338067.
- **w1 all343 scans on3 bases:** n9bestRphi min Rφ=.5821734541027817 (s[0,0,0],R2=.3427026987401347,Rfull=.03410676856809536,D123); random r84/r127 min .6018287302486593 (s0,R2=.33445721212686874,Rfull=.21067353325585336). No lower.
- **Final status:** w1/w2/w3/w4 complete for stated scans; no genuine Rφ below .5692533082091198 and no Rφ≤0; w2 1.25e−11 rounding diff not genuine; no Rφ≤0/R2≤0 in Phase50; R2≤0 already Phase46 n12. No finite-only Θ claim.

## w1 multi_base_shears final outputs audited
- Screened2405 n9 hitting bases (known5+2400 random common-base shears across4 K6 bases,16.92s): known n9bestRphi still lowest .429682791149; best random n9 Rφ .449338067,R2 .253206,D9=33.
- Scanned all343 s for **11 bases** (known C1+10 top random unique;3773 evals,73.39s): best n12 Rφ remains known C1 s[0,0,0] **.5821734541027817,D123,R2 .342702698740,RJ .283880784226,Rfull .034106768568,Ea3.665535821365,target2.158496975282,Cfull.111625725111**; random-base min Rφ .601828730249; **min R2 .191286344050** at Rphi_min_r319 s[3,6,5],Rφ .655872804562. No n12 Rφ<.569253308209 or≤0. L variants/local K9 edits×343 not run due wrap. Semi-audit from w1 outputs.
