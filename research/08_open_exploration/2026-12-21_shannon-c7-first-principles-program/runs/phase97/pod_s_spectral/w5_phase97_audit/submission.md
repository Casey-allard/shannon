# w5_phase97_audit — Phase 97 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-352** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. Phase96 baselines collected; discrepancies flagged; no Phase97 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase97_baselines.json`, `outputs/verify_phase97_audit.json` (valid JSON).

## Key baseline findings
PodE PHASE96_RESULTS new_nested_records n45 2.0458388268806996,n54 2.4507313918908054,n57 2.580683479524309,n60 2.713337323670911,n63 2.840086430179002,n66 2.992577093132652,n69 3.132302610887622,n72 3.258812999753183; w1 closure matches within~1e−14 except n66=2.992425431624634 (lower .0001516615); n75=3.3973075765781 vs intermediate3.397629; n51 PodE w3 high precision2.312227294866506 vs w2 spectral2.312465112651869 — reconcile highest precision before using current records. n33/n36/n39/n42/n30 validated records recorded.

## Pending
No Phase97 w1/w2/w3/w4 outputs; tower/PMax/closure/extensions unaudited. Pass false; no finite-only Θ claim.

## Current SEMI-AUDIT
Use w1 closure final84 through300 baseline; w3 independent closure NMAX900 matches at N300 max_dR0.0,beyond300200,improved_beyond3000,pmax~.5260475418 stable. Reconciled n66=2.992425431624634,n75=3.397307576578 supersede stale PodE first-wave n66=2.992577093132652/n75=3.397629; n54 .4507313918908102,n51 2.312227294866506 pending precision. w4 tower rows match w1~1e−14; new_lower_found True only artifact vs stale PodE; multi-col nested search incomplete only ideal bounds/no other lower; w4 docs need correction. w1/w2 pending. No new lower vs w1 closure; semi-audit; no finite-only Θ claim.

## FINAL SEMI-AUDIT
w2 01_rank1_multi INVALID impossible formula bug n45 1.92527 below additive base2.04613; reject/do not audit as lower. w1 N900 closure matches Phase96 maxdR3.8e−13/maxdpmax2.22e−16,84 improved vsPhase95,200 extensions>300,pmax.5260475418008436 stable. w3 N300 vs w1 maxRdiff0/maxpmaxdiff0;beyond300 count200 first303R13.671244121418129,last900R40.57672297512375,pmax.5260475418008436,frontier_all_one,f2n21181/add9 19;replay diff2.2e−13;rate21.0450754588,rate12.0464349845,R/n n300.0451491128,n600.0451032040,n900.0450852478. No verified new lower vs closure; semi-audit; no finite-only Θ claim.

## w1 docs SAVED — complete tower closure
Atoms n3..n21 rebuilt D sizes3,11,47,153,563,2069,7721;q n21 max .4968534946@k10/.5797618106@k13;n12 .4538884854@k10/.5910606052@k10;R_A0 .9468978101681192/.5590882802896152;R_At .9463024739082154/.5555363850341781;deltas .00059533626/.003551895255. N900 0.88s,maxfrontier13,reproduces Phase96≤300 maxdR3.8e−13,maxdpmax2.22e−16,84 improvements vsPhase95,200 new-length states303..900 all frontier1,no prior>300 records=>no strict new record>300;n900 R40.576722975124014,pmax.5260475418008435,f2n21 of879. pmax fixed point H21/H12→.5260475418008435/.8436,p*~.5260475418008435/6,first within1e−14 pstar303;Decimal maxΔR3.12e−13,maxΔpmax1.9e−16. Minor comp count w1 172/28 vs w3 181/19 total200. w2 INVALID;w4 docs need correction; semi-audit; no finite-only Θ claim.

## w2 CORRECTED output
Old1.925 invalid withdrawn; corrected08:28 output sane: n45 delta−2.53e−14,n54 −2.18e−13,n57 −1.55e−14,n60 −1.51e−14,n63 −2.75e−14 all genuineFalse, single-coordinate best matching closure rounding ties; n54_n21_B33 worse+7.69e−5. w2 finishing targets/docs;w1/w3 docs real;w4 docs corrected. No verified new lower vs closure; semi-audit; no finite-only Θ claim.
