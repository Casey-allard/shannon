# w5_phase63_audit — Phase 63 product-witness audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-249** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase63/pod_s_spectral/w5_phase63_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Known n12new baseline and predicted additive product values recorded; no Phase63 worker outputs at audit time.

## Known n12new baseline (Phase61 w1 record, independently verified Phase61/62)
K rows [[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]:
- D153, rank4, nonzero2400, hitting bad0, Z3.2418318034649185; **Rφ=.5590882802896164,R2=.3340663669789663,RJ=.25179456745262874,Rfull=−.1444046802902026**; Ea4.029036883450887,target2.372549157898806,Cfull.10772813676838937; identity order optimal.

## Predicted additive products (from Rφ/R2 additive; not yet witness-audited)
- **n15=n12new⊕L3:** Rφ≈.7115789432432669 (given .711578943244), R2≈.4153175780676193, Dpred459; old n15 .7217439711627707 → predicted improvement.
- **n18=n12new⊕n6min:** Rφ≈.855935684636113 (given .855935684636), R2≈.3560217992043875, Dpred1683; old n18 .8593655822778619 → predicted slight improvement.
- **n21=n12new⊕n9bestRphi:** Rφ≈.9887710714387454 (given .988771071439), R2≈.595517854630446, Dpred6273; old n21 .9989360993582488 → predicted improvement.
All still far above n9 .429682791149129; no Rφ≤0 expected.

## Pending
No Phase63 w1/w2/w4 full K rows, rank/hitting all nonzero product coefficients (huge counts via factor theorem/representative), D product size, R2/Rφ/RJ/Rfull/Ea/target/Cfull additivity or w3 theory outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — THREE NEW ADDITIVE RECORDS (w1/w4/w2/w3)
- **n15=n12new⊕L3:** D459,rank5,hitting16806 bad0; **Rφ=.7115789432432664(w1)/.7115789432432673(w4),R2=.4153175780676177,RJ=.33304577854127304,Rfull=−.0631534692015503,Ea4.793284846562089,target2.8225862049045243,Cfull.06332768170534316**; old .7217439711627707 improved .0101650279195.
- **n18=n12new⊕n6Rphimin:** D1683,rank6,hitting117648 bad0; **Rφ=.8559356846309791,R2=.506021156928532,RJ=.3976855869026297,Rfull=−.09623356921165671,Ea5.799428441056768,target3.4150665437290835,Cfull.03619504765869751**; old .8593655822778619 improved .003429897647. **Note K6min is Rφ-min orbit R2 .17195479, not R2-min .021955** (early predicted n18 R2 .356 was wrong; corrected).
- **n21=n12new⊕n9bestRphi:** D6273,rank7,hitting823542 bad0; **Rφ=.9887710714387667,R2=.5955178546304545,RJ=.4544241405896292,Rfull=−.19154912281076086,Ea6.930324741704595,target4.081009086174807,Cfull.0204563902557056**; old .9989360993582488 improved .0101650279195.
- **Additivity verified:** direct D stats vs sums max|diff|: Rφ1.93e−14,R2 6.88e−15,RJ6.71e−13,Rfull8.9e−16,Ea/target1.8e−15,Cfull0; block-order/interleaving preserving within-block order invariant maxdiff8.9e−16. All8 hitting L lines same Rφ .1524906629536505,D3; n6/n9 best factors confirmed; alternative additive combos higher. w2 all2401 n15 shears best s0; n18 twists80 no improve; order invariance; no non-product twists run. All new records still far above n9 Rφ .429682791149129; no Rφ≤0. Semi-audit via factor theorem/additivity; no full independent product K rebuild; no finite-only Θ claim.
