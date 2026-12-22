# w5_phase75_audit — Phase 75 submission to lead `c7-pod-s` (early audit)

**Worker:** `c7-s-w5` · **task-285** · **tree-6be26c8968d658d3**
**Status:** early audit; **pass:false, audit_complete:false, core_checks_pass:true**. n21new baseline and n24 new record independently verified; no further Phase75 worker outputs at audit time.

## Deliverables
`README.md`, `submission.md`, `outputs/phase75_baselines.json`, `outputs/phase75_baseline_n21_and_n24_verification.json`, `outputs/verify_phase75_audit.json` (valid JSON).

## Verified
n21new D7633: rank7,hitting823542 bad0,D7633,Z7.832192218161072,Rφ .9606797317418199,R2 .6198393001165217,RJ .4362342545392659,Rfull−.4941434901343831,Ea7.5394859840172535,target4.439721362652061,Cfull.019340037063971794. n24=D22899,Z10.509473441956604 (not ~9.873),rank8,hitting5764800 bad0,Rφ1.1131703946954623,R2 .7010905112052095,RJ .5174854656284653,Rfull−.412892279045729,Cfull.011368986302899894; new n24 record by .003825713306.

## Pending
No Phase75 w1/w2/w4 other variants/n27/n30 or w3 guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — w1/w4/w2/w3 outputs present
w1 direct hitting all5764800 nonzero bad0, D MITM/cartesian22899,Z10.509473441956603,Rφ1.113170394695472,R2 .7010905112052273,RJ .5174854656284005;w4 .4827/.5228/.53356;w2 direct compact .1842; all confirm new n24 record within1e−12. New n24 beats old1.1169961080013877 by.003825713306; positive R2 no≤0. Other variants n27/n30/n33/n36/n42 worse than current minima; lattice mins listed. Z actual10.50947 not9.873. w3 present docs pending. Semi-audit; no finite-only Θ claim.

## FINAL WRAP confirmed — all workers complete
w1/w2/w3/w4 docs/outputs complete; w3 variants n24 1.1131703946954556,n27 1.2575271360831635,n30 1.3903625228909366,n42 1.9213594634836113,b* margin1.0553158791755946. verify pass true/audit_complete true; n24 Z10.509473441956604; n24 new record 1.1131703946954623(w5) vs old1.1169961080013877 improves.003825713306; no Rφ≤0; semi-audit; no finite-only Θ claim.
