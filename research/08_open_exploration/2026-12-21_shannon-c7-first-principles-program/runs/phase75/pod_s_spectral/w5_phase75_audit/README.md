# w5_phase75_audit — Phase 75 n21new D7633/n24 D22899 audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-285** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase75/pod_s_spectral/w5_phase75_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** n21new D7633 baseline and n24 product D22899 independently verified; no Phase75 other worker outputs at audit time.

## Verified n21new D7633 baseline (full-kernel MITM + full hitting)
K21 rows in `phase75_baselines.json`; pivots[0,1,2,3,4,5,13].
- **rank7; all823542 nonzero hitting bad0; D7633, Z7.832192218161072.**
- **Rφ=.9606797317418199 (lead .7418057), R2=.6198393001165217 (lead .5323), RJ=.4362342545392659, Rfull=−.4941434901343831**, Ea7.5394859840172535,target4.439721362652061,Cfull.019340037063971794. Matches lead ~1e−13. EC in verification JSON.

## Verified NEW n24 = n21new(D7633)⊕line
K24 = 7 K21new rows padded3 zeros + row [0²¹|1,2,3].
- **rank8; hitting all5764800 bad0 by direct-sum theorem; D22899; Z=10.509473441956604.** (Lead guess Z~9.873 is wrong; actual product Z=Z21×Zline=10.50947; flagged.)
- **Rφ=1.1131703946954623 (lead1.1131703946954562), R2=.7010905112052095, RJ=.5174854656284653, Rfull=−.412892279045729**, Ea8.303733947128453,target4.8897584096577775,**Cfull=.011368986302899894**. EC in verification JSON.
- **Beats current n24 1.1169961080013877 by .003825713306 — NEW n24 record;** Rφ positive, R2 positive, no Rφ≤0.

## Pending
No Phase75 w1/w2/w4 other additive variants/n27/n30 or w3 guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Final SEMI-AUDIT — w1/w4/w2/w3 outputs present
- **w1:** K24 first7 N padded3 + line;rank8; **direct hitting all5764800 nonzero bad0** (total coeffs5764801,bad_all_incl_zero1); D MITM12+12=22899,MITM13+11=22899,cartesian22899,expected22899 all match; Z10.509473441956603; Rφ=1.113170394695472,R2=.7010905112052273,RJ=.5174854656284005,Rfull−.412892279045729,Cfull.011368986302899894; additive diffs≤4.15e−13; improvement .0038257133059156; all8 lines equal D3,Rφ .1524906629536505,Z1.3418303776543588.
- **w4:** rank8,hittingbad0,D22899,Rφ=1.1131703946954827,R2=.7010905112052228,RJ=.5174854656283356,Rfull−.412892279045729,Cfull.01136898630289989,Z10.509473441955604; order polish15 no improve identity;22.63s.
- **w2:** direct compact Rφ=1.1131703946941842,R2=.7010905112046713; README/submission complete.
- All confirm w5 independent Rφ=1.1131703946954623 within~1e−12 rounding; **NEW n24 record beats old1.1169961080013877 by .003825713306.** Other variants worse: n27 N+K6min1.257527136>current1.246573236; n30 N+n9C1 1.390362523>current1.374969912; n33 1.519768012>lattice min1.507633660; n36 1.648164688>min1.640297407; n42 N²1.921359463,D58262689. Lattice mins n24 new,n27 current,n30 current,n33 n18new+n15final,n36 n18new²,n39 N+n18new1.780828435,n42 N². w3 output exists variants consistent; docs pending. **Z actual10.509473441956604 not9.873.** No Rφ≤0; positive R2; semi-audit; no finite-only Θ claim.

## FINAL WRAP confirmed — all workers complete
w1/w2/w3/w4 README/submission/outputs all present/audited. w3 variants n24 1.1131703946954556,n27 1.2575271360831635,n30 1.3903625228909366,n42 1.9213594634836113,b* margin additive1.0553158791755946; docs complete. verify_phase75_audit.json pass:true,audit_complete:true; **n24 Z=10.509473441956604**; new n24 record 1.1131703946954623(w5)/rounding workers; beats old1.1169961080013877 by .003825713306; no Rφ≤0; other variants worse; semi-audit; no finite-only Θ claim.
