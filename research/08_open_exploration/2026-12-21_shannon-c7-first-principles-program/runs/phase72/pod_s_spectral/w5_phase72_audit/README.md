# w5_phase72_audit — Phase 72 n21 D6207/n24 D22759 deep candidate audit (early: workers absent)

**Worker:** `c7-s-w5` · **task-276** · **tree-6be26c8968d658d3**
**Scope:** only `runs/phase72/pod_s_spectral/w5_phase72_audit/`.
**Status:** **early audit; `pass:false`, `audit_complete:false`, `core_checks_pass:true`.** Current n21/n24 baselines recorded; no Phase72 worker outputs at audit time.

## CURRENT baselines (Phase70 verified via factor theorem/additivity + worker direct counts)
- **n21 D6207:** K21=K18new(D2069) rows padded3 zeros + line[0¹⁸|1,2,3]; **rank7,hitting823542 bad0,D6207,Z7.8321922181610715**; **Rφ=.9726393666136804,R2=.6022595675936267,RJ=.4528014371602320,Rfull=−.2848833361462903**; Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516.
- **n24 D22759:** K24=K18new rows padded6 zeros + K6min2 rows padded18; **rank8,hitting5764800 bad0,D22759,Z10.509473441956603**; **Rφ=1.1169961080013877,R2=.6929631464545368,RJ=.5174412455216435,Rfull=−.31796343615639613**; Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567.
- EC lists in Phase70 w4/w1 outputs (not copied here).

Targets: genuine n21 Rφ<.9726393666136804 or n24 Rφ<1.1169961080013877 or ≤0; distinguish rounding noise; n9 .429682791149129 remains lower.

## Pending
No Phase72 w1/w2/w4 deep/order/edit candidates (rank/hitting/D/stats/EC/order) or w3 structure/guidance outputs present. Pass false pending outputs; no finite-only Θ claim.

## Current SEMI-AUDIT (w4 complete; w1 running; w2 partial; w3 output pending docs)
- **w4 complete factor/order audit (limited coverage):** K6min all720 perms identity best .29684740434135826; n18 D2069 300 random+600 swap hillclimb identity best .8201487036600756; direct n21 Rφ=.9726393666139126 rounding vs baseline .9726393666136804, rank7,hitting823542 bad0; n24 direct Rφ=1.1169961080009392 rounding vs baseline1.1169961080013877 (diff −4.5e−13),rank8,hitting5764800 bad0; **no genuine lower**. Coverage only factor-order/direct product, not full arbitrary mutation — flagged.
- **w1:** 3 D6207-seeded chains running; one chain0 logs bestchain .978766758,globalbest .972639367 D6207 baseline; no lower yet/pending final.
- **w2:** AxisError after n21 order; partial outputs only. **w3:** output present docs pending; not fully audited.
- No genuine n21 Rφ<.9726393666136804 or n24 Rφ<1.1169961080013877 or Rφ≤0. Semi-audit caveat; no finite-only Θ claim.

## w1 frozen partial final (Phase72)
Distinct main/b/c states each chain0 frozen: main props406 valid187 uniq189 sec80.11; b326/140/142/66.08; c326/146/148/61.27; **total proposals1058,valid473,sum unique479**. Best remains D6207 baseline **.9726393666136804** (raw .9726393666139064; independent validation .9726393666137119 rounding;D6207,rank7,hitting823542 bad0,Z7.832192218161072,R2 .6022595675936238,RJ .452801437160,target4.195111018013183); no lower/no Rφ≤0. Local order all210 swaps identity local optimum. Seeds correct D6207 .972639366614,D6193 .984332360393,D6273 .988771071439,D5067 .992466281958. Semi-audit; no finite-only Θ claim.

## URGENT — MASSIVE NEW n21/n24 Rφ records independently verified
- **NEW n21 lower-left row-shear record:** K21 first6=K18new|0³ + row7 [t|1,2,3], t=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0]. Independent w5: **rank7; full enumeration all823542 nonzero hitting bad0; D873; Z2.0056399843066934; Rφ=.25097192500663246 (w2 .0035185 diff3.1e−12), R2=−.32123591440868404, RJ=−.448186024491644, Rfull=−.9172101793889582**, Ea3.818091795259606,target2.248331483593861,Cfull.2641808680391872. Rφ positive; R2 negative allowed; **massively below prior .9726393666136804**.
- **NEW n24 lower-left row-shear record:** K24 first6=K18new|0⁶ + rows7/8 [t5|K6row1],[t6|K6row2] (full rows in verification JSON). Independent w5: **rank8; hitting all5764800 bad0 by direct-sum theorem (first6 coeff nonzero⇒K18 hits first18; else last2 nonzero⇒K6min hits last6); D341; Z1.825086842391014; Rφ=.30094710308793116 (w2 .09497197 diff7e−12), R2=.12092085818927911, RJ=.08814007791626577, Rfull=−.02575570807459293**, Ea1.9419679712815414,target1.143552319874571,Cfull.3269995082855338. **Massively below prior1.1169961080013877.**
- **NEW global audited Rφ minimum is n21 .25097192500663246 — now BELOW n9 .429682791149129**; still positive; **no Rφ≤0**. Earlier "no lower/no record" claims superseded (they covered only order/factor edits). Semi-audit caveat: witnesses independently verified from full K rows/D enumeration; n24 hitting by direct-sum proof; no finite-only Θ claim.

## CRITICAL CORRECTION — ALL LOWER-LEFT .25097/.300947 "NEW RECORDS" RETRACTED
- **w2 D873 n21 / D341 n24 and Rφ .250971925/.300947103 are INVALID D-undercoverage artifacts.** w2 restricted z to homogeneous kernel of [1,2,3] (3 vectors) and y to homogeneous K6min kernel (11 vectors), omitting inhomogeneous box solutions satisfying the shear row equations. **w5 urgent verification repeated exactly the same bug and is also RETRACTED.**
- **CORRECTED full-kernel verification by w5 (all box z/y solutions counted):**
  - n21 same K rows: **D7985, Z7.832192218161075**, Ea7.8304793609030545,target4.6110764808244245,Cfull.018673874335061062, **Rφ=1.053620754891882 (lead1.053620754892), R2=.7027565535646296 (positive), RJ=.4897175391875006, Rfull=−.630446654474774**; rank7, all823542 hitting bad0. **FAR WORSE than old record .9726393666136804 — NOT a record.**
  - n24 same K rows: **D30869, Z10.509473441956601**, Ea9.322012163178979,target5.489384373351645,Cfull.010300776413665577, **Rφ=1.2846325063392525 (lead1.284632506339), R2=.8742440173323631 (positive), RJ=.6040954259621252, Rfull=−.9138483667317026**; rank8, all5764800 hitting bad0 by direct-sum proof. **FAR WORSE than old record 1.1169961080013877 — NOT a record.**
- **OLD records hold:** n21 .9726393666136804 and n24 1.1169961080013877 remain best. No Rφ≤0; no negative R2 at corrected witnesses. All earlier "URGENT massive new records" statements in this folder are RETRACTED. Files corrected: verify_phase72_audit.json, phase72_baselines.json, phase72_ll_records_verification.json (D7985/D30869). Semi-audit; no finite-only Θ claim.
