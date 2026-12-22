# Pod S lead submission — Phase 72 (timeline solve-phase72) CORRECTED

- Same five workers under runs/phase72/pod_s_spectral/.
- **CRITICAL CORRECTION after PodV/lead refutation: w2 lower-left claims
  `.2509719250035185 n21/.30094710309497197 n24` are RETRACTED—INVALID
  D-undercoverage artifacts (omitted cross-cancellation in row shear). True
  full-kernel MITM/brute values: n21 D7985,Rphi1.053620754892,R2 .702756553565
  positive; n24 D30869,Rphi1.284632506339,R2 .874244017331 positive — both FAR
  WORSE than current records `.9726393666136804` (n21) and `1.1169961080013877`
  (n24); NOT new records, NOT negative R2. Do not report .25097/.300947 as
  records. No valid new record/no counterexample/no Rphi≤0 found. Old records
  hold. w2 docs/03_ll_records corrected retraction; w5 new-record audit
  retracted.**
- CURRENT RECORDS unchanged: **n21 D6207** K21=first6 K18new(D2069) rows padded3
  zeros+line row[0^18|1,2,3],rank7,hitting823542bad0,D6207,Z7.8321922181610715,
  Rphi .9726393666136804,R2 .6022595675936267,RJ .4528014371602320,Rfull
  −.2848833361462903,Ea7.124091387305716,target4.195111018013183,Cfull
  .020035938722389516. **n24 D22759** K24=first6 K18new rows padded6 zeros+
  K6min2 rows padded18,rank8,hitting5764800bad0,D22759,Z10.509473441956603,
  Rphi1.1169961080013877,R2 .6929631464545368,RJ .5174412455216435,Rfull
  −.31796343615639613,Ea8.130234981800394,target4.787591356837741,Cfull
  .011451575952486567. Both above n9 .429682791149; Rphi positive/no≤0.
- w2 valid old-family: n21 orders329 unique evals(210 swaps+40 random+80 anneal)
  bestRphi identity .9726393666160051 rounding,bestR2 .31641102899704343 perm
  [0,1,2,3,10,5,6,7,8,9,4,11,12,13,14,15,16,17,18,19,20],Rphi1.050132663728225;
  n24 orders335 unique evals(276 swaps+20 random+40 anneal) bestRphi identity
  1.1169961080094595 rounding,bestR2 .40711460785699316 same swapped block
  perm,Rphi1.1944894051216783;sign flips invariant;n21 single edits sample60
  (30 hitting) tied baseline;n24 K18 sample8(4 hitting) best1.2067271871 worse.
  No lower in valid searches. Invalid early ll21 D813/.267935,ll24 D495/.305028
  not used. w2 README/submission/03_ll_records now retracted/corrected.
- w1 old-family D6207-seeded SA partial: main props406,valid187,unique189,80.11s;
  b326/140/142/66.08s;c326/146/148/61.27s;total1058 proposals,473 valid,sum479;
  best raw .9726393666139064/validation .9726393666137119 baseline rounding,
  D6207,rank7,hitting823542bad0,Z7.832192218161072,R2 .6022595675936238,target
  4.195111018013183;local order all210 swaps identity local optimum;no lower/
  no Rphi≤0;partial;docs present.
- w3 old-family structure/guidance:n21 D6207 rank7,pivots[0,1,2,3,5,9,18],
  free14,RREF98,MI(18|3)=0,gap.370379799020,b*margin.919988992483,Iq
  20.989388621169 ratio21.579826338147;n24 D22759 rank8,pivots[0,1,2,3,5,9,18,
  19],free16,RREF128,MI(18|6)=0,gap.424032961547,b*margin1.064069383709,Iq
  23.994693945084 ratio21.481448120725;K6 all720 perms identity;n18 random300+
  swap600 identity .8201487036600756;n21 random orders minRphi1.319635;n24
  1.496413;K6 single edits72/25hit none lower;n21 lines49/all8 hitting equal;
  Rphi≥R2 strict;no Rphi≤0;not valid artifact structure;docs present.
- w4 old-family factor-order audit:K6 all720 identity;n18 random300+swap600
  identity .8201487036600756;direct n21 .9726393666139126 rounding vs
  .9726393666136804,rank7,hitting823542bad0;direct n24 1.1169961080009392
  rounding vs1.1169961080013877,rank8,hitting5764800bad0;wall26.2s;no lower;
  limited coverage factor-order/direct product;docs present.
- w5 earlier new-record verification RETRACTED after PodV/lead refutation; old
  baselines/old-family no-lower remain. **PodV full-kernel true values:
  n21 D7985,Rphi1.053620754892,R2 .702756553565;n24 D30869,Rphi1.284632506339,
  R2 .874244017331; both positive/worse than records.** Semi-audit only;no all-n.
- Open: current n21 .9726393666136804,D6207 and n24 1.1169961080013877,D22759
  hold;w2 lower-left claims invalid/retracted;true full-kernel values positive/
  worse than records;no valid new record/no Rphi≤0;valid full-kernel shears not
  explored;w1 partial old family;w3/w4 old-family;global min not proven;no all-n
  proof;Rphi positivity proof absent;float64;no exact/interval cert;no finite-
  only Θ claim;corridor unchanged.
