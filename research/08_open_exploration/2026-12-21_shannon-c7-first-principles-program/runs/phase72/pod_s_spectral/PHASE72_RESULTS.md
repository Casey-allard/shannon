# Pod S — PHASE 72 RESULTS CORRECTED (timeline solve-phase72, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + `c7-s-w1..w5`). **Write scope only**
`runs/phase72/pod_s_spectral/`. **Status:** Phase-72 complete **CORRECTED after
PodV/lead refutation**. **No corridor movement:** 3.2588407547461085 ≤ Θ(C7) ≤
3.3176672073940954; no finite-only Θ.

**Task:** independent deep search from n21 D6207/n24 D22759; seek lower/counterexample.

# HEADLINE CORRECTED: NO new record/no counterexample. Earlier w2 lower-left
# ".25097 n21/.300947 n24" claims are RETRACTED—INVALID D-undercoverage artifacts
# (omitted cross-cancellation in row shear). True full-kernel values: n21
# D7985,Rphi1.053620754892,R2 .702756553565 positive; n24 D30869,Rphi
# 1.284632506339,R2 .874244017331 positive — both FAR WORSE than current records
# `.9726393666136804` (n21) and `1.1169961080013877` (n24); NOT records, NOT
# negative R2. No Rphi≤0 found. Old records hold under all valid searches.

**CURRENT RECORDS (unchanged):**
- **n21 D6207:** K21=first6 K18new(D2069) rows padded3 zeros+line row[0^18|1,2,3];
  rank7,hitting823542 bad0,D6207,Z7.8321922181610715; **Rphi .9726393666136804,
  R2 .6022595675936267,RJ .4528014371602320,Rfull−.2848833361462903,
  Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516.** Old
  record remains best; above n9 .429682791149; positive/no Rphi≤0.
- **n24 D22759:** K24=first6 K18new rows padded6 zeros+K6min two rows padded18;
  rank8,hitting5764800 bad0,D22759,Z10.509473441956603; **Rphi1.1169961080013877,
  R2 .6929631464545368,RJ .5174412455216435,Rfull−.31796343615639613,
  Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567.** Old
  record remains best; above n9/n12; positive/no Rphi≤0.

## 1. w2 lower-left shear claims — REFUTED/INVALID (do not use)
w2 corrected-script claims K21 rows first6 K18new|000 + row7[t|1,2,3]
(t=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0]) with D873,Rphi .2509719250035185,
R2−.3212359144086676; K24 first6 K18new|0^6+rows7/8[t5|K6row1],[t6|K6row2]
(t5=[6,1,2,4,5,6,2,0,1,5,0,3,5,5,1,4,0,4],t6=[4,3,4,4,0,5,2,1,1,0,0,2,6,3,6,
0,6,2]) with D341,Rphi .30094710309497197,R2 .12092085818928866. **PodV refuted
these as D-undercoverage artifacts: omitted cross-cancellation; full-kernel MITM/
brute gives n21 D7985,Rphi1.053620754892,R2 .702756553565>0; n24 D30869,Rphi
1.284632506339,R2 .874244017331>0. Both far worse than current records .972639/
1.116996, not records; no negative R2.** Early pre-correction ll21 D813/Rphi
.267935 and ll24 D495/.305028 also invalid/not used. w2 03_ll_records.json,
README/submission claims are RETRACTED—must be read as invalid artifact, not
current. **Do not cite .25097/.300947 as records in any report.** w5 new-record
verification likewise retracted by PodV/lead. w2 valid old-family results: orders
329 n21/335 n24 best Rphi identity rounding; n21 single edits sample60(30 hit)
tied baseline; n24 K18 sample8(4 hit) best1.2067 worse; sign invariant; no lower
in old family. docs need correction flagged.

## 2. w1 old-family n21 deep SA (partial; no lower)
D6207-seeded SA three distinct workers each chain0: main props406,valid187,
unique189,80.11s;b326/140/142/66.08s;c326/146/148/61.27s;total proposals1058,
valid473,sum unique479; best raw .9726393666139064/validation
.9726393666137119 (old baseline rounding,not lower);D6207,rank7,hitting823542
bad0,Z7.832192218161072,R2 .6022595675936238,RJ .452801437160,Rfull
−.284883336146,target4.195111018013183. Local order all210 swaps identity local
optimum. No lower/no Rphi≤0; partial incomplete; docs present.

## 3. w3 old-family structure/guidance (complete; superseded scope for new shears)
n21 D6207 rank7,pivots[0,1,2,3,5,9,18],free14,RREF98 degrees,MI(18|3)=0,gap
.370379799020,b*margin.919988992483,Iq20.989388621169 ratio21.579826338147.
n24 D22759 rank8,pivots[0,1,2,3,5,9,18,19],free16,RREF128 degrees,MI(18|6)=0,gap
.424032961547,b*margin1.064069383709,Iq23.994693945084 ratio21.481448120725.
K6 all720 perms identity best .29684740434135826;n18 random300+swap600 identity
.8201487036600756;n21 random orders minRphi1.319635;n24 min1.496413;K6 single
edits72/25hit none lower;n21 lines49/all8 hitting equal. Rphi≥R2 strict;no
Rphi≤0;old below-n9 cuts55.82%/61.53%; docs present. **Structure computed for
old product family, not valid lower-left artifacts.**

## 4. w4 independent old-family factor-order audit (complete; no lower)
K6 all720 perms identity best;n18 random300+600 swap identity .8201487036600756;
direct n21 .9726393666139126 rounding vs .9726393666136804,rank7,hitting823542
bad0;direct n24 1.1169961080009392 rounding vs1.1169961080013877,rank8,hitting
5764800 bad0;wall26.2s. No genuine lower;coverage limited factor-order/direct
product,not full arbitrary mutation;docs present.

## 5. Audit/status/open
w5 earlier new-record verification is **RETRACTED** after PodV/lead refutation;
baseline n21/n24 records revert to `.9726393666136804` and
`1.1169961080013877`. **PodV full-kernel true values for w2 shear artifacts:
n21 D7985 Rphi1.053620754892,R2.702756553565; n24 D30869 Rphi1.284632506339,
R2.874244017331 — both worse than records.** No valid new record/no
counterexample/no Rphi≤0 found. **Open:** old n21/n24 records hold;w2 lower-left
claims invalid/retracted;need full MITM/brute for any future shear candidate;
w1 partial old family,w3/w4 old family;global min not proven;no all-n proof;
Rphi positivity proof absent;float64;no exact/interval cert;no finite-only Θ;
corridor unchanged.

## 6. Files
`PHASE72_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/`, `w1_n21_deep/`,
`w2_orders_edits/` (new-record claims INVALID/retracted), `w3_structure_guidance/`,
`w4_independent_deep/`, `w5_phase72_audit/` (new-record audit retracted).
