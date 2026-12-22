# Pod S — POD_REPORT Phase 72 CORRECTED

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase72 (w5 task-276) |
| Phase | 72 — independent deep search from n21 D6207/n24 D22759 |
| Write scope | `runs/phase72/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-72 complete **CORRECTED after PodV/lead refutation** |

## Headline CORRECTED: w2 .25097 n21/.300947 n24 claims RETRACTED; current records hold; no Rphi≤0
**PodV/lead refutation:** w2 `03_ll_records.json` ".2509719250035185 n21/.30094710309497197 n24" are **INVALID D-undercoverage artifacts** (omitted cross-cancellation in row shear). True full-kernel MITM/brute: **n21 D7985, Rphi1.053620754892, R2 .702756553565 positive; n24 D30869, Rphi1.284632506339, R2 .874244017331 positive — both FAR WORSE than current records `.9726393666136804` (n21) and `1.1169961080013877` (n24); NOT records, NOT negative R2. Do not report .25097/.300947 as records.** Current old records hold; no valid new record/no Rphi≤0.

**CURRENT RECORDS unchanged:**
- **n21 D6207:** K21=first6 K18new(D2069) rows padded3 zeros + line row[0^18|1,2,3]; rank7,hitting823542bad0,D6207,Z7.8321922181610715; **Rphi .9726393666136804,R2 .6022595675936267,RJ .4528014371602320,Rfull−.2848833361462903,Ea7.124091387305716,target4.195111018013183,Cfull.020035938722389516.** Above n9 `.429682791149`; Rphi positive/no≤0.
- **n24 D22759:** K24=first6 K18new rows padded6 zeros+K6min two rows padded18; rank8,hitting5764800bad0,D22759,Z10.509473441956603; **Rphi1.1169961080013877,R2 .6929631464545368,RJ .5174412455216435,Rfull−.31796343615639613,Ea8.130234981800394,target4.787591356837741,Cfull.011451575952486567.** Above n9/n12; positive/no≤0.

### w2 lower-left artifact detail
Claimed K21 first6 K18new|000 + row7 `[t|1,2,3]`, t=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0], claimed rank7/hitting823542/D873/Rphi .2509719250035185/R2−.3212359144086676. Claimed K24 first6 K18new|0^6 + rows7/8 `[t5|K6row1],[t6|K6row2]`, t5=[6,1,2,4,5,6,2,0,1,5,0,3,5,5,1,4,0,4], t6=[4,3,4,4,0,5,2,1,1,0,0,2,6,3,6,0,6,2], claimed D341/Rphi .30094710309497197/R2 .12092085818928866. **Both refuted; true full-kernel D/Rphi/R2 above; w2 03_ll_records/README/submission claims and w5 new-record verification RETRACTED. Early ll21 D813/.267935 and ll24 D495/.305028 also invalid/not used.** w2 valid old-family: orders329 n21/335 n24 bestRphi identity rounding; n21 single edits sample60(30 hit) tie; n24 K18 sample8(4 hit) best1.2067 worse; sign invariant. Docs need correction flagged.

### w1/w3/w4 old-family valid searches (no lower)
- **w1** D6207-seeded old-family SA partial: main props406,valid187,unique189,80.11s;b326/140/142/66.08s;c326/146/148/61.27s;total proposals1058,valid473,sum unique479; best raw `.9726393666139064`/validation `.9726393666137119` old baseline rounding,D6207,rank7,hitting823542bad0,Z7.832192218161072,R2 .6022595675936238,target4.195111018013183; local order all210 swaps identity local optimum; no lower/no Rphi≤0; partial; docs present.
- **w3** old-family structure/guidance: n21 D6207 rank7,pivots[0,1,2,3,5,9,18],free14,RREF98,MI(18|3)=0,gap.370379799020,b*margin.919988992483,Iq20.989388621169 ratio21.579826338147; n24 D22759 rank8,pivots[0,1,2,3,5,9,18,19],free16,RREF128,MI(18|6)=0,gap.424032961547,b*margin1.064069383709,Iq23.994693945084 ratio21.481448120725; K6 all720 identity;n18 random300+swap600 identity .8201487036600756;n21 random orders minRphi1.319635;n24 min1.496413;K6 single edits72/25hit none lower;n21 lines49/all8 hitting equal;Rphi≥R2 strict;no Rphi≤0;not valid artifact structure;docs present.
- **w4** old-family factor-order audit: K6 all720 identity best .29684740434135826;n18 random300+600 swap identity .8201487036600756;direct n21 .9726393666139126 rounding vs .9726393666136804,rank7,hitting823542bad0;direct n24 1.1169961080009392 rounding vs1.1169961080013877,rank8,hitting5764800bad0;wall26.2s;no lower;coverage limited factor-order/direct product;docs present.

### Audit/open
w5 earlier new-record verification RETRACTED after PodV/lead refutation; old n21/n24 baselines and old-family no-lower remain. **True full-kernel w2 shear values D7985/Rphi1.053620754892/R2.702756553565 (n21) and D30869/Rphi1.284632506339/R2.874244017331 (n24) are worse than current records; no negative R2, no new records.** No valid Rphi≤0. Semi-audit only; no all-n proof.

**Open:** current n21 `.9726393666136804`,D6207 and n24 `1.1169961080013877`,D22759 hold; w2 lower-left claims invalid/retracted;true full-kernel values positive/worse than records;no valid new record/no Rphi≤0; valid full-kernel shears not explored;w1 partial old family;w3/w4 old-family;global min not proven;no all-n proof;Rphi positivity proof absent;float64;no exact/interval cert;no finite-only Θ;corridor unchanged.

Files: PHASE72_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_n21_deep/, w2_orders_edits/
(claims invalid/retracted), w3_structure_guidance/, w4_independent_deep/,
w5_phase72_audit/ (new-record audit retracted).
