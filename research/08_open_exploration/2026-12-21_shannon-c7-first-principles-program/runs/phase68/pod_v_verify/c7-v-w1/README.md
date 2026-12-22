# c7-v-w1 — Phase-68 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 68 (goal round 67), timeline solve-phase68, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase68/pod_v_verify/c7-v-w1/; phase0–67 read-only. Pinned env as assigned. Baseline docs README_phase67_baseline.md, submission_phase67_baseline.md; phase67 hash baseline outputs/phase67_hashes_baseline.json.

## Answer — BOTH final-D563 products are GENUINE NEW RECORDS

Own from-scratch: factors RREF/hitting/D-MITM/trie; block-diagonal K21,K24; **full product D-trie over Cartesian factor D sets**; **brute chunked numpy hitting over all nonzero coefficient tuples**. Own factors: **n15 final canonical RREF D563** rank5,piv[0,1,2,5,9],hitbad0/16806, D563, R_phi `.6874849560509926`,R2 `.4250354480634151`,RJ `.3079638415747743`,Rfull `−.27497497505775037`,Z4.349988393135242,Ea5.228641366336081,target3.0789513795739736,Cfull.06056873733902423. K6min rank2,piv[0,1],hitbad0/48,D11,Rphi `.29684740434135803`,R2 `.17195478994956348`,RJ `.14589101945006466`,Rfull `.04817111107854677`,Z1.8005087623960396. n9C1 rank3,piv[0,1,6],hitbad0/342,D41,Rphi `.42968279114913055`,R2 `.26145148765148174`,RJ `.20262957313767194`,Rfull `−.047144442520557384`,Z2.4159773526158603. Matches brief factors within e−14.

### NEW n21 = n15 final D563 ⊕ K6min
- **rank7,pivots[0,1,2,5,9,15,16], D6193 (=563·11), brute hitting bad0/823542 nonzero (all tested), Z7.8321922181610715, Ea6.99903292394196, target4.12146876540425, Cfull.02035019262726538, R_phi `.984332360392342` (pred `.984332360392345`, diff3e−15), R2 `.5969902380129728`>0, R_J `.45385486102446126`, R_full `−.22680386397920405`.**
- **Beats old n21 record `.9887710714387499` by `.004438711046408` — NEW n21 record.** Additivity differences Rphi−8.7e−15,R2−5.8e−15,RJ−3.8e−13,Rfull−4.4e−16,Ea+8.9e−16,target0,Z0,Cfull3.5e−18. D weights/EC in own/outputs/own_products_phase68.json + products_phase68_audit.json.

### NEW n24 = n15 final D563 ⊕ n9C1
- **rank8,pivots[0,1,2,5,9,15,16,21], D23083 (=563·41), brute hitting bad0/5764800 nonzero (all tested), Z10.509473441956603, Ea8.129929224589787, target4.787411307849974, Cfull.011501338141271664, R_phi `1.1171677472000843` (pred1.117167747200118, diff3.4e−14), R2 `.6864869357148864`>0, R_J `.5105934147133802`, R_full `−.32211941757830775`.**
- **Beats old n24 D153² best `1.1181765605792249` by `.001008813379141` — NEW n24 record.** Additivity differences Rphi−3.9e−14,R2−1.0e−14,RJ+9.3e−13,Rfull0,Ea0,target0,Z0,Cfull0.

Both products are finite tensor constructions, **positive far above n9 `.429682791149`** (margins n21 `.554649569243`, n24 `.687484956051`); R2 positive; no Rphi≤0/no counterexample/no global/all-n proof/no Θ. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114).

## MAJOR stale-factor anomaly in worker outputs (must not report as final)
**Pod S w1,w2,w3,w4 outputs just landed are STALE — all use old Phase67 state_b n15 D451 `.7000072712166161`, NOT final D563 `.6874849560509868` required by Phase68 brief/assignment.** Therefore their constructed products are D451 products, not final witnesses:
- w1 summary: n15new_factor D451,K old D451 rows,Rphi .7000072712166161; n21_new D4961,Rphi .996854675557981; n24_new D18491,Rphi1.1296900623657509; n18 old `.852497934170271` etc. Internally those match D451 but obsolete.
- w2 lattice: factors n15new D451; n21 D4961,Rphi .99685467556; n24 D18491,Rphi additive1.129690062357 (also its n15 factor Rphi .7000072712181402 has +1.5e−12 drift); superseded.
- w4 independent audit: K15 rows old D451, D451,Rphi .7000072166165; n21 D4961,.9968546755579881; n24 D18491,1.1296900623657384; internally correct for stale factor, not final-D563 audit.
- w3 landscape: D451,Z same,Rphi .7000072712166165 baseline; order scan/landscape obsolete.
- w5 early: passfalse,only old D451 predictions; prompt predicted n24 typo ~1e−9 flagged; superseded/no final witness audited at snapshot.
**Ignore `.996854675…`/`1.129690062…` and D4961/D18491 as Phase68 final results — those are old D451 products (both worse than current records); the final-D563 products above are D6193/23083 and both beat records.** PodE member outputs absent at our audit snapshot (only scripts); not relied on. PodV w2/w5 snapshots early/partial; not relied on. Flagged to lead urgently; corrected worker outputs may arrive.

## Anomaly/rounding notes
- Brief warns lead approximate `.984332312` /`.1.117167747`; exact additive own `.984332360392342` / `1.1171677472000843`. Old n21 `.9887710714387499`, old n24 `1.1181765605792249`.
- Own factor canonical RREF matches brief D563; raw Phase67 ordering equivalent RREF pivots[0,1,2,5,9] (canonical given rows same rowspace and evaluation).
- No other correction; no proof/counterexample/Θ; no Rphi≤0.

## Receipts
outputs/selftest_phase68.json,outputs/phase68_claim_audit.json,outputs/products_phase68_audit.json,outputs/own_products_phase68.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
