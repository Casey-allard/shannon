# c7-v-w1 — Phase-78 independent exact verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 78 (goal round 77), timeline solve-phase78, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase78/pod_v_verify/c7-v-w1/; phase0–77 read-only. Pinned env as assigned. Baseline docs README_phase77_baseline.md, submission_phase77_baseline.md; phase77 hash baseline outputs/phase77_hashes_baseline.json.

## Answer — NO genuine lower n21 candidate; current D7721 holds; NO Rphi≤0

Own full RREF/MITM/complete trie/chunked brute all823542 nonzero on brief canonical current D7721 K:
**rank7, pivots [0,1,2,3,4,7,11], hitting bad0/823542, D7721, Z7.832192218161072, Ea7.495250506851114, target4.4136727443008965, Cfull.019341592981391733, R_phi `.9468978101681325`, R2 `.6035790071966813` >0, RJ `.4161688672901338`, Rfull `−.4681753191386666`**; hist `{0:1,3:2,4:6,5:12,6:20,7:44,8:64,9:140,10:258,11:372,12:546,13:698,14:958,15:1374,16:1472,17:1058,18:510,19:156,20:28,21:2}` matches sum7721. Reported range `.9468978101681209–.9468978101683643` is e−13/e−14 rounding; own authoritative. **No captured genuine lower; record holds; n24 unchanged.**

### PodE w1/w2 waves: baseline ties / e−15 rounding / gauge variants
- w1 budget300s (11 roles), w2 budget200s (10 roles) completed all exit0. Both state best K differ from brief baseline and each other (gauge variants, e.g. w1 state row2col10 5→2,row4col15 5→2; w2 state row4col9 5→2; row0col20 etc) yet **own full both: rank7,piv[0,1,2,3,4,7,11],D7721,hitbad0/823542,Rphi `.9468978101681325`,R2 `.6035790071966813`,RJ `.4161688672901338`,Rfull `−.4681753191386666`,hist/EC baseline identical**. Reported `.9468978101681191` is e−15 rounding below own `.1325`, **not genuine lower**; w5 Decimal100 audits confirm candidates equal baseline decimal to100 digits. Receipts `own_state_w1final_phase78.json`, `own_state_w2final_phase78.json`.
- w1/w2 structural SA/evolution/colfull/sweep logs no improvement; w2 worker total counts incl 3770 proposals/1253 feasible evals/119324 order evals/no repair changes best. w1 final `best_overall`/exact-top baseline; no further wave/candidate.
- **w2 alternate order candidate:** perm `[0,1,2,3,4,5,6,7,8,11,10,9,12,13,14,15,16,17,18,19,20]`, own full **rank7,piv[0,1,2,3,4,7,9],D7721,hitbad0/823542,R_phi `.9468978101681333`** (vs baseline `.1325`, diff+8e−16 rounding tie, NOT lower), **R2 `.6032225582097999` improves lower −.000356449** vs baseline `.6035790071966813`, **RJ `.4177572119243065` regresses higher +.001588345**, Rfull `−.4681753191386666` same. Secondary R2-only order tradeoff, not R_phi record. Receipt `own_w2_order_candidate_phase78.json`; independent w4/w5 agree.
- w4 independent: baseline high rounding `.9468978101681396`/reported `.1405`; no genuine lower; w3 order search `new_best_found False`; w5 baseline/alternate order audits pass. PodS w4 extra seeds all old/historical, best baseline high rounding.

## CRITICAL — w3 `03_shear.json` shear “records” INVALID, refuted
w3 reported 1251 feasible column shears with fake Rphi range `[.615120,1.117289]`, e.g. best `[9,4,4]` D2069,Rphi .615120; R2 best `[20,0,3]` D2009,R2 .118809; RJ best `[10,2,4]` D2069,RJ−.060327; Rfull best `[10,15,2]` D4485,Rfull−.919288. **These are NOT valid code metrics and must not be ledgered.** w3's own `all_checks_ok:false`; `shear_D_transport_equals_own_MITM_on_samples` fails with `equals_own_MITM:false` for every sample. Its `transport_D` formula wrongly replaces a coordinate / yields shrunken fake D (2069 etc) instead of full-kernel box D—partial D bug forbidden. Row-shear gauge and rank/hit checks pass, but the D transport check fails.

Own full independent tests of the four reported best shears (construct K'[:,j]=K[:,j]+a K[:,k], then own RREF/MITM/trie/full brute all823542):
- **[9,4,4]** claimed D2069,Rphi .615120: own **D7721,hitbad0/823542,hist baseline,**Z7.832192218161072,Ea7.495250506851114,target4.4136727443008965,Cfull.019341592981391733, **R_phi .9468978101681325,R2 .6035790071966813,RJ .4161688672901338,Rfull−.4681753191386666** — just baseline metrics!
- **[20,0,3]** claimed R2 .1188/Rphi .704: own same baseline code metrics D7721,hitbad0, **.9468978101681325,.6035790071966822,.4161688672901347,−.4681753191386666**.
- **[10,2,4]** claimed RJ−.0603/Rphi .693: own same baseline D7721,hitbad0, **.9468978101681325,.6035790071966822,RJ .4161688672901338,−.4681753191386666**.
- **[10,15,2]** claimed Rfull−.9193/Rphi .821: own **D8533,hitbad0,Rphi 1.138042341230932,R2 .7687523419139488,RJ .539758886035318,Rfull−.6929444358099297** (changed code but far WORSE than baseline, actual D8533 not4485).
Receipts `own_shear_9_4_4.json`, `own_shear_20_0_3.json`, `own_shear_10_2_4.json`, `own_shear_10_15_2.json`; full w3 claims in `outputs/deepsearch_phase78_audit.json`. **Do not treat any w3 shear Rphi<baseline as real.** No genuine Rphi≤0 anywhere.

## Stale/rounding/scope notes
No stale targets used as current: old D7633 order `.959411`,D7015 `.9515559`,ordered D7317 `.967705`,natural `.9644766`,order `.960993`,old product `.972639`,D1689/D2101/n15D563 historical only. No raw-key/order/pivot/int64 overflow in own valid evaluations; spread e−13/e−14 rounding (w1/w2 state e−15 rounding). Only w3 transport bug, refuted. n24 Phase77 official record `1.099388473121775` D23163 =7721·3 via D7721 K⊕line unchanged; no valid new n21 lower → no new n24 propagation needed.

## Verdict/carried
Finite stochastic structural/order search **not global proof/no all-n positivity/no Θ**; no R_phi≤0; R2 positivity dead finite; R_phi actual positive sole live/unproved. Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN. Current records n12 `.559088280290`, n15 `.6874849560509926`, n18 `.8201487036600299`, n21 `.9468978101681325` D7721, n24 `1.099388473121775` D23163.

## Receipts
outputs/selftest_phase78.json,outputs/phase78_claim_audit.json,outputs/deepsearch_phase78_audit.json,outputs/own_baseline_D7721_phase78.json,outputs/own_state_w1final_phase78.json,outputs/own_state_w2final_phase78.json,outputs/own_w2_order_candidate_phase78.json,outputs/own_shear_9_4_4.json,outputs/own_shear_20_0_3.json,outputs/own_shear_10_2_4.json,outputs/own_shear_10_15_2.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
