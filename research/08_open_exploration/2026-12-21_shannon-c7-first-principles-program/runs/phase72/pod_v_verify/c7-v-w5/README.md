# c7-v-w5 (Phase 72) — **CRITICAL REFUTATION: PodS w2 claimed n21 `.2509719250035185` D873 / n24 `.300947103094972` D341 are INVALID D-undercoverage artifacts, NOT records and NOT negative-R₂ counterexamples.** True full-kernel: n21 D**7985**, Rφ**1.053620754891881**, R₂**+.7027565535646527 positive**, R_J`.4897175391877875`, Rfull−`.6304466544747749`; n24 D**30869**, Rφ**1.2846325063392783**, R₂**+.8742440173323756 positive**, R_J`.6040954259614217`, Rfull−`.9138483667316981` — both **worse** than current n21 `.9726393666136968` / n24 `1.1169961080014525`. Root corrected/retracted00:51:54; lead own and w4 v2 agree. No genuine valid lower at snapshot00:51:58; searches partial/incomplete → evidence only, no negative proof. Current records unchanged; positive above n9. **Entry count 8.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p72_lowerleft.py`,
`outputs/prior_art_phase72.txt`, `outputs/independent_phase72_lowerleft.json`,
`outputs/verify_p72_lowerleft_output.txt`, `outputs/final_sha256.txt`.
Pinned env; only in-scope writes; no git/installs/pycache/npy from me.

## 0. Refuted PodS w2/w5 claim — independent full-kernel audit

PodS w2 `outputs/02_summary.json` claimed n21 Rφ`.2509719250035185` D873/R₂−.321236 and n24 Rφ`.300947103094972` D341/R₂+.120921 (initially propagated by PodS w5/root00:50:58; root **corrected/retracted00:51:54**). My `scripts/audit_p72_lowerleft.py` → `outputs/independent_phase72_lowerleft.json` independently checks the actual witness matrices from `02_summary.json`:

### n21 candidate (K21_rows = baseline K18 padded3 zeros + last row `[t|1,2,3]`, t=[0,3,0,6,2,2,1,1,6,4,4,1,2,2,4,1,6,0])

- **rank_F7=7, RREF pivots `[0,1,2,3,4,5,9]`** (NOT baseline pivots), brute all823542 nonzero hitting_bad0 (hitting valid), **true full-kernel D=7985, NOT 873.**
- hist `{0:1,3:2,4:2,5:8,6:24,7:44,8:88,9:166,10:262,11:388,12:550,13:802,14:1116,15:1392,16:1430,17:1034,18:480,19:160,20:34,21:2}`; Z7.832192218161073 (actual, not reported2.00564), Ea7.830479360903055, target4.6110764808244245, Cfull.018673874335061073, **Rφ=1.053620754891881, R₂=.7027565535646527 positive (NOT negative−.321236)**, R_J=.4897175391877875, Rfull−.6304466544747749, H−L2.0582424475931655.
- **All worse than current n21 `.9726393`/R₂.6022596/R_J.4528014/Rfull−.2848833. NOT a record, NOT negative R₂, NOT below n9.**

### n24 candidate (K24_rows = baseline K18 padded6 zeros + rows `[t5|K6row1]`, `[t6|K6row2]`; t5=[6,1,2,4,5,6,2,0,1,5,0,3,5,5,1,4,0,4], t6=[4,3,4,4,0,5,2,1,1,0,0,2,6,3,6,0,6,2])

- **rank_F7=8, RREF pivots `[0,1,2,3,4,5,6,9]`** (NOT baseline pivots), **brute ALL5764800 nonzero codewords hitting_bad0** (valid full enumeration), **true full-kernel D=30869, NOT 341.**
- hist `{0:1,3:2,4:2,5:6,6:14,7:52,8:102,9:196,10:402,11:616,12:1022,13:1626,14:2230,15:3136,16:4212,17:5018,18:5064,19:3918,20:2126,21:830,22:250,23:42,24:2}`; Z10.509473441956604 (actual, not1.825087), Ea9.322012163178973, target5.489384373351641, Cfull.010300776413665568, **Rφ=1.2846325063392783, R₂=.8742440173323756 positive (NOT .120921)**, R_J=.6040954259614217, Rfull−.9138483667316981, H−L2.352277082963618.
- **All worse than current n24 `1.1169961`/R₂.6929631/R_J.5174412/Rfull−.3179634. NOT a record.**

### Root cause and cross-check

- w2 computed D only as `d18` with separate `t·d=0` × ker(L), **missing cross-cancellation `d18·t+d_line·L=0`** in the full kernel of K21/K24. Undercoverage 873 vs7985 (~9.14×) and 341 vs30869 (~90.5×) inflated Z drop/flipped R₂ negative/fabricated huge Rφ lowering.
- Lead own full-kernel `own_p72_lowerleft_verify.json`: n21 D7985,Rφ1.0536207548921839,R₂+.7027565535650808,R_J.48971753918824756,Rfull−.630446654474774; n24 D30869,Rφ1.2846325063386645,R₂+.8742440173314128,R_J.6040954259605442,Rfull−.9138483667316981; matches our values within≤6e−13. w4 interim D30855 off14 superseded by lead/w1/our D30869. **No negative R₂ counterexample from these; existing R₂ positivity refutation Phase46/47 remains independent.**

## 1. Current baselines valid; no genuine valid lower at snapshot

- **n21 current `.9726393666136968` D6207:** rank7,piv[0,1,2,3,5,9,18],hit823542bad0; our Phase70 independent full audit direct Rφ`.9726393666137003`,R₂`.6022595675936238`,R_J`.4528014371596827`,Rfull−`.2848833361462906`; brief/w4 rounding≤~2e−13.
- **n24 current `1.1169961080014525` D22759:** rank8,piv[0,1,2,3,5,9,18,19],hit5764800bad0; our Phase70 independent direct Rφ`1.1169961080013806`,R₂`.6929631464545203`,R_J`.5174412455223178`,Rfull−`.3179634361563961`; brief/w4/PodE w2 rounding; PodE w2 baseline1.1169961080013726/lib66 diff2.04e−14.
- **PodS w1 partial n21 deep anneal:** seeded n21_D6207_final plus old D6193/D6273/D5067 historical; three states main/b/c chain0 frozen, total proposals1058,valid473,sum unique479; best validated baseline D6207 `.9726393666137119`,R₂.6022595675936238,R_J.4528014371596054,Rfull−.2848833361462906; local all210 swaps identity optimum; lower_found False, Rφ≤0 False.
- **PodS w4:** orders/products baseline n18 .8201487036600756,K6min/n18 orders identity, n21_final rank7 hit823542bad0 D6207,n24_final rank8 D22759; new_n21_record False,new_n24_record False, wall26.18s.
- **PodS w2 valid parts:** baseline evaluator Rφ21 .9726393666160051 offset2.3e−12,Rφ24 1.1169961080094595 offset8.1e−12; signflip diff0; n21 order unique329,n24 unique335 best identity baseline, best R₂ alternatives .316411/.407115 positive higherRφ; n21 edits60 best .9726393666160043 no improvement. Its lower-left claims invalid above.
- **PodE w2:** baseline n24 verified; smoke search8 roles complete at baseline1.1169961080013726 D22759,wall6.5–9.3s each, no improvement; full deep not present at snapshot. PodE w1 baseline scripts/no search outputs; PodE w3 baseline verify in progress; w5 baseline audit; root E absent poll. No genuine lower.
- **Searches partial/incomplete → evidence only, NOT negative proof.**

## 2. Records/carried/hygiene

- Current records unchanged: n21 `.9726393666136968` D6207; n24 `1.1169961080014525` D22759; n18 `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12 `.5590882802896169`; n9 `.429682791149` lower absolute; all positive. False `.250971925 D873`/`.300947103 D341` retracted; true non-product candidate D7985/30869 worse metrics.
- All active seeds/bests current records; old n21 .984332/old n24 1.117167/n18 D1689/D2101/D2099/n15D563 historical only. Rounding offsets≤8.1e−12 flagged; int64-safe brute/MITM/trie no overflow; true candidate pivots differ baseline. No valid Rφ≤0/no valid negative-R₂ counterexample/no proof/Θ.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; Rφ sole live positive relaxation all-n unproved. α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(C7²)=10, α(C7³)=33, α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open; corridor unchanged. c_H=.027083737 stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T.
- **Hygiene:** PodS root corrected00:51:54; E root absent our poll; PodE w2 generated its own `__pycache__/03_search_n24.cpython-315.pyc` at00:52:20 (worker-side, not mine); no pycache from me; no npy from me; no Pod T. Warning: do not cite `.250971925`/`.300947103` or D873/341 or negative R₂ as results; they are undercoverage artifacts. **No complete proof; no corridor movement.**
