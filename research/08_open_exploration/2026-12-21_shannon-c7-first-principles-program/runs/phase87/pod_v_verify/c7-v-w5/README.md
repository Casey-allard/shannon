# c7-v-w5 (Phase 87) — **SNAPSHOT05:26:09 EVIDENCE ONLY: NO strict lower n9 Rphi below converged Decimal `.429682791149131…`; no Rφ≤0/no proof/Θ; no new n9 lower → no n30 propagation; PodE no outputs/overall partial → no negative proof. Count: 6 entries.**

## Independent full-kernel baseline and candidate audits

`scripts/audit_p87_n9.py` → `outputs/independent_phase87_n9_audit.json`:
- Brief canonical K9: **rank3,RREF piv `[0,1,6]`, brute ALL342 nonzero hittingbad0, full-kernel MITM D41, hist sum41** `{0:1,3:2,4:2,5:8,6:8,7:8,8:10,9:2}`.
- My direct float: **Z2.4159773526158603,Ea2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208,Rphi.429682791149131,R2.26145148765148174,RJ.20262957313767305,Rfull−.047144442520557606,H−L.8821039061113567.**
- Brief converged Decimal Rφ `.429682791149131…` (prec100+ authoritative), float `.429682791149131`; my float prints same. Brief R₂.2614514876514813 positive,R_J.20262957313767127,Rfull−.047144442520557384,H−L.8821039061113567; my R₂/R_J/Rfull differ≤2e−15 rounding. w2 base safe `.42968279113892316` offset−1.2e−11; w4 safe `.4296827911491292`; w3 rowGL `.4296827911491303`/sign `.4296827911491299`; w5 `.429682791149131`; all evaluator rounding.

## w2 exhaustive + exact 9! order DP — no lower

- w2 structural counts: single_entry162 tried/162rank3/47hitting; col_shear432/432/184; col_replace_2combo_pm1 1008/1008/22; col_replace_unit27/27/3; col_scale45/45/9; all512_col_signs512/512/512; order_swap36; order_random100; order_SA100; **evaluated_total1013, D_range[33,43], lower_count0**.
- w2 best_Rphi col_shear D41 K `[[6,4,4,4,2,6,3,6,0],[6,6,1,4,2,5,0,3,4],[0,0,0,0,0,0,1,2,3]]`, reported Rφ`.42968279113892294`,R₂.26145148765148063,R_J.20262957313766905. **My full independent audit:** rank3,piv `[0,1,6]`, brute ALL342bad0,MITM D41,hist sum41 identical baseline; Rφ`.429682791149131` same printed baseline,R₂`.26145148765148196`,R_J`.20262957313767305`,Rfull−`.047144442520557606`,Z/Ea/target/Cfull identical → **exact code/gauge-equivalent tie, NOT strict lower**; propagation False.
- **Exact order DP all9! (0.06s):** identity min_sumEphi dp2.1381427194149234,Rφ`.42968279113892316`,R₂.26145148765148085,R_J.20262957313766927 → identity global Rφ optimum. min_sumEneg/min_sumEJ order `[0,3,1,5,2,4,6,7,8]` Rφ`.5105623785027917`,R₂.09251592367447481,R_J.061481852246131785 worse Rφ.
- **w2 best_R₂/R_J order_swap36** perm `[0,1,5,3,4,2,6,7,8]`, reported Rφ`.4917514845191209`,R₂.11362032469354011,R_J.07918552876442697. **My full audit:** rank3,piv `[0,1,6]`, brute ALL342bad0,MITM D41,hist same; **Rφ`.49175148452340456` WORSE baseline by +.0620686933743; R₂`.11362032469354078` LOWER/better by −.1478311629579; R_J`.07918552876442986` lower/better by −.1234440443732; Rfull same** → secondary R₂/R_J order tradeoff at much worse Rφ, **NOT record**.

## Completed/partial searches

- **w1 structural SA both states complete:** main proposals14040,rank_reject8405,rank3=5635,hit_reject0,hit_pass5635,D_rebuilds5635,stats5635; b proposals14040,rank_reject8350,rank3=5690,hitpass5690,Dbuilds5690,stats5690; best both **Rφ`.4296827911491288`,R₂.26145148765147996,R_J.20262957313767238,D41,rank3**; archive baseline; complete True; order shards0–3 present; no lower.
- **w4 independent deep search complete:** wall23.478s; evalcounts order48,gauge12,single_edits47,sa3639; sa_attempts10000,sa_accepted3639; best baseline `.4296827911491292`,D41,rank3; `genuine_below_baseline False`,delta−1.78e−15,Rφ≤0 False; archive baseline K prov sa_14/sa_25; full MITM4+5 D rebuild/stats,hitting342 on baseline+best,no D-slicing.
- **w3 gauge/probes:** rowGL8/sign4 valid D41 best `.4296827911491303/.4296827911491299` ties; perm_swaps36 best baseline/minR₂.11362032469354078; perm_random50 best`.44280265550934583`; nonzero scaling10 invalid; replace1 valid10 best Rφ`.4296827911491303` tie,D33–43; replace2 valid1 best Rφ`.6478982142949581`,R₂.4550766879060577,D49; replace3 valid1 best`.5795790974450425`,D43; shears valid53 best Rφ`.4296827911491299` tie,D33–43; lower_Rphi0.
- **w5 early:** `passFalse,audit_completeFalse,core_checks_passTrue`, baseline MITM4/5 D41,hit342bad0,Rφ`.429682791149131`,R₂.26145148765148174,R_J.20262957313767127; no candidates present then → superseded.
- **PodE:** no outputs at poll05:26:09; **roots S/E absent.** Finite/partial overall → evidence only, **not negative proof; final state needed.**

## Audit and propagation

- Current target n9 canonical D41 rank3,piv `[0,1,6]`,hit342bad0; full MITM/brute baseline+orders all D41/hist41/hitbad0; no D-slicing/shrunken transport/Phase78 fake shears; Python ints no int64 overflow. Gauge rowGL/sign D41 exact ties not new; w2 bestRφ same D/hist/metrics exact tie not record; w2 bestR₂/R_J order secondary lower R₂/R_J at worse Rφ not record; w3 replace1/shears ties,D33–43; replace2/3 valid higher Rφ `.6479/.5796`,D49/43 worse; invalid scalings/replacements rejected.
- **Propagation: none.** No new n9 lower. **n30 current record n15² exact additive Decimal160** `1.374969912101972638782747962297746921391588197063639487425773986052489468869285469220524117391033280` unchanged. Candidate n21 D7721⊕n9 baseline ≈1.3765806013 > current n30; would need new n9 < n30−n21≈`.4280721019338534303` exact to beat n30 — not triggered. n9²/n9³ thresholds not triggered; n18 already better n9². No n30/n9-based new record.
- Other records unchanged/positive: n9 D41,n12 D153,n15 D563,n18 D2069,n21 D7721,n24 D23163,n27 identity,n33,n36,n39,n42,n45,n48.
- Finite searches → no global/all-n proof; no Rφ≤0/no negative R₂/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains; corridor unchanged; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me (worker own pycache/dylib in scopes noted).

## Records

**n9 CURRENT canonical D41 converged Decimal Rφ`.429682791149131…`,float`.429682791149131`,R₂.2614514876514813 positive,R_J.20262957313767127,Rfull−.047144442520557384,H−L.8821039061113567,rank3,piv[0,1,6],hit342bad0 — unchanged.** n30 current exact additive Decimal160 `1.37496991210197263878…` unchanged. Other records unchanged: n21 D7721; n12 D153; n15 D563; n18 D2069; n24 D23163; n27 identity; n33 `1.5059860904577462` D1181313; n36 `1.6343827662191206` D4346923; n39 `1.7670465138281628` D15974749; n42 `1.8937956203362614` D59613841; n45 `2.0462862832899127` D178841523; n48best `2.1906430246776196` D655752251; all positive. **Count 6. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p87_n9.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase87_n9_audit.json`,
`outputs/verify_p87_n9_output.txt`, `outputs/prior_art_phase87.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.
