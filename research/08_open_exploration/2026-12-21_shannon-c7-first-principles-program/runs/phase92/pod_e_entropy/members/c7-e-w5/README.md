# c7-e-w5 Phase-92 independent PTC audit — **PASS**
**Date:** 2026-12-22T11:50:22Z. **Role:** p92-w5. **Pod:** pod_e_entropy. **Timeline:** tree-6be26c8968d658d3.
**Scope:** independent audit of the n21 D7721 baseline, final poll of w1/w2/w3/pod-e outputs for any lower coordinate order or new best, direct full Decimal trie validation of proposed optimal orders, and conditional baseline propagation audit for n30/n48/n51/n57/n60 and periodic families.
**Write scope:** `runs/phase92/pod_e_entropy/members/c7-e-w5/` only.

## Bottom line
| Item | Independent verdict |
|---|---|
| n21 D7721 baseline | **PASS** — 37/37 checks, 0 failed |
| rank / pivots | rank **7**, canonical RREF, pivots `[0,1,2,3,4,7,11]` |
| D | **7721** rows; MITM splits (10,11),(11,10),(9,12),(8,13) and independent nullspace enumeration over 3^14 free assignments all equal; digest `a2c86ba19b091cc5850fce7c3ebefb3672e0c75a17382a9ea8b7b39d3e007ec2`; weight histogram matches pinned |
| hitting | **bad 0 / 823,542** nonzero words by two independent exhaustive enumerations (vectorized base-7 digits + pure-Python odometer); hit histogram has exactly the one zero word |
| R_phi Decimal | **0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413872233624681668580279713890326101415577535024057332558829855180** |
| R2 / R_J / R_full | R2 **0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819884783450405069394177049120890652401046710926172941021194778769** (>0); RJ **0.416168867291879278620972680096835698626746701114705983525012360705059974089204410358131860141841512615980933332068772762121229753973194409184893929176460367177**; Rfull **-0.468175319138667950983238585948378381875066166451790205555354244104377980715856634858976709813070256143701370993905393948357038908944087792451686781934363830112** |
| exact Decimal reference | w3 Decimal220=Decimal320: `0.9468978101681192084840799038566473868923996867782800273216202237524624055208973637589038675024138722336246816685802797138903261014155775350240573325588298551749340205268979920597331265583454810750337244290581347309973415492167947090215140592988244064227306644443594907829245346584808027501463186110765760933562148686625`; our Decimal160 agrees to 155 fractional digits, independent Decimal120 dict evaluator to 115 digits; HminusL=lnZ and Rfull=-ln(Cfull)-target hold to <1e-150 |
| brief 149-digit Decimal | **documentation anomaly, not a baseline failure**: agrees with exact through fractional digit 145; brief tail `2584` is wrong (true continuation `325588298551...`); abs diff ~6.7188e-147. Flagged in `brief_decimal_tail_discrepancy`; corrected check passes |
| peer poll `final2` | 29 peer files; 201 raw order occurrences -> **180 distinct orders**; 2 raw matrices -> **1 distinct RREF** (baseline only, no new code) |
| order classification | 169 near-band orders; 8 directly Decimal120 evaluated in the poll: **8 exact ties, 0 strictly lower**; **0 lower matrices**; any_new_best **False** |
| key-order audit | 18 explicitly proposed / sample orders (w2 DP optimum, 4 canonical tight orders, w1 SA/heuristic/identity/alt orders, w3 sample orders): **9 exact ties, 9 higher, 0 lower** |
| w2 exact DP | full 2^21 Boolean-lattice DP opt = identity within −8.88e−16; optimal permutation count **311,351,040**; 165 canonical tight orders; min non-tight edge slack **8.0000059920593003e−05**; all 67 tight edges Decimal100 vs double ≤4.44e−14; all 165 path sums equal identity Ephi within 8.94e−97; our independent Decimal120 confirms opt order and 4 canonical orders exact ties |
| propagation | **not triggered** (Delta = 0, is_strictly_lower False); baseline propagation audit **50/50 PASS**; n21/n24/n30/n33/n36/n39/n42/n45/n48/n51/n54/n57/n60/n63 and periodic families unchanged |
| corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no global/all-n proof; no R_phi<=0 or negative R2/RJ; EOH out of scope |

## Baseline details
- Rows: `[[1, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 5, 0, 1, 0, 4, 3, 2], [0, 1, 0, 0, 0, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 3, 0, 2, 0], [0, 0, 1, 0, 0, 0, 0, 0, 2, 0, 5, 0, 0, 4, 0, 1, 0, 0, 0, 0, 5], [0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 3, 0, 0, 2, 0, 0, 0], [0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 0, 0, 4, 0, 0, 5, 6, 1, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 1, 4, 0, 0, 0, 0, 1, 0, 2, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 5, 3, 0, 0, 0]]`
- D weight histogram: `{"0":1,"3":2,"4":6,"5":12,"6":20,"7":44,"8":64,"9":140,"10":258,"11":372,"12":546,"13":698,"14":958,"15":1374,"16":1472,"17":1058,"18":510,"19":156,"20":28,"21":2}`
- float64 trie R_phi `0.9468978101681422` (float accumulations differ from Decimal at ~1e-13; exact judgements use Decimal); pure-Python recursive trie agrees to 1.1e-13; float R_phi matches brief float within 1e-12.
- Decimal80/120/160 convergence: all nine metrics agree within 1e-72/1e-112/1e-152 respectively.
- Peer w1 D7721 is stored in mod-7 digits `{0,1,6}`; after normalising `6 -> -1` it is set-equal to the audited D and to w2's `{-1,0,1}` D.

## Key proposed / sample orders directly validated by exact Decimal120 trie
  * `w2_dp_opt_order`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603688785831110018433733269479...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 18, 10, 11, 14, 16, 17, 19, 20])
  * `w2_tight_canonical_0`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 10, 20, 11, 14, 16, 17, 18, 19])
  * `w2_tight_canonical_1`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 10, 20, 14, 11, 16, 17, 18, 19])
  * `w2_tight_canonical_2`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 10, 20, 16, 11, 14, 17, 18, 19])
  * `w2_tight_canonical_3`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 13, 15, 10, 20, 17, 11, 14, 16, 18, 19])
  * `w1_03_log_ORDER`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 20, 11, 18, 8, 19, 9, 16, 12, 17, 10, 13, 15, 14])
  * `w1_06_identity`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20])
  * `w1_06_brief_alt_piv_0123479_tail`: higher (R_phi - baseline = 0.11230251408667661453087115529155255073...; R2 = 0.631734898115800821282144345788...; order [0, 1, 2, 3, 4, 7, 9, 5, 6, 8, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[1]_order`: higher (R_phi - baseline = 0.63981714202841483067716749125775512438...; R2 = 1.094852943927701824193596145140...; order [20, 19, 18, 17, 16, 15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[2]_order`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 12, 19, 20, 14, 15, 16, 17, 18])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[3]_order`: exact_tie_baseline (R_phi - baseline = 0.00000000000000000000000000000000000000...; R2 = 0.603579007196691502605955030338...; order [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 11, 13, 14, 15, 16, 17, 18, 19, 20])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[4]_order`: higher (R_phi - baseline = 0.48029704044020492103719713552351141791...; R2 = 0.912498007697415429008078665935...; order [7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 0, 1, 2, 3, 4, 5, 6])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[5]_order`: higher (R_phi - baseline = 0.65893963641547641744499262935357805349...; R2 = 1.135656916932077664346917111481...; order [20, 19, 7, 1, 14, 17, 0, 15, 18, 8, 2, 5, 6, 10, 13, 12, 3, 4, 11, 9, 16])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[6]_order`: higher (R_phi - baseline = 0.53028903090664559917760467142933712209...; R2 = 0.975557898104794046941019285050...; order [9, 3, 7, 8, 5, 4, 6, 12, 18, 13, 11, 17, 14, 15, 16, 10, 20, 19, 2, 1, 0])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[7]_order`: higher (R_phi - baseline = 0.27051453793006799567638522093606303615...; R2 = 0.612574990021727996699674240484...; order [3, 8, 0, 20, 9, 14, 19, 12, 1, 5, 2, 15, 17, 11, 18, 13, 6, 16, 7, 10, 4])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[8]_order`: higher (R_phi - baseline = 0.50083744024748074663423745743646932345...; R2 = 0.962181968631689152632970778332...; order [15, 17, 8, 0, 20, 11, 19, 6, 13, 16, 1, 3, 9, 14, 12, 18, 7, 2, 4, 10, 5])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[9]_order`: higher (R_phi - baseline = 0.58312893333920231654342409962239855148...; R2 = 1.009827103945237151345690358211...; order [15, 17, 10, 13, 18, 19, 3, 7, 4, 1, 2, 14, 0, 12, 6, 16, 8, 20, 11, 5, 9])
  * `w3_03_decomposition_and_small_exact_.n21_sample_orders[10]_order`: higher (R_phi - baseline = 0.61741587810672973442876305125997756131...; R2 = 1.009304806055079422978702697699...; order [10, 12, 18, 4, 2, 9, 5, 8, 0, 3, 15, 17, 6, 1, 16, 11, 19, 7, 13, 14, 20])

Notes: w2's `opt_order` ties R_phi exactly but has R2 `0.603688785831110018...` and RJ `0.41626479196942689...`, slightly worse than identity's R2 `0.603579007196691502...`/RJ `0.41616886729187927...` (R_phi tie only; identity remains the R2/RJ-best among checked orders). Most w2 canonical tight orders and w1's SA order tie R2/RJ exactly with identity. The 4 w2 canonical orders checked are the first entries of `tight_path_orders_canonical` in w2's `02_tight_highprec.json`; w2 reports all 165 canonical orders tie and we verified a subset directly.

## Propagation baseline (not triggered; Delta=0)
Factor audits: n3 (`line_123` R_phi 0.15249066...), n6, n9 KORDER D47 (.4189652872167109784...), n12 D153 (.55908828028961520566...), n15 D563 (.68748495605098631939...), n18 D2069 (.82014870366002816585...), n21 D7721 (.94689781016811920848...): all rank/pivots/hitting bad0/D by MITM splits/validity/Decimal120 PASS. Reconstructed every known additive record from these factors (max abs diff <1e-100):
- n30 = n21(+)n9: `1.365863097384830186889053855643199396950355641365399121943467260697275656566138757488422191...`
- n48 = n21(+)n27(=n21+n18+n9): `2.186011801044858352746821745216580275096763376144946169389915870227455997213561652787947586...`
- n51 = n21^2(+)n9: `2.312760907552949395373133759499846783842755328143679149265087484449738062087036121247326058...`
- n57 = n21^2(+)n15: `2.581280576387224736359533788862168234480593472088379798356127440531169545476437462128069793...`
- n60 = n21^2(+)n18: `2.713944323996266582825927697286675651931207108336107102089689057035105151689217622817333130...`
- Also reproduced and unchanged: n24=n21+n3, n33=n21+n12, n36=n21+n15, n39=n21+n18, n42=2*n21, n45=2*n21+n3, n54=2*n21+n12, n63=3*n21. Conditional: if a lower n21 order by Delta existed, every record with k n21 factors would lower by k*Delta; n21^k(+)base periodic families lower by k*Delta. Full table in `outputs/ptc_phase92_propagation_audit.json` (`periodic_families` and `affected_records_new_values`). No new record is claimed; Delta=0.

## Peer-output audit flags (important)
- PHASE92_BRIEF pinned 149-digit Decimal R_phi is correct only through decimal digit 145; its last 4 digits '2584' are wrong (true continuation 325588...). Our Decimal160 / independent Decimal120 dict evaluator / w3 Decimal220=320 agree with each other; baseline itself is unaffected.
- w1 06_decimal_eval.json first version had Ephi=0/Rphi=-target corruption; it was rewritten at 06:44 and 06:49 and now agrees with exact Decimal ties. Do not use the earlier file.
- w1 04_cost_dp.cpp current phi_val returns ln2 (0.693147...) at C<=1/3 instead of ln3; at C=1/3 with 3 equal children this is wrong. The (1/3,1/2) branch in the current file is the correct m=3,k=2 formula (w3's alert described an earlier/one-branch variant); w1 04_cost_dp produced only 'tables built' and no DP result by final poll. w1 fast_eval.hpp and the rewritten 05_validate_prefix.py agree with full phi to 7.8e-16/2.2e-16.
- w1 05_validate_prefix earlier R_J accumulation was wrong (EC summed over levels then one -log); fixed in 06:49 rerun. w1 06 Rphi strings only carry ~120 digits and their last few digits differ from the exact value due to local precision; our direct Decimal confirms the key orders exactly.
- w3 alert/03 decomposition: prefix-set cost decomposition validated on n21 11 orders (max abs diff 2.53e-13 float), n6 all 720 orders exhaustive DP match, n12 exact DP reproduces .5590882802896152 and 25920 optimum orders; w3 small-n9 DP check used old n9 D41 R_phi .42702612995651856, not current n9 KORDER D47 .4189652872167109784 (no effect on n21 order audit).
- w2 exact full 2^21 Boolean-lattice DP (same edge oracle as closure-lattice DP) reports opt_total=identity_total within -8.88e-16, opt R_phi=0.94689781016813335, optimal permutation count 311,351,040, 165 canonical tight orders, min non-tight edge slack 8.0000059920593003e-5; w2 Decimal100: all 67 tight edges vs double maxdiff 4.44e-14, all 165 tight path sums equal identity Ephi within 8.94e-97. Our independent Decimal120 confirms w2 opt and 4 canonical tight orders exact ties. w2 is the basis for 'baseline optimal over all 21! orders'; w5 did not re-run the 2^21 DP itself.

## Limits / honest caveats
- w5's role is PTC audit, not a re-implementation of the full 2^21 DP: the claim that the identity order is the global R_phi optimum over all 21! coordinate orders rests on w2's exact subset DP (plus w2's tight-path Decimal checks, min non-tight slack 8e-5, w3's prefix-decomposition validation and our independent direct Decimal validation of proposed optimal orders). No strictly lower order or new code candidate exists in the audited/polled outputs.
- Candidate poll is a finite snapshot (29 files at final2; later w1/w2/w3 final docs were inspected manually; w1 04_cost_dp produced no final DP result by finalization). Search randomness/DP implementation cannot be certified exhaustively by w5 in the available time.
- The brief's 149-digit Decimal R_phi token is not exact beyond digit 145; use the Decimal320 value above. The last digits of w1's 120-digit Decimal output are likewise limited by its local precision; our direct Decimal120 is the authoritative audit value.
- No all-n proof, no unconditional Theta claim, no R_phi<=0 / negative R2; corridor unchanged; EOH out of scope.

## Artifacts
- `scripts/audit_lib.py`, `scripts/independent_check.py`, `scripts/p92_lib.py` — independent audit math/trie library, fast Decimal evaluator, pinned constants.
- `scripts/01_audit_baseline.py` — baseline full audit (37/37 PASS) -> `outputs/ptc_phase92_baseline_audit.json`, `outputs/01_audit_baseline.log`.
- `scripts/02_poll_candidates.py` — peer-output poller -> `outputs/ptc_phase92_candidates_audit.json`, `outputs/ptc_phase92_candidate_inventory.json`, `outputs/ptc_phase92_poll_final2.json`.
- `scripts/02b_audit_key_orders.py` — direct Decimal audit of explicit optimal/sample orders -> `outputs/ptc_phase92_key_orders_audit.json`, `outputs/02b_key_orders.log`.
- `scripts/03_propagate.py` — baseline propagation audit (50/50 PASS) -> `outputs/ptc_phase92_propagation_audit.json`, `outputs/ptc_phase92_propagation_audit_baseline.json`, `outputs/03_propagate.log`.
- `scripts/04_final_report.py` — this report/submission assembler -> `outputs/ptc_phase92_report.json`, `outputs/ptc_phase92_report.txt`.
- `outputs/ptc_phase92_order_decimal_cache.json` — cached direct Decimal120 values for all evaluated orders.
