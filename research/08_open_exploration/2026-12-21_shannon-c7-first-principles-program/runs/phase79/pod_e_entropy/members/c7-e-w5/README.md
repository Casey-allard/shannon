# c7-pod-e/p79-w5 — independent PTC audit, Phase 79 (FINAL, PASS)

**Scope (write):** only `runs/phase79/pod_e_entropy/members/c7-e-w5/`.
**Tree:** `tree-6be26c8968d658d3` · **Parent:** c7-pod-e · **Verdict:** **PASS** (factors PASS; products PASS; peer w1/w2/w3 product claims PASS).
**Task:** independent PTC audit of additive products n24, n27, n33, n36, n39, n42 from current n21 D7721 and the six factor baselines; verify rank / hitting / D / MITM / DP / additivity / exact metrics / record claims.

## 1. Bottom line

| Item | Independent verdict |
|---|---|
| Six factor baselines (`n21_D7721`, `n18_D2069`, `n15_D563`, `n12_D153`, `n6_K6`, `line_123`) | **PASS** — all 6: K is canonical RREF, rank/pivots/D/hitting match; D verified by MITM (multiple splits), nullspace enumeration, dense F7^r DP, direct 3^n (n<=15), recursive evaluator; all float and Decimal claims agree; provenance rows equal Phase-77 records |
| Six products `n24, n27, n33, n36, n39, n42` | **PASS** — RREF blockdiag; rank/pivots additive; hitting all nonzero; D exact Cartesian product sets; additivity exact at Decimal100; direct float64 trie agrees within float rounding; records confirmed |
| Record claims | **PASS** — **n27, n33, n36, n39, n42 are NEW R_phi additive-lattice records**; n24 re-verifies the current record (no change) |
| Peer w1/w2/w3 product predictions | **PASS** — all reported decimal R_phi values match this audit's independent Decimal100 values (<= 1e-77); improvement labels agree |
| Any R_phi <= 0 / R2 <= 0 | **No** — all R_phi > 0 and R2 > 0; R_phi far above n9 .429682791149 |
| Global conclusion | None claimed: finite-n additive products only; corridor unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`; no all-n proof, no unconditional Theta; EOH out of scope |

The raw product script deliberately used a strict 5e-12 float64 comparison tolerance and flagged n33/n36/n39 on float64-only flags. Exact Decimal100 additivity (and direct Decimal70 for n24/n27) passes, and all structural checks pass. `04_finalize.py` reclassifies only float64 comparison flags at 1e-9 (direct float64 trie rounding grows to ~1.4e-10 at n39) and records both raw and final verdicts (`outputs/ptc_phase79_final_report.json`, `float_tolerance_adjudication`). No exact or structural check changed.

## 2. Factors — PASS (provenance + structure)

Factor K rows were checked read-only against Phase-77 records: n21 K equals `runs/phase77/pod_e_entropy/PHASE77_RESULTS.json` `new_best.K`; n18/n15/n12/n6/line equal `K15/K12/BASELINE_ROWS/K6MIN/K_LINE` in Phase-77 w1 `search_util.py` (AST-parsed). All `K_is_RREF=True`.

| factor | n | rank, pivots | D | hitting bad/nonzero | MITM splits | nullspace enum | F7^r DP | direct 3^n | R_phi (Decimal100) |
|---|---:|---|---:|---|---|---|---|---|---|
| n21_D7721 | 21 | 7, `[0,1,2,3,4,7,11]` | 7721 | 0 / 823,542 | 10,11,9,12 all equal | 7721 equal | 7721, hist equal | n/a | `0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943` |
| n18_D2069 | 18 | 6, `[0,1,2,3,5,9]` | 2069 | 0 / 117,648 | 9,8,10 | 2069 | 2069 | n/a | `0.8201487036600281658577678895733808781464077347795470474464486095301803406474228952995…` |
| n15_D563 | 15 | 5, `[0,1,2,5,9]` | 563 | 0 / 16,806 | 7,6,8 | 563 | 563 | 563 equal | `0.6874849560509863193913739811488734606957940985318197437128869930262447344346427346102…` |
| n12_D153 | 12 | 4, `[0,1,2,3]` | 153 | 0 / 2,400 | 6,5,7 | 153 | 153 | 153 equal | `0.5590882802896152056630725901889409042927173821518227454162834114461013681824339571279…` |
| n6_K6 | 6 | 2, `[0,1]` | 11 | 0 / 48 | 3,4,2 | 11 | 11 | 11 equal | `0.2968474043413580240593243258670596325745465224837476893932781854965982012816195143431…` |
| line_123 | 3 | 1, `[0]` | 3 | 0 / 6 | 1,2 | 3 | 3 | 3 equal | `0.1524906629536503240341201809927231619002464937943134859338706106149055298310922881887…` |

Additional factor checks: all D sets satisfy box entries, syndrome 0 mod 7, unique rows; multi-split MITM sets lex-equal; `crosscheck.recursive_eval_levels` agrees with trie to <= 1e-11; `HminusL = ln Z` to < 1e-80; brief float claims agree (max abs diff <= 1e-10; the brief's n15 R2 `.42503544806341464` is reproduced by our trie; our exact value `.425035448063414337…`). n21 Decimal80 R_phi claim agrees to 5.5e-72.

## 3. Products — PASS, exact metrics and record deltas

`K = blockdiag(K21, Kfactor)` is canonical RREF; rank = 7 + rank(factor); pivots = `[0,1,2,3,4,7,11] + [21 + factor pivots]`.

| product | n | rank | pivots | D | R_phi Decimal100 | float64 additivity max diff | old lattice R_phi | old - new | new record? |
|---|---:|---:|---|---:|---|---:|---:|---:|---|
| n24 = n21⊕line | 24 | 8 | `[0,1,2,3,4,7,11,21]` | 23,163 | `1.0993884731217695325182000848493705487926461805725935132554908343673679353519896519476326619983465607` | 1.7e-13 | 1.0993884731214152–.121775 (current) | new-low = +3.54e-13 (inside range; range rounding) | **NO change** — same current product; exact value inside brief range |
| n27 = n21⊕K6 | 27 | 9 | `[0,1,2,3,4,7,11,21,22]` | 84,931 | `1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917352` | 4.7e-13 | 1.2465732363406032 | **-2.828021831126e-03** | **YES** |
| n33 = n21⊕D153 | 33 | 11 | `[0,1,2,3,4,7,11,21,22,23,24]` | 1,181,313 | `1.505986090457734414147152494045588291185117068930102772737903635198563773703331320886882746397196579` | 5.24e-12 | 1.5076336597110167 | **-1.647569253282e-03** | **YES** |
| n36 = n21⊕D563 | 36 | 12 | `[0,1,2,3,4,7,11,21,22,23,26,30]` | 4,346,923 | `1.634382766219105527875453885005520847588193785310099771034507216778707139955540098369165926197930583` | 3.25e-11 | 1.6402974073200598 | **-5.914641100954e-03** | **YES** |
| n39 = n21⊕D2069 | 39 | 13 | `[0,1,2,3,4,7,11,21,22,23,24,26,30]` | 15,974,749 | `1.767046513828147374341847793430028265038807421557827074768068833282642746168320259058429262697525353` | 1.38e-10 | 1.7808284354017636 | **-1.3781921573616e-02** | **YES** |
| n42 = n21⊕n21 | 42 | 14 | `[0,1,2,3,4,7,11,21,22,23,24,25,28,32]` | 59,613,841 | `1.893795620336238416968159807713294773784799373556560054643240447504924811041794727517807735004827886` | n/a (exact sum) | 1.9213594634834674 | **-2.756384314723e-02** | **YES** |

Old lattice records compared: n27 old = n15final D563 ⊕ n12new D153 (1.2465732363406032); n33 old = n18new D2069 ⊕ n15final D563 (1.5076336597110167); n36 old = n18new² (1.6402974073200598); n39 old = old n21 D7633 ⊕ n18new D2069 (1.7808284354017636); n42 old = old n21 D7633² (1.9213594634834674); n24 = phase-77 current D7721⊕line range 1.0993884731214152–.121775. Every product also beats the same factor combined with any prior n21 state (D7633, D7317 natural/ordered, D7015), so the records are not artefacts of an unrefreshed old minimum. n30 (n21+n9) is not claimed and was avoided (w3/root check: worse than current n15²).

### Structural / D verification
- **Hitting all nonzero product:** full brute over all `7^rank - 1` coefficient words for **n24** (5,764,800, bad 0) and **n27** (40,353,606, bad 0). For n33/n36/n39/n42: factor exhaustive hitting + direct-sum theorem (for nonzero `(c1,c2)`, a nonzero factor word hits 3 or 4), plus 200,000 random nonzero coefficient pairs each all hit (bad 0). Nonzero word counts: n33 1,977,326,742; n36 13,841,287,200; n39 96,889,010,406; n42 678,223,072,848.
- **D exact Cartesian:** factor D sets were independently verified by MITM, nullspace enumeration and DP; product `D = D21 × Dfactor` (ker of blockdiag splits) was materialised in full for n24..n39 and streamed in full chunks for n42. Counts equal `D21 * Dfactor` (n24 23,163; n27 84,931; n33 1,181,313; n36 4,346,923; n39 15,974,749; n42 59,613,841 = 7721²). Every row was checked in `{-1,0,1}^n` and syndrome-zero in ker(K) mod 7 (chunked blockwise; equivalent to full blockdiag since K equals blockdiag); uniqueness follows from exact Cartesian product of unique factor sets. SHA-256 digests (construction order, and lex for n24..n39) are in `outputs/ptc_phase79_product_audits.json` / `submission.json`.
- **Additivity / multiplicativity:** exact Decimal100 sums from independently audited factor metrics for R_phi, R2, R_J, R_full, HminusL, H, Ea, target; Z and C_full multiply. HminusL = ln Z to < 1e-90. Direct float64 prefix-trie on the full product D reproduces all additive metrics and exact level-wise concat `[factor1 levels, factor2 levels]` (max level diff <= 2.34e-11; see per-product diffs in section 3 and JSON); swapped-block order agrees to <= 2.23e-11 (n24..n36). Direct Decimal70 trie on n24/n27 agrees with the Decimal100 additive sum to max abs residual 4.51e-69 / 2.96e-68.
- Exact other metrics per product (Decimal100) are in `outputs/ptc_phase79_final_report.json` and `submission.json`: e.g. n27 R2 `0.77553379714625456578…`, R_J `0.56205988674194342122…`, R_full `-0.42000420806012129664…`, Z `14.101930717569079967…`, C_full `0.00649848684621476592…`; n42 R2 `1.20715801439338300521…`, R_J `0.83233773458375855724…`, R_full `-0.93635063827733590196…`.

## 4. Peer poll and audit of w1/w2/w3 product results

Polls: `outputs/ptc_phase79_peer_poll_031811.json`, `..._032337.json` (final). w1/w2/w3 and pod-e root all have README/submission/outputs present at final poll. `04_finalize.py` (`outputs/ptc_phase79_peer_product_audit.json`) audited every reported product R_phi:

- **w1** (`00_summary.json`): all_pass True, 139/139 checks. n24 `R_phi_decimal70` agrees with our independent value to 6.5e-71; n27 `3.9e-70`; n33 `2.3e-70`; n36 `1.4e-70`; n39 `2.5e-70`; n42 `1.9e-70`; float renders agree <= 5e-14. Improvement labels: n24 False, n27/n33/n36/n39/n42 True — agree.
- **w2** (`summary.json`): all factor/product checks pass. 100-digit Decimal R_phi values agree to <= 5.0e-91 (n42 1.4e-97); improvement labels agree.
- **w3** (`03_predictions.json`): all_checks_ok True. 80-digit Decimal R_phi values agree to <= 8.2e-78; improvement labels agree.
- All three independently report the same headline: n24 current product unchanged; n27/n33/n36/n39/n42 new R_phi records with the same hardcoded old-reference deltas (differences in old-reference digits are ~1e-16 float/DP reproduction noise and do not affect any sign or record judgement).

## 5. Scripts and outputs

- `scripts/audit_lib.py`, `scripts/crosscheck.py` — own F7 RREF/hitting/D-MITM/nullspace/DP/trie/Decimal library and separate pure-Python recursive PTC evaluator (copied from my own Phase-78 audit; no w1/w2/w3 code).
- `scripts/p79_lib.py` — brief-pinned factors/products/old records and provenance paths.
- `scripts/01_audit_factors.py` -> `outputs/ptc_phase79_factor_audits.json`, `outputs/01_factor_audit.log` (16.7 s).
- `scripts/02_audit_products.py` -> `outputs/ptc_phase79_product_audits.json`, `outputs/02_product_audit.log` (281 s; raw strict-float run).
- `scripts/03_peer_poll.py` -> `outputs/ptc_phase79_peer_poll_*.json/log`.
- `scripts/04_finalize.py` -> `outputs/ptc_phase79_final_report.json/.txt`, `outputs/ptc_phase79_peer_product_audit.json`, `outputs/04_finalize.log`.
- `scripts/05_build_submission.py` -> `submission.json`, `outputs/05_submission.log`.

## 6. Honest caveats
- Finite-n additive products only (`n <= 42`); no global optimality proof over codes or products, no all-n proof, no unconditional Theta(C7).
- R_phi and R2 remain strictly positive for every code; R_phi is far above n9 `.429682791149`.
- The direct float64 product trie is not used for n42 (59.6M rows not materialised for trie); n42's exact metrics come from exact Decimal100 additivity of n21 with itself. n42 full Cartesian D was fully streamed for count/box/syndrome/SHA-256.
- Float64 prefix-trie rounding at n33..n39 is ~1e-11..1.4e-10; exact Decimal100 values and exact additivity are authoritative. Raw strict-5e-12 float flags and their 1e-9 final reclassification are both recorded.
