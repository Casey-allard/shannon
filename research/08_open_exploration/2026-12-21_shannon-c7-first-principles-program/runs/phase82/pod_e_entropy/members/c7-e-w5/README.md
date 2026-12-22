# c7-pod-e/p82-w5 — independent PTC audit, Phase 82 (FINAL)

**Scope (write):** only `runs/phase82/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** FINAL — baseline n24 D23163 **PASS**; **149** unique polled non-baseline RREFs audited across the phase (current final poll: 145 non-baseline, 0 unaudited): **23 exact Rφ-equivalent ties** (full exact Decimal100), **126 clearly worse** (structural), **0 strictly better, 0 structural FAIL, 0 Rφ≤0, 0 R2≤0**.

## 1. Current n24 D23163 baseline — independently verified PASS

Canonical RREF K pinned verbatim in `PHASE82_BRIEF.md` = blockdiag(K21 D7721, line(1,2,3)).
Fresh implementation `scripts/ptc82.py` (own RREF / hitting / MITM / nullspace / float trie / Decimal trie; no w1/w2/w3 search code, no import of earlier audit libs).

| check | result |
|---|---|
| shape / RREF / rank / pivots | 8×24, K is canonical RREF, rank **8**, pivots `[0,1,2,3,4,7,11,21]` |
| hitting | exhaustive over all 7^8 = 5,764,801 coefficient words: **bad 0 / 5,764,800** nonzero words (bad_including_zero = 1, only the zero word) |
| D = ker(K) ∩ {-1,0,1}^24 | **D = 23163** |
| D methods | MITM at left splits 10, 11, 12, 13: all 23163, lex-equal; independent nullspace enumeration over all 3^16 = 43,046,721 free assignments: 23163, lex-equal, same weight histogram; D validity (box, syndrome-zero mod 7, unique rows) all true |
| D digest (lex) | `c45ec848b896fd6d4f9bc7adf6fddccf96d6abd687206725a41d20e7b917f779` |
| weight histogram | 0:1, 3:4, 4:6, 5:12, 6:24, 7:56, 8:88, 9:180, 10:346, 11:500, 12:826, 13:1214, 14:1702, 15:2466, 16:2868, 17:2974, 18:3258, 19:3100, 20:2144, 21:1022, 22:312, 23:56, 24:4 |
| float64 trie | Rφ = 1.099388473121829, R2 = 0.684830218285434, RJ = 0.4974200783806637, Rfull = −0.38692410804994104, Ea = 8.259498469962198, target = 4.863709791306546, Z = 10.509473441956604, Cfull = 0.011369900944571798, HminusL = 2.3522770829636874 — **identical to the Phase-79 w5 direct-float reference on all 9 fields** |
| brief float claims | all agree within 1e-9 (max abs diff = 1.314e-13; float64 rendering noise) |
| Decimal100 trie | fresh direct trie at prec=100 (4.8 s) matches the Phase-79 w5 additive Decimal100 reference on all 10 fields with max abs diff < 1e-96 (`R_phi` diff 1.06e-97) |
| additive cross-check | n21 D7721 + line123: direct n24 − additive Rφ = 1.62e-98, R2 = −9.98e-98; n21 Decimal100 equals the Phase-80-pinned exact strings to 1e-100 |
| positivity | Rφ > 0, R2 > 0 |

Exact Decimal100 values (own direct trie; `outputs/ptc_phase82_baseline_D23163_audit.json`):

- `R_phi = 1.099388473121769532518200084849370548792646180572593513255490834367367935351989651947632661998346455`
- `R2    = 0.684830218285344484845066621904150198966314184982893120671769752847103538454877895440092076128002126`
- `R_J   = 0.497420078380532260860084271662225716224906798609981935807211161129565866137701669960819310027024297`
- `R_full= -0.386924108050014968744126994382988364276906068956514253273155443679872088667359375256289259927887872`
- `HminusL = 2.352277082963617528530513754971127902667771756353232859059556110232673385120847778780148148260413734`
- `Ea    = 8.259498469962313714395421730120190086111711361004953486936785872334444361523559553421703756497882436`
- `target= 4.863709791306614885369039633439225096455870231496159929173052897537672214556708324979385268543170809`
- `Z     = 10.50947344195660018305304136868768907535843460067737604376126445834388923447579327556260522840542902`
- `C_full= 0.01136990094457184921804449765859355789907724030682623597449131414990657431826913075721065068602904807`
- `H     = 7.215986874270232413899553388410352999123641987849392788232609007770345599677556103759533416803584543`

Brief-pinned **additive** Decimal100 Rφ string ends `...9983465607`; the direct 100-digit trie ends `...998346455` (common prefix **98/102 chars**, abs diff **1.057e-97**). Both agree to 97 decimals (brief is the additive sum of factor Decimals; direct trie evaluates n24 at prec=100). w2's direct Decimal120 audit agrees with ours. **Verdict: PASS.**

## 2. Peer poll and candidate audit (w1/w2/w3 + whole phase82; final poll 04:13–04:14)

`scripts/02_poll_peers.py` scanned **146 JSON/JSONL files** under `runs/phase82/**` (excluding own dir) → **146 distinct RREF matrices** (145 non-baseline; baseline RREF listed once). Matrix detection covers K/K_rows/K_best/K_rref/rows/etc. and bare numeric matrices; order/permutation arrays excluded; dedup by RREF sha16. Earlier state files were overwritten by workers during the phase, so the cumulative audit pool is **149 unique non-baseline RREFs**; all 145 non-baseline matrices in the final poll are covered (unaudited = 0).

`scripts/03_audit_candidates.py` audited the full cumulative pool:

- **23 exact Rφ-equivalent ties** — FULL audits: rank 8, canonical RREF, exhaustive hitting **bad 0 / 5,764,800**, D = 23163 via MITM (splits 11,12,13 lex-equal) + nullspace enum equal + valid, Decimal100 trie, R2, positivity. Max |ΔRφ| vs baseline = **2e-99** (Decimal100 precision boundary noise; tie tolerance 1e-30). All have D = 23163, rank 8, bad 0; R2 essentially identical (|ΔR2| ≤ 4e-99).
  - 8 near-band from **pod_s w1 gauge_sa / w4 independent_gauge**: reported fast-float Rφ ≈ 1.0993884731213397–1.0993884731213415 is **below** baseline float 1.0993884731217695 by ~4e-13 — float-evaluator rounding, NOT an improvement. Exact Decimal100 Rφ = baseline. They are **sign/order gauge variants** (column-sign flips preserve child-mass multisets; pivots `[..,16]`/`[..,17]` move deterministic/line coordinates after the uniquely-identifying prefix 12, which preserves every prefix collision probability C_i exactly). **Exact tie.**
  - 3 from **pod_v w1/w4**: 2 sign-gauge variants exact Rφ tie; `1e269b5f34b2733e` (pivots `[0,1,2,3,4,7,9,21]`) has **exact Rφ tie** but **R2 lower by 0.000356448986880877212530939294857304011668149511734366916268034629668074847190781085394236214560026** (R2 = 0.6844737692984636… still > 0; known Phase-78/80 R2-only order tie, not an Rφ best).
  - 12 from **pod_e w1** `outputs/candidates/w1_top_00..11.json` (their reported Rφ 1.0993884731214152–1.0993884731214179 equals their fast-float baseline): exhaustive feasible single-column replacements that leave the exact Decimal100 Rφ equal to baseline (Δ≤2e-99), D=23163, rank8, bad0/5764800. Exact ties; w1's own `validate_w1_top_00_tie.json` agrees.
- **126 clearly worse candidates** — structural fast audits: rank 8, bad 0 / 5,764,800, D exact via MITM (splits 11,12 lex-equal), D validity true, reported D values all agree, weight histogram; float64 Rφ **min 1.1065702566605333**, max 1.8029, all above baseline by ≥ 0.00718; D values 21045…35769. All structural PASS. (Includes late w1_top_12+, pod_e w2 state/top candidates, pod_s w1/w2/w4 worse archives.)
- **Counts (cumulative):** strictly better Rφ = **0**; numerically equivalent Rφ = **23**; worse Rφ = **126**; structural FAIL = **0**; Rφ ≤ 0 = **0**; R2 ≤ 0 = **0**.

**Precision-noise adjudication.** Float64 renderings of exactly equivalent codes differ from baseline by up to ~4e-13 (pod_s/w4 "1.0993884731213397", pod_e w1 fast "1.0993884731214152", w2 cpp "1.0993884731211852"); the brief's float range `1.0993884731214152–.121775` is a rendering window, not distinct values. Exact Decimal100 adjudication at tie tolerance 1e-30 shows all 23 near-band candidates are exact baseline ties. **No candidate is strictly below exact baseline Rφ = 1.0993884731217695325…**

**Peer self-reports agree:** w1 submission: `new_record=false`, `strict_improvement_below_1.0993884731217695=false`, `record_holds`; wave1 enum 3,982 exact evals / 6 workers / ~256 s, below_baseline=0; wave2 terminated early on FINALIZE. w2 `final_summary.json`: `genuine_new_record=false`, `n_candidates_below_baseline_cpp_1e-9=0`, 27 distinct candidates, best = baseline state. w3 `submission.json`: `baseline_verified=true`, `new_record=false`. Pod_v baseline/candidate checks also PASS (their independent files match our findings).

## 3. Scripts (own implementation; no w1/w2/w3 search code)

- `scripts/ptc82.py` — fresh F7 RREF/hitting/MITM/nullspace/trie/Decimal library.
- `scripts/p82_lib.py` — brief-pinned n24 baseline K/claims, factor K21/line for additive cross-check, Phase-79 reference values.
- `scripts/01_audit_baseline_n24.py` — baseline full audit.
- `scripts/02_poll_peers.py` — poll/deduplicate peer candidate matrices (JSON+JSONL).
- `scripts/03_audit_candidates.py` — candidate audit (`--nearch`, `--non-near`, `--shas`, `--full`, `--shard`); near-band/full gets Decimal100 + nullspace, others structural fast.
- `scripts/04_build_submission.py` — build `submission.json`.
- `scripts/05_final_report.py` — compile `outputs/ptc_phase82_report.json/.txt`.
- `scripts/06_merge_shards.py` — merge shard audits into canonical `outputs/ptc_phase82_candidate_audits.json`.

## 4. Outputs

- `outputs/ptc_phase82_baseline_D23163_audit.json`, `outputs/01_baseline_audit.log`
- `outputs/ptc_phase82_peer_candidates.json`, timestamped `outputs/02_peer_poll_*.log` / `outputs/ptc_phase82_peer_poll_*.json`
- `outputs/ptc_phase82_candidate_audits.json` (149 audits), timestamped `outputs/03_candidate_audit_*.log`, `outputs/03_late_near_*.log`, `outputs/03_late_far_*.log`, `outputs/03_final_new_*.log`, shard JSONs `outputs/ptc_phase82_shard_*.json`
- `outputs/ptc_phase82_report.json`, `outputs/ptc_phase82_report.txt`, `outputs/05_final_report.log`
- `outputs/04_build_submission.log`, `submission.json`

## 5. Verdict and caveats

**Verdict:** Baseline n24 D23163 **PASS** (rank8, bad0/5,764,800, D=23163, exact Decimal100 Rφ/R2). **No genuine new best below D23163 in audited peer outputs; no Rφ≤0; no R2≤0; no structural FAIL.** All 23 near-band "lower-float" candidates are exact Decimal100 ties (gauge/order variants and w1's exhaustive single-column replacements); 126 others are clearly worse. One alternate-order candidate has an R2-only improvement at exact Rφ tie (not an Rφ record).

**Caveats:** finite-n audit (n=24 only); stochastic/local searches are not global proofs; no all-n proof; certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged; EOH out of scope.
