# c7-e-w5 — Phase 74 independent PTC audit: **PASS** (current n21 ordered D7317 baseline verified; new n21 D7633 peer best audited at R_phi .9606797317418040396…; no R_phi ≤ 0)

**Member:** `c7-e-w5` (`p74-w5`), Pod E `pod_e_entropy`, Phase 74.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase74/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global-optimality or all-n claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **Current n21 ordered D7317 baseline** | **PASS** — rank **7**, pivots `[0,1,2,3,5,8,12]`, input is canonical RREF; exhaustive hitting over all `7^7` coefficient tuples: bad **0 / 823,542** nonzero words (total 823,543); **D = 7317** by MITM at six splits (`8,9,10,11,12,13`, all lex-equal), by independent nullspace enumeration over all `3^14 = 4,782,969` free assignments, and by independent full-syndrome DP weight histogram over `F_7^7` (all match); D valid (box, syndrome 0, unique). Float64 trie + Decimal70 trie + pure-Python recursive evaluator agree. |
| **Baseline exact R_phi / R2 / R_J / R_full** | **PASS** — Decimal70 `R_phi = 0.967705039632149813510109386390231523125301096277345190896381269081021` (exact brief match); `R2 = 0.611049131682853015043795257962750200898850731194912689903766371445300`; `R_J = 0.448789893720646983246346178048316280979755686768929408052016937124842`; `R_full = −0.419082599290450171642647637737714910408120834064333623340635187083381`; `Ea = 7.405797397545261344315075966436274009470096999522287079609427012762020`; `target = 4.360997153261568976397219163722854422026694630693771160247215474735509`; `Z = 7.832192218161070491736747279212101511871199076299168244956467855477260`; `C_full = 0.01941101570975694059125699130476241348364886244096130951865356444539672`. Float64 renders: `R_phi 0.9677050396321745`, `R2 0.6110491316828597`, `R_J 0.4487898937206154`, `R_full −0.419082599290439`. Brief float ranges and all four brief Decimal70 strings agree exactly. |
| **Baseline order neighborhood** | **PASS** — own independent check of all **761** distinct one-move coordinate orders (adjacent swaps, all transpositions, all contiguous reversals, all single-element insertions): **0** improving moves (none better than baseline by `>1e-12`); best move is float-noise `8.88e-16` (adjacent swap `[11,12]`). Ordered baseline is a strict wide local optimum in R_phi. This corroborates Phase74 w3 guidance (0 improving among its 1,161 unique guidance orders / 6,206 order-search orders; best remains baseline). |
| **Decimal precision check** | **PASS** — brief Decimal70 strings are exact prec-70 renderings; true value converges to Decimal100 `R_phi = 0.967705039632149813510109386390231523125301096277345190896381269080652014368205089661278084964169837` (prec70 vs prec100 diff `3.69e-70`). The Phase73 one-entry variant (row 5 col 11 = 1) has a different D set (same weight histogram) but identical R_phi to 100 digits (`diff = 0`). |
| **Peer candidates / new best audited** | **PASS** — final poll snapshot scanned **81 peer JSON files**, **1,863 distinct RREF matrices** (n=21, rank≤10); baseline-equivalent RREF `426935a4747d2d36` (55 provenance records). **15 distinct below-baseline RREF matrices** were fully audited from scratch (all PASS, DP histogram included): **7** at the new best `R_phi ≈ 0.960679731741804039641112…` (D **7633**, pivots `[0,1,2,3,4,5,13]`, bad 0/823542), **6** at `.960993003397407559632345…` (D 7633, same pivots), **1** at `.964476623868984660201534…` (D 7633, pivots `[0,1,2,3,4,5,12]`, original Pod S/w2 peer D7633 candidate `c3684f429877696f`), and **1** at `.966841196412614138450301…` (D 7719, pivots `[0,1,2,3,4,5,13]`, `7598ec4d3e282095`). |
| **Best audited candidate** | **PASS** — primary witness `6badb91edf54ee9d` (w2 final `best_overall.K` / `struct_improved_D7633`): n21, rank **7**, pivots `[0,1,2,3,4,5,13]`, canonical RREF, hitting bad **0 / 823,542**, **D = 7633** (MITM splits `9,10,11,12` lex-equal + nullspace enum equal + DP histogram match + valid + recursive agree); Decimal70 `R_phi = 0.960679731741804039641112140823818700841429684718438040180020447470052`; `R2 = 0.619839300116530914625225895026310399491834704606592080650891575723037`; `R_J = 0.436234254541010287314636003548777005794297743677654063981290767097744`; `R_full = −0.494143490134384035591327990878578611209298636785359522033832416097700`. Matches w2 decimal80 best `.9606797317418040396411121408238187008414296847184380401800204474696411` to prec70 rounding. Improvement vs ordered baseline `0.007025307890345773868997245566`; R2 **worsens** by `0.008790168433677899581430637064` (Rphi-only record; R_J/R_full also improve because D changed). No `R_phi ≤ 0`. |
| **Any R_phi ≤ 0 or negative R2?** | **No.** All audited candidates have positive R_phi and positive R2; minimum audited R_phi is the `.9606797317418040…` D7633 level. |

## Baseline witness (brief-pinned ordered n21 D7317, canonical RREF)

```
[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
 [0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
 [0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],
 [0,0,0,0,0,0,0,0,1,0,2,6,0,0,0,0,4,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
```

D digest (lex): `1bf1187ba48ef0359a9ae9e6498e89b202efebd872ddecb52052aded4ca53b48`.
D weight histogram: `{0:1, 3:2, 4:6, 5:14, 6:18, 7:44, 8:72, 9:134, 10:254, 11:360, 12:532, 13:718, 14:894, 15:1186, 16:1326, 17:1026, 18:526, 19:172, 20:30, 21:2}`.

Relation to Phase73: `rref(K21_D7317[:, [0,2,3,1,5,4,6..20]])` equals the brief-pinned K except row 5 col 11 (`1` vs `6`). Both are canonical RREF rank 7, same pivots, bad 0/823542, same D size 7317 and same D weight histogram; their D sets differ (digest differs) yet their R_phi agrees to 100 Decimal digits. The brief-pinned K matches the brief Decimal70 strings exactly. Ordered record improves R_phi over the original-order Phase73 D7317 baseline (`.969450504132569365983096215693777508…`) by `0.001745464500419552472986829303545985837988297049068612618296763011341`; R2 worsens by `8.0632599085811965690802897033546e-5` (order trade-off).

## New best witness (w2 best structural-improved D7633, `6badb91edf54ee9d`)

```
[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]
```

Provenance: `c7-e-w2/outputs/03_struct_improved_D7633_candidate.json::K`, `05_struct_improved_validation.json::candidate.K`, `final_summary.json::best_overall.K` / `struct_search.top_records.3.K`; single-entry edit (`single i=3 j=5 d=3`) of the order-improved D7633 candidate; w2's own validation 13/13 PASS and independent crosscheck 8/8 PASS. The six other `.960679731741804039…` variants (`1dfea9fae2f7e373`, `c9e9f9580bf75480`, `3e2198610f293b4e`, `5dacee4e99ac4e52`, `06d45fc79dcb221f`, `9e0719dc18ee836c`) all audit PASS with the same D weight histogram and R_phi equal within Decimal70 rounding (D sets/sha differ). The earlier order-improved D7633 candidates (`dce67a1248216bc8`, `7ef20346edef7fbb`, `598325dbea2e5a30`, `1eb1803c07cf9499`, `af6dbeaf6f070134`, `a292c1c9a3ad9668`) audit PASS at `.9609930033974075596323457766518157218057030297669772804108304476945…` (D 7633); the initial Pod S/w2 peer D7633 candidate `c3684f429877696f` audits PASS at `.964476623868984660201534920303191395026640013360462605165658327806677` (D 7633, pivots `[0,1,2,3,4,5,12]`).

## Method (independent implementation)

`scripts/audit_lib.py` + `scripts/crosscheck.py` are my own independent implementation from Phase73 w5 (copied unchanged except appended Phase74 baseline constants); **no w1/w2/w3 search code** was imported or reused. F7 RREF/rank/pivots; exhaustive hitting over all `7^rank` coefficient tuples (chunked numpy int64); exact D on `{-1,0,1}^21` by syndrome MITM at multiple splits; independent D by RREF-nullspace enumeration over all `3^14` free assignments; independent full-syndrome dense DP weight histogram over `F_7^7`; lexicographic sorted-row digests/equality; validity (box, `K d^T = 0 mod 7`, uniqueness); float64 and Decimal70 sequential prefix-trie statistics; independent pure-Python recursive prefix-evaluator cross-check; `H−L = ln Z` identity; exact Decimal deltas. `scripts/02_order_neighborhood_audit.py` builds D once and evaluates all one-move order neighbors with the own trie. `scripts/05_audit_candidates.py` fully audits each selected matrix with hitting, four MITM splits (`9,10,11,12`), nullspace enumeration, full DP histogram, validity, float/Decimal70 and recursive cross-check (incremental cache by sha/K_rref across poll snapshots).

**Definitions.** `K` is `r × n` over `F_7`; `C = rowspace(K)`. Hitting: every nonzero `c ∈ F_7^r` has some coordinate of `cK mod 7` in `{3,4}`. `D = {d ∈ {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `u = 1/(2 cos(pi/7))`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; lower is better for all R metrics. `Decimal70` = 70 significant digits.

## Peer outputs (final snapshot 2026-12-22 01:44:39 -0500)

- `scripts/03_peer_poll.py` snapshots w1/w2/w3/pod_e outputs over time (`ptc_phase74_peer_poll_*.json`; final `ptc_phase74_peer_poll.json`).
- `scripts/04_collect_peer_candidates.py` scanned **81 peer JSON files**, found **1,863 distinct RREF matrices** (n=21, rank≤10). Only one is baseline-equivalent (`426935a4747d2d36`, 55 provenance records). Below-baseline matrices: the **15** listed above, all fully audited PASS. Other non-baseline matrices are archived/intermediate (mostly D=7317 order/state variants with R_phi ≥ baseline) and were not individually full-audited; their reported minima were inspected by `06_final_report.py` (`peer_final`).
- `c7-e-w1`: finalized; baseline verification 35/35 PASS; own search best remains the ordered baseline (`best_equals_baseline=true`, `delta_R_phi_vs_baseline=0.0`, no `R_phi≤0`); 8,661 stored distinct records, 250 top recomputed with 0 failures; presweep single/shear/scale single-coordinate trials found no improving feasible code. Some w1 log `pre-sweep`/smoke runs had script bugs (`KeyError`, `NameError`) but final outputs/validation are complete and consistent with our baseline audit.
- `c7-e-w2`: finalized; own 16 order workers (75,006 order evals) found best order on baseline still baseline, but its order search on the imported D7633 code found `.9609930033974079`; 15 structural workers (4,466 proposals, 1,958 feasible) found one-entry improvement `.9606797317418057`; w2 validations: peer D7633 **11/11 PASS**, order-improved **13/13 PASS**, struct-improved **13/13 PASS**, independent crosscheck **8/8 PASS**. All its below-baseline candidates we audited independently PASS; our Decimal70 best `0.9606797317418040396411121408238187008414296847184380401800204474700…` matches its decimal80 `.9606797317418040396411121408238187008414296847184380401800204474696411` to prec70 rounding.
- `c7-e-w3`: all 99 checks pass (baseline verify 57, guidance 37, order search 5); 1,161 unique guidance orders, one-move local optimum modulo the exact 11! tie plateau; single-entry RREF neighborhood 425 hitting survivors / 0 improving (best nontrivial `0.9770711226474278449…`); order search `03_order_search.json` `new_best_found=false` (6,206 unique orders, best remains ordered baseline `.9677050396321498135…`). No below-baseline candidate from w3.
- `c7-pod-e` (lead summary): records the w2/Pod S D7633 new best and notes w5 audit in progress; our independent audit confirms and extends it to the `.9606797317418040…` structural best. No `R_phi ≤ 0` in any audited peer output.

## Files

- `README.md`, `submission.json`
- `scripts/audit_lib.py`, `scripts/crosscheck.py`
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase74_baseline_audit.json`, `outputs/01_baseline_audit.log` (48.66 s)
- `scripts/02_order_neighborhood_audit.py` → `outputs/ptc_phase74_order_neighborhood_audit.json`, `outputs/02_order_neighborhood_audit.log` (51.34 s; 761 unique neighbor orders, 0 improving)
- `scripts/02b_decimal_precision_check.py` → `outputs/ptc_phase74_decimal_precision_check.json`, `outputs/02b_decimal_precision_check.log` (148.05 s; Decimal70/80/100 convergence + variant check)
- `scripts/03_peer_poll.py` → `outputs/ptc_phase74_peer_poll*.json`, `outputs/03_peer_poll.log`
- `scripts/04_collect_peer_candidates.py` → `outputs/ptc_phase74_peer_candidates.json`, `outputs/04_collect.log`
- `scripts/05_audit_candidates.py` → `outputs/ptc_phase74_candidate_audits.json`, `outputs/05_candidates.log` (15 candidates audited PASS; 4 reused from prior snapshot)
- `scripts/06_final_report.py` → `outputs/ptc_phase74_report.json`, `outputs/ptc_phase74_report.txt`, `outputs/06_final_report.log`; builds `submission.json`.

**Verdict: PASS.** Current n21 ordered D7317 baseline independently verified exactly: rank 7, pivots `[0,1,2,3,5,8,12]`, bad 0/823542, D 7317, Decimal70 `R_phi .967705039632149813510109386390231523…`, `R2 .611049131682853015043795257962750200…`, strict wide order local optimum over 761 one-move neighbors. Best peer/new-best candidate independently audited: D7633, rank 7, pivots `[0,1,2,3,4,5,13]`, bad 0/823542, Decimal70 `R_phi .9606797317418040396411121408238187008414296847184380401800204474700…`, `R2 .6198393001165309146252258950263103994918347046065920806508915757230…`, improvement vs ordered baseline `0.007025307890345773868997245566`; R2 worsens by `0.0087901684336779`; Rphi-only record. No `R_phi ≤ 0`; corridor unchanged.
