# c7-e-w5 — Phase 73 independent PTC audit: **PASS** (n21 D7317 baseline verified; new n21 order-optimized best audited at R_phi .9677050396321498135…; no R_phi ≤ 0)

**Member:** `c7-e-w5` (`p73-w5`), Pod E `pod_e_entropy`, Phase 73.
**Timeline ref:** `tree-6be26c8968d658d3`.
**Write scope:** only `runs/phase73/pod_e_entropy/members/c7-e-w5/`. No repo/git/protected-path writes.
**Pinned Python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (3.15.0, numpy 2.5.4).
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7) = 3.3176672073940954`. Finite-code exact audit only; no global-optimality or all-n claim; EOH out of scope.

## Bottom line (concise PASS/FAIL)

| Item | Independent verdict |
|---|---|
| **n21 D7317 baseline** | **PASS** — rank **7**, pivots `[0,1,2,3,4,8,12]`, input is canonical RREF; exhaustive hitting over all `7^7` coefficient tuples: bad **0 / 823,542** nonzero words (total 823,543); **D = 7317** by MITM at six splits (`8,9,10,11,12,13`, all lex-equal) and by an independent nullspace enumeration over all `3^14 = 4,782,969` free assignments (same D, lex-equal); D valid (box, syndrome 0, unique); independent full-syndrome DP weight histogram over `F_7^7` matches MITM exactly; float64 trie + Decimal70 trie + pure-Python recursive evaluator agree. |
| **Baseline exact R_phi / R2 / R_J / R_full** | **PASS** — Decimal70 `R_phi = 0.969450504132569365983096215693777508963289393326413803514678032092362`; `R2 = 0.610968499083767203078104455065716654542623080765226625270470733703365`; `R_J = 0.448792456565708201327888878236924887160111683110394774017902509109311`; `R_full = −0.419082599290450171642647637737714910408120834064333623340635187083362`; `Ea = 7.405797397545261344315075966436274009470096999522287079609427012761993`; `target = 4.360997153261568976397219163722854422026694630693771160247215474735493`; `Z = 7.832192218161070491736747279212101511871199076299168244956467855477267`; `C_full = 0.01941101570975694059125699130476241348364886244096130951865356444539668`. Float64 renders: `R_phi 0.9694505041325909`, `R2 0.6109684990837758`, `R_J 0.44879245656567957`, `R_full −0.4190825992904377`, `Z 7.832192218161072`; brief range and Phase72 w1 float claims all agree (≤ 4.5e-13 vs brief 12-digit rounding, ≤ 2.3e-14 vs w1). Exact improvement over prior n21 D6207 product `0.972639366613678489…`: `0.003188862481109123908791854872326531083364835247446729865641188052922`; R2 worsens by `0.008708931490142330021896872587601243471238115877752459792377915864214`. |
| **NEW n21 best — independently audited** (`w2` final best `426935a4747d2d36` and own/w3/Pod S order hillclimb `7cd5aa6769f1075b`) | **PASS** — rank **7**, pivots `[0,1,2,3,5,8,12]`, canonical RREF, exhaustive hitting bad **0 / 823,542**, **D = 7317**, MITM splits `9,10,11,12` lex-equal + nullspace enumeration equal + full-syndrome DP histogram matches + valid + recursive evaluator agrees. Decimal70 `R_phi = 0.967705039632149813510109386390231523125301096277345190896381269081021` (w2 final `426935a4`; own hillclimb `7cd5aa67` gives `…081022`, identical to `<1e-69`); `R2 = 0.611049131682853015043795257962750200898850731194912689903766371445300`; `R_J = 0.448789893720646983246346178048316280979755686768929408052016937124842`; `R_full = −0.419082599290450171642647637737714910408120834064333623340635187083381`. Improvement vs D7317 baseline: `0.001745464500419552472986829304` (R_phi strictly better; R2 **worse** by ~`8.063e-5`; R_J better by ~`2.56e-6`; R_full essentially unchanged because it is order-invariant). |
| **Audited order candidates** | **PASS** — `w3` guidance adjacent order swaps on D7317: swap `[4,5]` → rank 7, pivots `[0,1,2,3,5,8,12]`, bad 0/823542, D 7317, Decimal70 `R_phi = 0.968912503362002736846256954535961415509010423099299437965210540604697`, `R2 = 0.611045271624601423459674884283205441901377073250506665401549215388552`, `R_J = 0.448782389803095555590897441835382858058372809962451493878022599283282`, `R_full = −0.419082599290450171642647637737714910408120834064333623340635187083361`; swap `[1,2]` → `R_phi = 0.969450490421551141572074466614001678639674949541382974494229536732658` (delta `1.37110182244e-8`, pivots unchanged), both D 7317 + DP histogram match + recursive agree. Hillclimb best order `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]` reproduces the `.967705039632…` value; `K' = K_base[:, perm]`, canonical RREF `7cd5aa6769f1075b`. |
| **Peer outputs (final snapshot 01:16:37)** | **PASS** — `w2` final best `.9677050396321487` independently audited PASS (`426935a4`, 13/13 self-checks, all_pass true); `w2` total 6 roles / 75 s each, 1683 proposals, 1203 feasible evals, 1892 order evals, no structural move below the peer ordered record. `w1` finalized early (parent urgent finalize): own search best remains baseline `.9694505041325705`; 31/31 baseline checks; its archive_top includes the peer ordered candidates. `w3` guidance 2 "failed expectation" checks (`order_no_sampled_order_beats_natural`, `order_adjacent_no_improvement`) are real order improvements, not errors; `w3` `03_order_search.log` reports `adj-> .9677050396321745 wide-> .9677050396321745` (its JSON had not yet been written at finalize; our independent hillclimb reproduces this value with the same order, and Pod S w1 `02_order_record.json`/Pod S w5 audit `.9677050396321647` corroborate). No `R_phi <= 0` in any audited peer output. |
| **Any R_phi ≤ 0 or negative R2?** | **No.** All audited R_phi remain positive and far above n9 best `.429682791149`; R2 positive. |

## Exact new-best witness (canonical RREF, n21, rank 7)

Primary independent-audit witness `7cd5aa6769f1075b` (own hillclimb; equals RREF of `K_base[:, perm]`, perm `[0,2,3,1,5,4,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20]`; Pod S w1/our order search):

```
[[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],
 [0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],
 [0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],
 [0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]]
```

`w2` final best `426935a4747d2d36` differs only in row 5, column 11 (`6` instead of `1`) and independently audits to the same R_phi (`…081021` vs `…081022`, <1e-69); its rows are stored in `submission.json` and `outputs/ptc_phase73_candidate_audits.json`. Audited peer order variants `72b0d2f2c7d526a1`, `444534f579c3963d`, `e4a69c1e7075aae1` also have the identical weight histogram and identical Decimal70 R_phi `.9677050396321498135…`; all have pivots `[0,1,2,3,5,8,12]`, D 7317, bad 0/823542. The older swap `[4,5]` candidate `1b7be7759576cb14` (pod_e lead `new_record_candidate`) audits PASS at `R_phi = .9689125033620027…`, superseded by `.9677050396321498…`.

## Method (independent implementation)

`scripts/audit_lib.py` + `scripts/crosscheck.py` are our own implementation (no w1/w2/w3 search code): F7 RREF/rank/pivots; exhaustive hitting over all `7^rank` coefficient tuples (chunked numpy int64); exact D on `{-1,0,1}^21` by syndrome MITM at splits `8,9,10,11,12,13`; independent D by RREF-nullspace enumeration over all `3^14` free assignments; independent full-syndrome dense DP weight histogram over `F_7^7` (in-place descending-weight); lexicographic row-set digests/equality; validity (box, `K d^T = 0 mod 7`, uniqueness); float64 and Decimal70 sequential prefix-trie statistics; independent pure-Python recursive prefix-evaluator cross-check; `H−L = ln Z` identity; exact Decimal baseline-vs-candidate delta. `scripts/02b_order_hillclimb_audit.py` implements its own vectorised trie R_phi and deterministic steepest descent (adjacent swaps → all transpositions + single-element insertions, tol `1e-11`, 643 unique orders) and then runs the full candidate audit.

**Definitions.** `K` is `r × n` over `F_7`; `C = rowspace(K)`. Hitting: every nonzero `c ∈ F_7^r` has some coordinate of `cK mod 7` in `{3,4}`. `D = {d ∈ {-1,0,1}^n : K d^T = 0 mod 7}` (zero included); `p(d) ∝ u^{wt(d)}`, `u = 1/(2 cos(pi/7))`, `Z = Σ u^{wt}`; `target = E[wt] ln(1/u)`; `R_phi = Σ_i E[phi(C_i)] − target`; `R2 = Σ_i E[−ln C_i] − target`; `R_J = −Σ_i ln E[C_i] − target`; `R_full = −ln(Σ p^2) − target`; `H−L = ln Z`. Lower is better for all R metrics.

## Peer audit details (final snapshot 2026-12-22 01:16:37 -0500)

- `scripts/03_peer_poll.py` snapshots peer outputs at several times (`ptc_phase73_peer_poll_*.json`).
- `scripts/04_collect_peer_candidates.py` scanned **34 peer JSON files**, found **349 distinct RREF matrices** with n=21, rank ≤ 10. Baseline-equivalent RREF: `78e44c558409bbd6` (37 provenance records). Below-baseline reported matrices: `426935a4747d2d36`, `72b0d2f2c7d526a1`, `444534f579c3963d`, `e4a69c1e7075aae1`, `7cd5aa6769f1075b` (all `.967705039632…`), plus lead's `1b7be7759576cb14` (swap `[4,5]`, `.968912503362…`). All six were audited from scratch with full DP histogram (`outputs/ptc_phase73_candidate_audits.json`); all PASS.
- `w1` (`c7-e-w1`): README status "PARTIAL search snapshot, finalized on parent order"; baseline 31/31 PASS; own 9 workers ran ~13–16 s of 300 s budget, best remains baseline, no new best from its own search; archive_top contains peer-ordered `.967705…` matrices (imported/collected); methodology fix: Phase72 w1 feasible-column coverage bug (not a validity bug).
- `w2` (`c7-e-w2`): completed; 6 roles × 75 s; baseline 26/26 PASS; peer ordered record re-verified; final best `426935a4` (R_phi `.9677050396321487`), 13/13 final validation checks pass; no structural move below ordered record; no `R_phi <= 0`.
- `w3` (`c7-e-w3`): `01_verify_baseline.json` 69 checks all OK; `02_guidance.json` reports order landscape (124 orders evaluated; only `adj[1,2]` and `adj[4,5]` beat natural), single-entry neighbourhood strict local optimum (425/882 hitting survivors, 0 improving), sign-gauge and GL row symmetry exact; `03_order_search.log` logged `adj-> .9677050396321745 wide-> .9677050396321745` (JSON not yet emitted at finalize; random starts in progress, 7301 → `.967705…`, 7302 → `.971331…`).
- Pod S corroboration (outside Pod E, read-only): `pod_s_spectral/w2_orders_edits/outputs/02_order_record.json` has order `[0,1,2,3,5,4,…]` (swap45) `.9689125033626755`, and Pod S w1 independently found order `[0,2,3,1,5,4,6,…]` with R_phi `.967705039632162` (Pod S w5 audit `.9677050396321647`).
- `w1`/`w2` peer-reported new best has been independently audited (`w2_final_best_audited_PASS = true`); `unverified_peer_new_best_claim = false`.

## Files

- `README.md`, `submission.json`
- `scripts/audit_lib.py`, `scripts/crosscheck.py`
- `scripts/01_audit_baseline.py` → `outputs/ptc_phase73_baseline_audit.json`, `outputs/01_baseline_audit.log` (26.97 s: hitting 0.33 s, nullspace enum 1.68 s, DP 2.86 s)
- `scripts/02_audit_order_probe.py` → `outputs/ptc_phase73_order_probe_audit.json`, `outputs/02_order_probe.log` (38.54 s; swaps [1,2] and [4,5], full DP each)
- `scripts/02b_order_hillclimb_audit.py` → `outputs/ptc_phase73_hillclimb_audit.json`, `outputs/02b_hillclimb.log` (76.72 s; 643 unique orders, adj 3 steps 9.84 s, wide 0 steps 50.48 s, full candidate audit)
- `scripts/03_peer_poll.py` → `outputs/ptc_phase73_peer_poll*.json`, `outputs/03_peer_poll.log`
- `scripts/04_collect_peer_candidates.py` → `outputs/ptc_phase73_peer_candidates.json`, `outputs/04_collect.log`
- `scripts/05_audit_candidates.py` → `outputs/ptc_phase73_candidate_audits.json`, `outputs/05_candidates.log` (6 candidates, full DP each)
- `scripts/06_final_report.py` → `outputs/ptc_phase73_report.json`, `outputs/ptc_phase73_report.txt`, `outputs/06_final_report.log`; builds `submission.json`.

**Verdict: PASS.** n21 D7317 baseline independently verified exactly: rank 7, pivots `[0,1,2,3,4,8,12]`, bad 0/823542, D 7317, Decimal70 `R_phi .969450504132569365983096215693777508…`. New n21 order-optimized best independently audited: rank 7, pivots `[0,1,2,3,5,8,12]`, bad 0/823542, D 7317, Decimal70 `R_phi .967705039632149813510109386390231523…`, `R2 .611049131682853015…` (Rphi-only improvement, R2 worsens); both w2 final best and own/Pod S order hillclimb agree. No `R_phi <= 0`; corridor unchanged.
