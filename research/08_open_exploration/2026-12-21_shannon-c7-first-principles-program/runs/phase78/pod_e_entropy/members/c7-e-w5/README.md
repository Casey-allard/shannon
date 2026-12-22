# c7-pod-e/p78-w5 — independent PTC audit, Phase 78 (FINAL)

**Scope (write):** only `runs/phase78/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** FINAL — baseline PASS; 42 peer candidate RREFs independently audited; **no genuine Rφ improvement below D7721, no Rφ≤0, no R2≤0**.

## 1. Current n21 D7721 baseline — independently verified PASS

Canonical RREF K pinned in PHASE78_BRIEF (rank 7, pivots `[0,1,2,3,4,7,11]`).

| check | result |
|---|---|
| RREF / rank / pivots | rank **7**, pivots `[0,1,2,3,4,7,11]`, K is canonical RREF |
| hitting | exhaustive all 7^7 = 823,543 coefficient tuples: **bad 0 / 823,542** nonzero words |
| D = ker(K) ∩ {-1,0,1}^21 | **D = 7721** |
| D methods | MITM at splits 8,9,10,11,12,13 all lex-equal (digest `a2c86ba19b091cc5850fce7c3ebefb3672e0c75a17382a9ea8b7b39d3e007ec2`); nullspace enumeration over 3^14 free assignments equals MITM; dense F7^7 DP weight-histogram equals MITM; D validity (syndrome zero, in box, unique rows) all true |
| float64 PTC | Rφ = 0.9468978101681422, R2 = 0.6035790071966947, RJ = 0.41616886729184177, Rfull = −0.4681753191386564, Ea = 7.495250506851095, target = 4.413672744300885, Cfull = 0.01934159298139176, Z = 7.832192218161072 |
| Decimal100 PTC | see exact strings below |

Exact Decimal100 values from `scripts/01_audit_baseline_D7721.py`:

- `R_phi = 0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943`
- `R2    = 0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870`
- `R_J   = 0.416168867291879278620972680096835698626746701114705983525012360705059974089204410358131860141837914`
- `R_full= -0.468175319138667950983238585948378381875066166451790205555354244104377980715856634858976709813070423`

Brief claim check: computed Decimal100 Rφ agrees with the brief-pinned Decimal80
`0.9468978101681192084840799038566473868923996867782800273216202237524624`
to abs diff 5.52e−72 (tol 1e−60; all 70 pinned digits match). Float claims agree to ≤4.1e−14; our float64 Rφ .9468978101681422 lies inside the brief range `.9468978101681209–.9468978101683643` (difference from the low endpoint 2.13e−14 is pure float64 φ/summation order). R2/RJ/Rfull/Ea/target/Cfull/Z float claims all agree. vs Phase-77 records: strictly lower Rφ than D7633 by 0.012513682732450744742… and than D7015 by 0.004658121693469582124…; R2 .6035790072 better than D7633 .6098371161, worse than D7015 .5607088240.

**Verdict: PASS** (all structural/claims checks true). Rφ > 0 and R2 > 0.

## 2. Peer candidate / new-best audit (w1/w2/w3 + lead poll)

Polling (`scripts/02_peer_poll.py`) scanned **167 JSON files** (final poll 03:10), finding **1,234 distinct RREF matrices** (all `runs/phase78/**` except own dir), with min reported non-baseline Rφ = 0.9468978101681191 — the same exact D7721 value rendered in float64 (no reported value below baseline − 1e−9). 43 non-baseline matrices were in the float near-tie band (all 41 near-tie pod_e candidates plus the nearest final/best D7015 were audited from scratch).

`scripts/03_audit_candidates.py` audited **42 unique non-baseline RREF candidates** with: RREF/rank/pivots; exhaustive hitting; D by MITM at splits 10,11,9,12; D validity; weight histogram; nullspace-enum D equality; float trie; Decimal100 trie; pure-Python recursive cross-check; reported-claim comparison.

**Results: 41 numerically equivalent to baseline Rφ + 1 worse; 0 strictly better; 0 structural FAIL; 0 Rφ≤0; 0 R2≤0.**

- **All 41 equivalent candidates:** rank 7, **bad 0 / 823,542**, **D = 7721**, D valid / splits equal / nullspace equal all true, structural verdict PASS. Pivots: 37 with `[0,1,2,3,4,7,11]`, 4 with `[0,1,2,3,4,7,9]`. Max |ΔRφ| vs baseline among equivalents = **2.6e−98**, i.e. Decimal100 precision noise; at tolerance 1e−30 all are numerically equivalent (ties), not improvements. Best nominal candidate `2efadcc34dd9f2b7`: Rφ = `0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413917`, Δ(base−cand)=2.6e−98 (noise).
- **1 worse candidate:** prior D7015 record `53a1c26914e6c241` (pivots `[0,1,2,3,4,6,11]`), rank 7, bad 0/823,542, D=7015, PASS; Rφ = `0.951555931861588790608726352361040226613113702039888691570309491888816333517209442003165670976719788` (worse than baseline by 0.004658121693469582124…); R2 better than baseline by 0.042870183225926… — not a new best.
- **R2-only improvements (Rφ exact ties):** 4 of the 41 tied candidates have **strictly better R2** with Rφ numerically identical to baseline: `dd2b4b667acff775`, `44e832f42f48e8ac`, `4eeb5f2f6b61c7b8`, `d13582b3b0cf6c27` (all D=7721, pivot set `[0,1,2,3,4,7,9]`, alternate coordinate order; sourced from pod_s w2 order edits and imported by w2). For `dd2b4b667acff775`: R2 = `0.603222558209810625393424091043902877356485937975882801473302917792929571559189854752010390028259843`, i.e. lower than baseline by `0.000356448986880877212530939294857304011668149511734366916268034629668074847190781085394236214560027`; Rφ identical to baseline at Decimal100 (Δ = 0 at precision noise). R2 remains strictly positive. This is an R2 secondary-record/tie improvement, **not** an Rφ new best below `.94689781016811920848…`.

All 42 reported-claim comparisons agree (`_all_agree=True`).

## 3. Precision-noise adjudication (important for record claims)

- w2's earlier `exact_audit.json` snapshot (~03:03) labelled 12 near groups `STRICTLY_BETTER_Rphi` with deltas only −1e−79/−2e−79 while every group's `R_phi_dec70` printed identically to baseline. w3's earlier `06_exact_tie_check.json` snapshot (~03:03) flagged `strictly_below_baseline=True` for deltas −1e−79…−4e−79, with `all_checks_ok=False`.
- These are **Decimal precision-boundary summation-order artifacts**, not improvements. Reprocessing w3's own candidate with w3's own library under its intended tolerance 1e−65 gives `below=False, within_tol=True` (verified independently); w1's own `exact_top_wave1.json` / `47_exact_noise_top.log` likewise reports n_lt=0 at tolerance 1e−80 with deltas 0…2e−99.
- Both workers corrected/reran: w3's current `06_exact_tie_check.json` has `all_checks_ok=True`, `no_candidate_strictly_below_baseline_decimal=True`; w2's current `exact_audit.json` (Decimal160, 37 unique D/240 near records) has statuses `EXACT_TIE_RPHI_R2: 33`, `RPHI_TIE_R2_LOWER: 4`, residual deltas ~1e−159. This matches our independent Decimal100 conclusion: all near candidates are exact/numerical ties (≤2.6e−98), with 4 R2-lower ties.

## 4. Scripts (own implementation; no w1/w2/w3 search code)
- `scripts/audit_lib.py` — F7 RREF/hitting/MITM/nullspace/DP/trie/Decimal library (own Phase-77 w5 code, copied here).
- `scripts/crosscheck.py` — separate pure-Python recursive PTC evaluator.
- `scripts/p78_lib.py` — pinned D7721 baseline K/claims.
- `scripts/01_audit_baseline_D7721.py` — baseline full audit.
- `scripts/02_peer_poll.py` — poll/deduplicate peer candidate matrices.
- `scripts/03_audit_candidates.py` — independent full audit of selected/forced peer candidates.
- `scripts/05_final_report.py` — compile final report from outputs.

## 5. Outputs
- `outputs/ptc_phase78_baseline_D7721_audit.json`, `outputs/01_baseline_audit.log`
- `outputs/ptc_phase78_peer_candidates.json`, timestamped `outputs/ptc_phase78_peer_poll_*.json` / `.log`
- `outputs/ptc_phase78_candidate_audits.json` (42 audits), `outputs/03_near_ties*_audit_*.log`
- `outputs/ptc_phase78_report.json`, `outputs/ptc_phase78_report.txt`, `outputs/05_final_report.log`

## 6. Verdict and caveats
**Verdict:** Baseline D7721 PASS. **No genuine new best below D7721 in audited peer outputs; no Rφ≤0; no R2≤0; no structural FAIL.** One R2-only tied-order improvement (4 equivalent-order matrices, R2 −0.000356449) and one worsened-Rφ D7015 candidate. Finite-n audit for n=21 only; stochastic/local searches are not global proofs; no all-n proof; certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged.
