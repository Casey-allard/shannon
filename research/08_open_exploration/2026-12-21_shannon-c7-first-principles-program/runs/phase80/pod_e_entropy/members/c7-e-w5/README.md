# c7-pod-e/p80-w5 — independent PTC audit, Phase 80 (FINAL)

**Scope (write):** only `runs/phase80/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** FINAL — baseline PASS; 43 non-baseline peer candidates independently audited; **no genuine Rφ improvement below D7721, no Rφ≤0, no R2≤0, no structural FAIL**.

## 1. Current n21 D7721 baseline — independently verified PASS

Canonical RREF K pinned in PHASE80_BRIEF (rank 7, pivots `[0,1,2,3,4,7,11]`).

| check | result |
|---|---|
| RREF / rank / pivots | rank **7**, pivots `[0,1,2,3,4,7,11]`, K is canonical RREF |
| hitting | exhaustive all 7^7 = 823,543 coefficient tuples: **bad 0 / 823,542** nonzero words |
| D = ker(K) ∩ {-1,0,1}^21 | **D = 7721** |
| D methods | MITM at splits 8,9,10,11,12,13 all lex-equal (digest `a2c86ba19b091cc5850fce7c3ebefb3672e0c75a17382a9ea8b7b39d3e007ec2`); nullspace enumeration over 3^14 free assignments equals MITM; dense F7^7 DP weight-histogram equals MITM; D validity (syndrome zero, box, unique rows) all true |
| float64 PTC | Rφ = 0.9468978101681422, R2 = 0.6035790071966947, RJ = 0.41616886729184177, Rfull = −0.4681753191386564, Ea = 7.495250506851095, target = 4.413672744300885, Cfull = 0.01934159298139176, Z = 7.832192218161072 |
| Decimal100 PTC | Rφ and R2 match brief-pinned Decimal100 strings exactly (abs diff 0) |
| recursive evaluator cross-check | pure-Python recursive PTC evaluator agrees with float trie to ≤1e-11 on all four residuals and per-level EC/EH |

Exact Decimal100 values (`outputs/ptc_phase80_baseline_D7721_audit.json`):

- `R_phi = 0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943`
- `R2    = 0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870`
- `R_J   = 0.416168867291879278620972680096835698626746701114705983525012360705059974089204410358131860141837914`
- `R_full= -0.468175319138667950983238585948378381875066166451790205555354244104377980715856634858976709813070423`

Brief claim check: computed Decimal100 Rφ equals the brief-pinned Decimal100 string at 0 error; Decimal80 prefix agrees to 5.52e−72; all float claims agree to ≤4.1e−14 (our float64 Rφ .9468978101681422 lies inside the brief range `.9468978101681209–.9468978101683643`). **Verdict: PASS.** Rφ > 0 and R2 > 0.

## 2. Peer candidate / new-best audit (w1/w2/w3 + poll, final poll 03:39)

`scripts/02_peer_poll.py` scanned **130 JSON files** under `runs/phase80/**` (excluding own member dir) → **553 distinct RREF matrices**, 552 non-baseline (final poll, 0 parse errors). Order-permutation arrays (`orders`/`perm` keys, rank<3) are excluded from matrix candidates. Recorded minimum reported non-baseline Rφ = **0.9468978101681191**, i.e. the float64 rendering of the exact baseline value (no reported value below baseline − 1e−9; float64 tie band only).

`scripts/03_audit_candidates.py` audited **43 unique non-baseline RREFs**, including **all 35 matrices in the near-baseline band** (reported Rφ ≤ baseline float64 + 1e−9); near-band unaudited = **0**. Checks per candidate: RREF/rank/pivots; exhaustive hitting (7^7); exact D by MITM at splits 10,11,9,12; D validity; weight histogram; nullspace-enum D equality; float trie; Decimal100 trie; reported-claim comparison. Full recursive cross-check was run on baseline and the first audited candidates (incl. 2859e8a1be352490); remaining near-band audits used fast mode (MITM/DP/nullspace/trie checks).

**Results: 35 numerically equivalent to baseline Rφ + 8 worse; 0 strictly better; 0 structural FAIL; 0 Rφ≤0; 0 R2≤0. All 43 reported-claim comparisons agree.**

- **All 35 equivalent candidates:** rank 7, **bad 0 / 823,542**, **D = 7721**, D valid / splits equal / nullspace equal all true, structural PASS. Max |ΔRφ| vs baseline = **2e−99**, i.e. Decimal100 precision noise; at tolerance 1e−30 all are exact/numerical ties, not improvements. This includes w2's `best_overall.json::best.K` (scaled-gauge matrix `7d4383845a1fa9e2`, exact Rφ tie, R2 numerical tie), w1's `final/BEST_ROWS.json` / `order_state_exact.json` order variants, and `1ea3a305191647cc` from the pod_v sign-gauge reference.
- **R2-only improvements with Rφ exact tie:** 9 of the 35 ties have **strictly better R2** at identical Rφ, all with R2 = `0.603222558209810625393424091043902877356485937975882801473302917792929571559189854752010390028259843` and improvement `0.000356448986880877212530939294857304011668149511734366916268034629668074847190781085394236214560027` over baseline. Shas: `dd2b4b667acff775`, `c3429c9e7ecf9c08`, `1f0a1a656a080793`, `b752f4af2661b352`, `334b0464343513a1`, `88b9e35a310360d4`, `9c640a959c343c52`, `917ddba046e8d2c0`, `e0cdf9d765ca654a` (pivot sets `[0,1,2,3,4,7,9]`, `[...,7,8]`, `[...,7,12]`). This is the known Phase-78 R2 tie improvement, **not** an Rφ new best; R2 remains > 0.
- **8 worse candidates** (lower D or worse Rφ; all structurally PASS rank7 bad0/823542): `de58b5da2755bb71` D=7569 Rφ+0.00281858; `335de355b9e4684b` D=7609 +0.00440802; `8b8cb777cb72626e` D=7537 +0.00518262; `047faecb934eb172` D=7721 +0.00965338 (piv [..,5,..]); `4134ba8328e419ad` D=7721 +0.00968367; `0409da4455be2da4` D=7015 +0.01041200; `5c34e77d9b4805c2` D=7619 +0.01072110; `517eeee6aadcb074` D=7721 +0.02313725.
- **Peer worker self-reported conclusions agree:** w1 FINAL_REPORT: "no strict improvement beyond D7721 baseline"; w2 final_summary/submission: "record_holds", "NO genuine strict R_phi improvement found", best_overall `improves_vs_brief=False`; w3 00_summary: `all_checks_ok=True`, baseline verified. No w1/w2/w3 output claims a new best below D7721.

## 3. Precision-noise adjudication

Exact-equivalent order/gauge matrices can differ from baseline at the ~1e−97…1e−99 Decimal precision-boundary level. Classification uses tolerance 1e−30: `strictly_better` iff baseline−candidate > 1e−30; otherwise numerically equivalent/tie. Float64 renderings within ~2e−14 (or values printing .9468978101681191/.94689781016812) are tie renderings, not improvements. w2's own Decimal70/Decimal100 exact audits likewise found no strict Rφ improvement.

## 4. Scripts (own implementation; no w1/w2/w3 search code)
- `scripts/audit_lib.py` — F7 RREF/hitting/MITM/nullspace/DP/trie/Decimal library (own Phase-77/78 w5 code).
- `scripts/crosscheck.py` — separate pure-Python recursive PTC evaluator.
- `scripts/p80_lib.py` — pinned D7721 baseline K/claims.
- `scripts/01_audit_baseline_D7721.py` — baseline full audit.
- `scripts/02_peer_poll.py` — poll/deduplicate peer candidate matrices.
- `scripts/03_audit_candidates.py` — independent full audit of peer candidates (`--fast`, `--nearch`, `--shas` options; shard outputs merged into final JSON).
- `scripts/04_build_submission.py` — build submission.json from report.
- `scripts/05_final_report.py` — compile final report from outputs.

## 5. Outputs
- `outputs/ptc_phase80_baseline_D7721_audit.json`, `outputs/01_baseline_audit.log`
- timestamped `outputs/ptc_phase80_peer_poll_*.json` / `.log`, `outputs/ptc_phase80_peer_candidates.json`
- `outputs/ptc_phase80_candidate_audits.json` (43 audits), `outputs/03_candidate_audit_*.log`, shard files `outputs/ptc_phase80_shard_{0..3}.json`, `outputs/03_shard_{0..3}.log`
- `outputs/ptc_phase80_report.json`, `outputs/ptc_phase80_report.txt`, `outputs/05_final_report.log`
- `outputs/04_build_submission.log`, `submission.json`

## 6. Verdict and caveats
**Verdict:** Baseline D7721 PASS. **No genuine new best below D7721 in audited peer outputs; no Rφ≤0; no R2≤0; no structural FAIL.** Finite-n audit for n=21 only; stochastic/local searches are not global proofs; no all-n proof; certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged. One R2-only tied-order improvement (9 equivalent-order matrices, R2 −0.000356449) is confirmed but is **not** an Rφ new best.
