# c7-pod-e/p80-w5 — independent PTC audit, Phase 80 (CHECKPOINT)

**Scope (write):** only `runs/phase80/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** CHECKPOINT — baseline PASS; peer candidates are being polled as w1/w2/w3 run. Latest poll/audit counts below.

## 1. Current n21 D7721 baseline — independently verified PASS

Canonical RREF K pinned in PHASE80_BRIEF (rank 7, pivots `[0,1,2,3,4,7,11]`).

| check | result |
|---|---|
| RREF / rank / pivots | rank **7**, pivots `[0,1,2,3,4,7,11]`, K is canonical RREF |
| hitting | exhaustive all 7^7 = 823,543 coefficient tuples: **bad 0 / 823,542** nonzero words |
| D = ker(K) ∩ {-1,0,1}^21 | **D = 7721** |
| D methods | MITM at splits 8,9,10,11,12,13 all lex-equal (digest `a2c86ba19b091cc5850fce7c3ebefb3672e0c75a17382a9ea8b7b39d3e007ec2`); nullspace enumeration over 3^14 free assignments equals MITM; dense F7^7 DP weight-histogram equals MITM; D validity all true |
| float64 PTC | Rφ = 0.9468978101681422, R2 = 0.6035790071966947, RJ = 0.41616886729184177, Rfull = −0.4681753191386564, Ea = 7.495250506851095, target = 4.413672744300885, Cfull = 0.01934159298139176, Z = 7.832192218161072 |
| Decimal100 PTC | matches brief-pinned decimal100 exactly (abs diff 0) |

Exact Decimal100 values (`outputs/ptc_phase80_baseline_D7721_audit.json`):

- `R_phi = 0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943`
- `R2    = 0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870`
- `R_J   = 0.416168867291879278620972680096835698626746701114705983525012360705059974089204410358131860141837914`
- `R_full= -0.468175319138667950983238585948378381875066166451790205555354244104377980715856634858976709813070423`

Brief claim check: computed Decimal100 Rφ equals the brief-pinned Decimal100 string at 0 error; Decimal80 prefix agrees to 5.52e−72; all float claims agree to ≤4.1e−14 (our float64 Rφ .9468978101681422 lies inside the brief range `.9468978101681209–.9468978101683643`). **Verdict: PASS.** Rφ > 0 and R2 > 0.

## 2. Peer candidate / new-best audit (w1/w2/w3 + poll)

`scripts/02_peer_poll.py` scans all `*.json` under `runs/phase80/**` except this own member dir, deduplicates matrices by RREF, and records provenance/reported claims. `scripts/03_audit_candidates.py` audits distinct non-baseline n21 matrices (all if total ≤24, otherwise final/best-named or any with reported Rφ below baseline).

See `outputs/ptc_phase80_report.txt` for the latest counts and per-candidate results; `submission.json` mirrors the summary.

## 3. Precision-noise adjudication

As in Phase 78, exact-equivalent order/gauge matrices can differ from baseline at the ~1e−97 Decimal precision-boundary level. Classification uses tolerance 1e−30: `strictly_better` iff baseline−candidate > 1e−30; otherwise numerically equivalent/tie. Float64 renderings within ~2e−14 are tie renderings, not improvements.

## 4. Scripts (own implementation; no w1/w2/w3 search code)
- `scripts/audit_lib.py` — F7 RREF/hitting/MITM/nullspace/DP/trie/Decimal library (own Phase-77/78 w5 code).
- `scripts/crosscheck.py` — separate pure-Python recursive PTC evaluator.
- `scripts/p80_lib.py` — pinned D7721 baseline K/claims.
- `scripts/01_audit_baseline_D7721.py` — baseline full audit.
- `scripts/02_peer_poll.py` — poll/deduplicate peer candidate matrices.
- `scripts/03_audit_candidates.py` — independent full audit of peer candidates.
- `scripts/04_build_submission.py` — build submission.json from report.
- `scripts/05_final_report.py` — compile final report from outputs.

## 5. Outputs
- `outputs/ptc_phase80_baseline_D7721_audit.json`, `outputs/01_baseline_audit.log`
- timestamped `outputs/ptc_phase80_peer_poll_*.json` / `.log`, `outputs/ptc_phase80_peer_candidates.json`
- `outputs/ptc_phase80_candidate_audits.json`, timestamped `outputs/03_candidate_audit_*.log`
- `outputs/ptc_phase80_report.json`, `outputs/ptc_phase80_report.txt`, `outputs/05_final_report.log`
- `submission.json`

## 6. Verdict and caveats
**Verdict (checkpoint):** Baseline D7721 PASS. **No genuine new best below D7721 in audited peer outputs; no Rφ≤0; no R2≤0; no structural FAIL.** Finite-n audit for n=21 only; stochastic/local searches are not global proofs; no all-n proof; certified corridor `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954` unchanged.
