# c7-pod-e/p78-w5 — independent PTC audit, Phase 78

**Scope:** only `runs/phase78/pod_e_entropy/members/c7-e-w5/`.
**Tree:** tree-6be26c8968d658d3 · **Parent:** c7-pod-e · **Status:** baseline PASS; peer candidate polling in progress.

## Current n21 D7721 baseline — independently verified PASS

Canonical RREF K from PHASE78_BRIEF (rank 7, pivots `[0,1,2,3,4,7,11]`).

| check | result |
|---|---|
| RREF/rank/pivots | rank 7, pivots [0,1,2,3,4,7,11], K is RREF |
| hitting | exhaustive all 7^7 coefficient tuples: **bad 0 / 823542** nonzero words |
| D = ker(K) ∩ {-1,0,1}^21 | **D = 7721** |
| D methods | MITM at splits 8,9,10,11,12,13 all lex-equal (digest `a2c86ba1…`); nullspace enumeration over 3^14 free assignments equals MITM; dense F7^7 DP weight-histogram equals MITM; validity all true |
| float64 PTC | Rφ = 0.9468978101681422, R2 = 0.6035790071966947, RJ = 0.41616886729184177, Rfull = −0.4681753191386564 |
| Decimal100 PTC | Rφ = `0.946897810168119208484079903856647386892399686778280027321620223752462405520897363758903867502413943` |

Decimal100 Rφ agrees with the brief-pinned Decimal80 `0.9468978101681192084840799038566473868923996867782800273216202237524624` (abs diff 5.52e-72, well inside 1e-60). Float claims agree to ≤4.1e-14 (our float64 Rφ lies inside the brief range 0.9468978101681209–0.9468978101683643 and differs from the low endpoint by 2.13e-14 due solely to float64 φ evaluation / summation rounding). R2 decimal100:
`0.603579007196691502605955030338760181368154087487617168389570952422597646406380635837404626242819870`.

Exact improvements vs Phase-77 records (Decimal105):
- vs D7633 `.959411492900569953226…`: **−0.012513682732450744742…** (strictly better)
- vs D7015 `.951555931861588790608…`: **−0.004658121693469582124…** (strictly better)

**Verdict: PASS.** Baseline reproduces the brief's rank, bad count, D, Decimal80 Rφ, R2/RJ/Rfull/Ea/target/Cfull/Z within stated tolerances. Rφ > 0, R2 > 0.

## Candidate / new-best audit (polling w1/w2/w3 and lead outputs)

`scripts/02_peer_poll.py` scans all `runs/phase78/**/*.json` except own dir, deduplicating candidate matrices by RREF and collecting reported metrics/provenance. Latest snapshot: see `outputs/ptc_phase78_peer_candidates.json` and timestamped poll JSON/log. Any candidate selected as better/final/forced is audited by `scripts/03_audit_candidates.py` with the same full exact pipeline (RREF/hitting/MITM+nullspace D/float+Decimal100 trie/recursive crosscheck) and compared to baseline Decimal100.

Current candidate audit status: see `outputs/ptc_phase78_candidate_audits.json` (if present) and the LATEST section appended below.

## Scripts
- `scripts/audit_lib.py` — own F7 RREF/hitting/MITM/nullspace/DP/trie/Decimal library (copied from own Phase-77 w5 implementation; no w1/w2/w3 code).
- `scripts/crosscheck.py` — separate pure-Python recursive PTC evaluator.
- `scripts/p78_lib.py` — pinned Phase-78 baseline K and claims.
- `scripts/01_audit_baseline_D7721.py` — baseline full audit.
- `scripts/02_peer_poll.py` — poll/deduplicate peer candidate matrices.
- `scripts/03_audit_candidates.py` — independent audit of peer candidates.

## Outputs
- `outputs/ptc_phase78_baseline_D7721_audit.json` (+ `outputs/01_baseline_audit.log`)
- `outputs/ptc_phase78_peer_candidates.json`, timestamped `outputs/ptc_phase78_peer_poll_*.json` / `.log`
- `outputs/ptc_phase78_candidate_audits.json` (once candidates audited)

## Caveats
Finite-n audit only; no global/all-n proof and no change to the certified corridor. No Rφ≤0 or negative R2 found for D7721.
