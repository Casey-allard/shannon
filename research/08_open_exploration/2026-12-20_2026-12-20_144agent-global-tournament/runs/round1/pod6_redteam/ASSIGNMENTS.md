# Pod 6 roster and distinct assignments (24 members = 1 lead + 23 workers)

Timeline: tree `c5f2cc0dd3e255de`; tasks `pod6-redteam,sync1`; shared task `task-6`.
Machine-readable roster: `roster.json` (headcount 24). Contract: `POD_CONTRACT.md`.

All workers: direct subagents of `pod6-redteam`; none may spawn further agents. Each worker reads
`COMMON_BRIEF.md` and the full `MASTER_OBSTRUCTION_MAP_2026-12-20.md` before acting and writes only in
its own directory below `runs/round1/pod6_redteam/`.

| # | Agent | Assignment (distinct) |
|---|---|---|
| 0 | `pod6-redteam` | Lead: roster/contract, independent gate audit synthesis, duplicate-audit checklist, pre-sync kill script index, POD_REPORT; post-sync audit of all pods + SYNC_01.md/json + MASTER_OBSTRUCTION_MAP_APPEND_01.md |
| 1 | `p6-w01` | Independent Species-2 gate reimplementation + unit test matrix (no import of verifier) |
| 2 | `p6-w02` | Independent Species-1 gate reimplementation + key-alias/boundary tests |
| 3 | `p6-w03` | Metadata-bypass and manifest-integrity adversarial probe of shared verifier |
| 4 | `p6-w04` | Tolerance-abuse and floating-point boundary attack on Species-2 gate |
| 5 | `p6-w05` | Submultiplicativity direction, uncoupled values, and gate-loophole audit |
| 6 | `p6-w06` | Process-level attack surface (timeout, exit, stdout, warnings, env, cwd, orphans) |
| 7 | `p6-w07` | Fresh-process gate audit runner for sync (rerun, determinism, hashes, AST flags) |
| 8 | `p6-w08` | Duplicate/closed-bucket audit procedure over all 28 buckets (CLI + selftests) |
| 9 | `p6-w09` | Machine-readable 28-bucket signature database + validation tests |
| 10 | `p6-w10` | Exact small-d independence/structure audit for C7^d, d=1,2,3 (certificates) |
| 11 | `p6-w11` | d=1..7 local-conditioning decay `(3/7)^d` baseline kill script |
| 12 | `p6-w12` | Fake-certificate / stale-evidence detector for candidate directories |
| 13 | `p6-w13` | High-precision constants and threshold/ULP audit (sqrt5, vartheta, 1+sec, baselines) |
| 14 | `p6-w14` | Prior-art archive search audit for closed mechanisms and map numbers |
| 15 | `p6-w15` | Text-normalisation bucket-washing detector (declared vs actual bucket) |
| 16 | `p6-w16` | Static AST integrity scanner for candidate evaluators |
| 17 | `p6-w17` | Independent-set witness validator for C7^d, d=1..7 |
| 18 | `p6-w18` | Read-only Lean 4 lemma inventory + static Lean-claim checker |
| 19 | `p6-w19` | Species-2 axiom/definition consistency audit panel + Vrana checklist |
| 20 | `p6-w20` | Mutation testing of the shared gate selftest (coverage gaps) |
| 21 | `p6-w21` | d=1..7 record-code / vartheta-ceiling kill script |
| 22 | `p6-w22` | Species-1 scaling, units, derivation red-flag audit |
| 23 | `p6-w23` | Hard-sync audit driver skeleton + reallocation-order logic |

## Directory contract
Each member directory contains `submission.json`, runnable `script.py` (plus helper modules), exact
captured `output.json`, and `README.md`. Candidate evaluators are never imported by independent checks.
