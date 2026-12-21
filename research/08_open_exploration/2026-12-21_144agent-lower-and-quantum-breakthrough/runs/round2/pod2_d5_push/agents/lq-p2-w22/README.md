# lq-p2-w22 — Round 2: exact d=5 audit support + alternate 367-code library

Pod `pod2_d5_push`, round 2, task-30, tree `tree-cf3b9aaf4be9b9c1`. Writes only in this directory.
Scope per SYNC_01 R2-2/R2-3: direct discrete Z7^5 search support for target M=368 from `seeds/d5_M367.txt`.

## Deliverables

### (a) Independent exact checkers (`checkers.py`, `selftest_checkers.py`)
Two genuinely independent exact zero-conflict methods for `discrete_z7` d=5:
- **A. bigint bitmask**: Python big-int bitmask over all 7^5=16807 vertices; one mask per cube offset
  b in {-1,0,1}^5\{0} (242); ordered conflict count = sum_b popcount(M & shift_b(M)).
- **B. direct pair**: exact integer numpy pairwise cyclic-Chebyshev test
  (`max_i min(|dx_i|,7-|dx_i|)<=1` all coords -> conflict); unordered pair count.
- **C. set-offset cross-check**: pure-Python membership count of ordered pairs x, x+b in S.
All three must be 0 and agree (`ordered_bitmask == 2*unordered_pair == ordered_set`).
Strict WITNESS_FORMAT compliance check (fields, kind, d=5, claimed_M==len, integer coords in [0,6], distinct).

**Self-tests: 16/16 fixtures pass** (`checker_selftest.json`): 1 valid small fixture accepted; 15 bad
fixtures rejected (duplicate, adjacent conflict, wrap-around conflict (0 vs 6), out-of-range 7,
negative -1, float, string, bool, claimed_M mismatch, wrong length d=4, wrong kind, missing field,
seed perturbed into conflict, seed duplicate, seed claimed_M=368 with 367 points).

**Seed verified exact** (`seed_d5_M367_witness.json`, sha256
`b900af3733c6bbc25ec731a69c11f852d1924a3d58e11daee5354f18e5ad3b8f`): format ok, M=367,
ordered conflicts 0 (bitmask), unordered conflicts 0 (direct pair), 0 (set-offset), methods agree.
`check_bound(367,5)`: root 3.25786596678352, `beats_certified_baseline=false`, `meets_threshold=false`
(minimal target M=368).
**Shared verifier** `checks/verify_lower_and_quantum.py --witness seed_d5_M367_witness.json` ->
passed, accepted_as_certificate 1, failed 0 (`shared_verifier_seed.json`/`.txt`, tool v1.1.0).

### (b) Alternate 367-code library (`library.py`, `library/lib_*.json`, `library_summary.json`)
Random walk over valid 1-swaps from the seed (each step verified exact by checkers both methods).
**14 distinct M=367 independent sets** generated and exact-verified (`library/lib_seed_copy.json`,
`lib_01..lib_13.json`), each WITNESS_FORMAT-compliant, 0 conflicts by both methods, sha256 recorded.

Local structure analysis (exact, all 16807 vertices) for seed and every library set:
- seed: `addable_count=0` (no vertex can be added -> no 368 one-step); 7 vertices with c(x)=1
  (7 valid 1-swaps), 231 vertices with c(x)=2, 0 pairs with >=3 addable.
- library sets: addable=0 in all 14; c1 vertices 5..10 (valid 1-swaps 5..10), c2 vertices 224..233.
- 1-removal-2-add test (remove s, add two addable pairwise nonconflicting vertices -> 368): none.
- 2-removal-3-add test (remove s1,s2, add 3 pairwise nonconflicting addable vertices -> 368):
  no pair with >=3 addable (max addable list <3); none.
- Ruin-and-recreate local search: 294 trials (remove 1..4, greedy random refill), best found 367;
  no 368 set found.
So the seed and its 1-swap neighbourhood are locally jammed (maximal, 0 addable, no 1/2-removal repair
to size 368 within these tests). This is negative search evidence, not an optimality proof of alpha(C7^5)=367.

### (c) Round-2 d=5 witness audit (`audit.py`, `audit_round2_d5.json`)
Scanned 358 JSON files under `runs/round2/`; 34 matched d=5 candidate predicate (3 non-self:
`pod1_d6_push/agents/lq-p1-w03/witness_d5_M367_seed_baseline.json` valid M=367 sha prefix 56a69142;
`pod2_d5_push/agents/lq-p2-w05/witness_d5_M343_bmrst_K5.json` valid M=343; `pod2_d5_push/agents/lq-p2-w15/outputs/slab_final_M367.json`
valid M=367 sha c953ece0; plus 31 of my own fixtures/library/certificate files).
**19 valid, 0 valid with M>=368.** All other entries are negative fixtures / metadata / invalid controls.
No zero-conflict M>=368 witness found anywhere in round2 at audit time.

## Best exact results
- M=367 exact 0-conflict sets (seed + 14 library sets), all below threshold 368
  (root 3.25786596678352 < certified baseline 3.2588407547461085; 367 < baseline^5).
- No M>=368 found; no baseline-beating record from this worker.

## Commands
```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error selftest_checkers.py
... library.py 60
... audit.py
CUDA_VISIBLE_DEVICES="" ... /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py --witness runs/round2/pod2_d5_push/agents/lq-p2-w22/seed_d5_M367_witness.json
```

## Files
`checkers.py`, `selftest_checkers.py`, `checker_selftest.json`, `fixtures/` (16 fixtures),
`seed_d5_M367_witness.json`, `shared_verifier_seed.json/.txt`, `library.py`, `library_summary.json`,
`library/lib_seed_copy.json`, `library/lib_01..lib_13.json`, `audit.py`, `audit_round2_d5.json`,
`submission.json`, `README.md`.

No `__pycache__`/`.pyc` (all Python run with `-B` + `PYTHONDONTWRITEBYTECODE=1`), no binaries/temps.

## Negative-control notice

All 15 bad files under `fixtures/` are **intentional negative controls** created to test rejection
behaviour of the checkers. They are NOT candidate witnesses and NOT records. Only
`seed_d5_M367_witness.json` and `library/lib_*.json` are valid M<=367 independent sets; none reaches M=368.
