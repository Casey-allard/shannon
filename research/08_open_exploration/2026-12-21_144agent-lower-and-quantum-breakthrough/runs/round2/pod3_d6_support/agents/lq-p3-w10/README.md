# lq-p3-w10 — Round-2 task-31: d6 M=1120 automorphism/translation-orbit augmentation

**Agent:** `lq-p3-w10` (Pod 3, reallocated to d6 support)  
**Tree/task:** `tree-cf3b9aaf4be9b9c1`, tasks `lq-pod3,lq-reallocate`, shared `task-31`.  
**Write scope:** only this directory. Base witness read from
`../../common/base/witness_d6_M1120.json` (sha256
`ed86c4fe3ea3b2ee437cb751a7b29ff1e4a81c7c68de8c4c1891deaff4ffa0d7`, M=1120).
No writes outside this directory; no subagents, installs, GPU, git, caches.

## Result

**Best verified M remains 1120. No augmentation S ∪ T(S) found a larger
independent set, and no new witness >1120 was produced.**

Method: for an automorphism `T` of `C7^6` (affine monomial: coordinate
permutation × sign flips × translation), `S` and `T(S)` are both independent.
Every conflict in `S ∪ T(S)` is between `S\T(S)` and `T(S)\S` (overlap points
are isolated), so the induced conflict graph is bipartite. By König's
theorem the exact maximum independent subset of the union has size
`|U| - maximum_matching = 1120 + deficiency`, where
`deficiency = k - match_size` and `k = |S\T(S)|`.  We computed this exact
maximum (not a heuristic) for every tested `T` using a precomputed
closed-neighbourhood lookup of S (816,480 pairs) and SciPy exact maximum
bipartite matching.

### 1. All 117,649 translations of Z7^6 — exhaustive

Every translation `t ∈ Z7^6` was tested (`117649/117649`), exact maximum
matching size equals `k` for every translation; **maximum deficiency 0**, so
`max_T |MIS(S ∪ (S+t))| = 1120`. Elapsed 392.9 s on 8 worker processes.
No translation augmentation improves M=1120.

### 2. Coordinate permutations, sign flips, affine monomial sample

Inside `D14^6 × S6`:

| family | checked | max deficiency | max union MIS |
|---|---:|---:|---:|
| all coordinate permutations `S6` (t=0, sign +) | 720 (exhaustive) | 0 | 1120 |
| all sign flips `{±1}^6` (t=0, identity perm) | 64 (exhaustive) | 0 | 1120 |
| random full affine monomial elements, seed 20261221 | 2,000 (sample) | 0 | 1120 |
| translations (above) | 117,649 (exhaustive) | 0 | 1120 |

Every tested `T` has perfect cross-matching and therefore union MIS exactly
1120. The random affine sample is a sample, not an exhaustive proof over the
whole group `14^6·720`.

### 3. Boundary / private-blocker single-vertex release — exact

The base S is maximal: **0 uncovered vertices** of Z7^6 (every vertex is in
the closed neighbourhood of at least one codeword). Blocker counts range
`1..19`; `1358` vertices are covered exactly once. Private sets
`P_s = {y ∈ N[s] : blocker_count(y)=1}` have size `1..3` (mean 1.2125;
234 of size ≥2), and **every private set is a pairwise-conflicting clique**.
Hence removing one codeword `s` can add at most one vertex; max addable = 1,
net gain = 0. **No single-point release / private-blocker augmentation
improves 1120.**

## Verification / shared verifier

The base M=1120 witness was independently run through the campaign shared
verifier:

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  checks/verify_lower_and_quantum.py \
  --witness runs/round2/pod3_d6_support/common/base/witness_d6_M1120.json
```

Report saved as `base_shared_verifier.json` (`ok: true`, accepted). No new
witness exists to verify. M=1120 is intermediate only (baseline threshold
`M >= 1198`); no global optimality claim is made.

## Files

* `orbit_augment.py` — deterministic exact union-MIS engine via bipartite
  matching, symmetry/private stages, materialized-witness verifier/recovery.
* `orbit_augment_report.json` — full exact results and timings.
* `orbit_augment_output.txt` — captured summary output.
* `base_shared_verifier.json` — shared verifier report for base M=1120.
* `submission.json` — submission record.
* `README.md` — this report.

## Exact limits / blockers

* Exhaustive: all translations `Z7^6`; all coordinate permutations `S6`;
  all sign flips; all single-codeword private releases.
* Sampled only: 2,000 affine monomial elements with translations+signs+perm
  (`D14^6×S6`); full group is huge (`14^6·720`). Multi-transform unions
  (three or more copies) and pair releases were not run.
* Best M remains **1120**; no baseline move. A valid M>1120 from this
  orbit-augmentation track was not found.
