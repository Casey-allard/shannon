# qd-p6-w11 — independent discrete $Z_7^d$ zero-conflict checker

Pod 6 (independent adversarial auditor), worker `qd-p6-w11`, Round 1.
This directory is self-contained; no Pod 1–5 Round-1 output was read.

## Status

**Completed — all independent checks pass; no discrepancy against the pinned
verifier was found.** One wording issue in the assignment's parenthetical
definition of method B is documented below: the pinned verifier (and the
seeds' meaningful code property) requires cyclic Chebyshev distance
$D_\infty \ge 2$ for zero-conflict, not merely $D_\infty \ge 1$/distinctness.
I implemented the pinned verifier semantics and separately quantified the
literal-wording mismatch.

## Exact semantics used

For points $a,b\in\{0,\ldots,6\}^d$,
$$
D_\infty(a,b)=\max_{0\le k<d}\min(|a_k-b_k|,\;7-|a_k-b_k|).
$$

- A pair **conflicts** iff $D_\infty(a,b)\le 1$ (every coordinate is equal or
  cyclically adjacent mod 7). Duplicate points conflict ($D_\infty=0$).
- A code is **zero-conflict** iff every pair of distinct point indices has
  $D_\infty\ge 2$.
- This is independence in the strong product $C_7^{\boxtimes d}$ and matches
  the pinned verifier:
  - `checks/verify_lower_and_quantum.py` lines 372–398
    (`conflict_bigint_bitmask`): union of occupancy bits shifted by all nonzero
    difference symbols in $\{-1,0,+1\}^d$; a conflict exists iff the union
    intersects occupancy.
  - lines 548–585 (`conflict_direct_cyclic`): `bad = np.all(diff <= 1, axis=1)`
    after cyclically folding each coordinate difference to
    `min(abs(delta), 7-abs(delta))`. The verifier rejects `[[0],[1]]` and
    accepts `[[0],[2],[4]]`.

## Important discrepancy: assignment wording vs pinned verifier semantics

The assignment described method B as
`d_inf = max_k min(|a_k-b_k|, 7-|a_k-b_k|) >= 1 i.e. not all coordinates
equal/same mod 7`. Taken literally, `d_inf >= 1` only forbids duplicate
points; it would make every distinct-point subset zero-conflict (and the
d5 M=367 seed vacuous; the maximum would be $7^d$ rather than
$\alpha(C_7^{\boxtimes d})$).

Evidence from this audit:

- The pinned verifier rejects the 2-point d=1 witness `points=[[0],[1]]`
  (`status=rejected`, `conflict_direct_cyclic` pair `[0,1]`,
  `conflict_bigint_bitmask` conflict true, `methods_agree` true). Captured in
  `outputs/verifier_random_small_codes.json` under id
  `struct_literal_counterexample_0_1_d1`.
- It accepts `[[0],[2],[4]]` in d=1 (`status=verified`), which has
  $D_\infty\ge 2$ and is a maximum independent set of $C_7$.
- On all $2^7=128$ subsets of $Z_7^1$: under the pinned semantics exactly
  29 subsets are zero-conflict (the independent sets of $C_7$: 1 empty, 7
  singletons, 14 nonadjacent pairs, 7 nonadjacent triples); the literal
  `D_inf >= 1`/distinctness reading would accept all 128, i.e. **99 false
  passes**.

**Conclusion:** the correct zero-conflict threshold is $D_\infty\ge 2$
(equivalently: conflict iff all coordinates are within cyclic distance 1;
zero-conflict iff no pair is equal-or-adjacent in every coordinate). No
wrong verdict was found in the pinned verifier; the parenthetical in the
assignment is the only wording/semantics discrepancy. Suggested corrected
wording: `D_inf >= 2, i.e. it is not the case that every coordinate is
equal or cyclically adjacent mod 7`.

## Independent implementations

`independent_z7_checker.py` imports only `itertools`, `time`, `typing`
(and `numpy` lazily for the spatial hash accelerator). It does not import or
call the pinned verifier. Exact Python integers are used for all verdicts.

### Method A — big-integer occupancy bitmask over difference symbols

`conflict_bigint_difference_shifts(points, d)`:

1. Encode each cell $x$ by the base-7 index $\sum_k x_k 7^k$; set bit `idx(x)`
   in a Python `int` built from a `bytearray` (exact, no floats).
2. A nonzero **difference symbol class** is any
   $\delta\in\{-1,0,+1\}^d\setminus\{0\}$ mod 7. A conflict exists iff for
   some occupied cell $x$ and some nonzero $\delta$, cell $x+\delta$ is also
   occupied, i.e. `(B & S) != 0` where
   $S=\bigcup_{\delta\ne 0}\mathrm{rotate}(B,\delta)$.
3. Rather than enumerating $3^d-1$ vectors, $S$ is built coordinate by
   coordinate: `T = S | B`; shift `T` cyclically by +1 and by -1 in digit $k$
   with exact big-int masks for digit 6/0 wrap-around; `S |= plus | minus`.
   After d coordinates `S` is the union over all nonzero delta classes.
4. Duplicates are detected while setting occupancy bits (same cell twice);
   they are returned as a conflict pair with witness $D_\infty=0$. If
   `B & S != 0`, a concrete conflicting pair is located for diagnostics.

Memory/time scale with $7^d$ bits (d=10 is ~33.7 MiB per big integer and
runs in seconds to tens of seconds on this loaded host). For d > 10,
`check_code` automatically uses the index-symbol variant below instead of
allocating $7^d$ bits; validator schema only allows d ≤ 16.

`conflict_bigint_index_symbols(points, d)` is a third exact implementation
and supports all d: for each coordinate k and symbol v,
`masks[k][v]` is a big-int bitset over point indices with $p_j[k]=v$. For each
point j, intersect over coordinates the union of masks for symbols
$v-1,v,v+1\pmod 7$; the resulting bitset is exactly the set of points
conflicting with j. This scales with $M$ rather than $7^d$. It was also run
on all four seeds, including d10 M=134705.

### Method B — direct coordinate cyclic distances

`conflict_direct_pairwise(points, d)` is the literal definition: double loop
over all $i<j$, compute
$D_\infty(a,b)=\max_k\min(|a_k-b_k|,7-|a_k-b_k|)$ directly, conflict iff
$D_\infty\le 1$; returns the first conflicting pair and its exact distance.

`conflict_direct_fast(points, d)` is the scalable direct cyclic-distance
check used for large seeds: spatial-hash buckets on the first k coordinates
(k chosen by a small deterministic cost model, up to min(d,7)); for each
point only the $3^k$ neighbour bucket keys (cyclic ±1 in those k coordinates)
are inspected; every candidate is then tested with exact direct cyclic
coordinate differences `abs(delta) in {0,1,6}` on the remaining coordinates.
No bitmask over cells or point indices is used. It reports (i,j) and exact
$D_\infty$. The `check_code` dispatcher uses pairwise for M ≤ 256 and the
spatial hash for larger M; tests also compare both direct variants directly.

## Verification results

All runs used `CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1`, pinned
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, no installs, no git.
Full machine-readable results are in `outputs/independent_tests.json`
(captured run log `outputs/independent_tests.log`).

### Exhaustive small tests (d=1, d=2)

- **d=1:** all $2^7=128$ subsets of $Z_7^1$; all four methods agree on every
  subset: **29 zero-conflict / 99 conflict**; zero-conflict counts by
  cardinality 0..3 = `{0:1, 1:7, 2:14, 3:7}`.
- **d=2:** exhaustively **all 231,526 subsets of cardinality ≤4** across all
  49 cells (1 + 49 + 1,176 + 18,424 + 211,876 subsets); methods A_grid,
  A_index and direct pairwise agree on every one: **74,971 zero-conflict /
  156,555 conflict**; zero counts by size 0..4 =
  `{0:1, 1:49, 2:980, 3:10388, 4:63553}` (size-2 sanity: 1176 pairs − 196
  adjacency pairs = 980).
- **d=2 additional large-cardinality exhaustive family:** all $2^{16}=65,536$
  subsets of the contiguous 4×4 window `{0,1,2,3}^2`; all methods agree:
  **314 zero-conflict / 65,222 conflict** (zero by cardinality: 0..4 =
  `{0:1, 1:16, 2:78, 3:140, 4:79}`, sizes ≥5 zero-conflict count 0 in this
  window).
- A full enumeration of all $2^{49}$ subsets of $Z_7^2$ is infeasible; the two
  stated d=2 families are exhaustive within themselves and are the complete
  d=2 coverage claimed here.

### Random/structured independent tests

- Random small codes: **960 trials**, d=1..6, M=0..26, including duplicates
  and conflicts; 679 conflict / 281 zero-conflict; A_grid, A_index,
  B_pairwise and B_fast agree on all 960.
- Random greedy zero-conflict codes: **48 trials**, d=1..4 (12 per d; 12
  randomized greedy runs each produced sizes: d1 3; d2 8–9; d3 26–29;
  d4 78–85); all zero-conflict and all methods agree, including exact
  returned `conflict=False`.
- Random medium codes (exercises the numpy spatial-hash path and A_index):
  d=3..8, M=300..800, 6 cases; all methods agree (all six happened to contain
  a conflict; zero-conflict large-C path is covered by the seeds).
- 11 structured edge cases: d1 linear 0↔1 and cyclic 0↔6 wrap conflicts,
  duplicate points (D_inf=0), d2 corner wrap [0,0]↔[6,6], [0,0]↔[1,1],
  diagonal-valid and one-coordinate-gap-2 non-conflicts, d3 mixed-coordinate
  wraps/duplicates; all pass with explicit witness distance/diagnostics.

### Campaign seeds (read-only)

Seed originals under `seeds/` were read-only; d5/d8 text seeds were converted
losslessly to `discrete_z7` witness wrappers in `seed_witnesses/` (hashes of
both original and wrapper are recorded in `outputs/independent_tests.json`).
All three independent methods report zero conflict on all four seeds:

| seed | d | M | original seed sha256 | A_grid | A_index | B_fast | zero-conflict |
|---|---:|---:|---|---|---|---|---|
| `seeds/d5_M367.txt` | 5 | 367 | `d10f43a2…a1837d0` | False | False | False | True |
| `seeds/d6_M1120.json` | 6 | 1120 | `ed86c4fe…4ffa0d7` | False | False | False | True |
| `seeds/d8_M12143.txt` | 8 | 12143 | `79e5decb…542aa59` | False | False | False | True |
| `seeds/d10_M134705.json` | 10 | 134705 | `c44357cb…c1027b` (matches `PRIOR_STATE.md`) | False | False | False | True |

Full SHA-256 values and measured timings are in
`outputs/independent_tests.json` and `outputs/verifier_crosscheck.json`.
On the loaded 144-agent host, the d10 timings in the final captured run were
A_grid ≈13.2 s, A_index ≈88.6 s, B_fast ≈44.6 s; verdicts are exact and
deterministic, timings vary with host load. (An earlier less-loaded run:
A_grid 9.77 s, A_index 36.89 s, B_fast 23.72 s.)

### Cross-check against the pinned verifier

Pinned verifier:
`checks/verify_lower_and_quantum.py` v1.1.0, sha256
`da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`.
Its deterministic selftest was run: **64/64 passed**
(`outputs/verifier_selftest.txt`).

- **Seeds:** pinned verifier `--witness` accepted all four wrappers as
  `status=verified`, `accepted=true`, `ok=true`; its two methods both
  reported no conflict and agreed; our independent verdicts agree 4/4.
  Captured raw outputs: `outputs/verifier_d5_M367.json`,
  `outputs/verifier_d6_M1120.json`, `outputs/verifier_d8_M12143.json`,
  `outputs/verifier_d10_M134705.json` (plus `.time` files).
- **Random/structured small witnesses:** generated deterministically (44
  schema-valid `discrete_z7` witnesses under `random_witnesses/`, manifest
  `random_witnesses/MANIFEST.json`): 24 arbitrary distinct random subsets
  d=1..6, 12 random greedy zero-conflict codes d=1..6, and 8 structured edge
  cases including the literal counterexample. Pinned verifier result:
  **19 accepted (zero-conflict), 25 rejected (conflict), 0 mismatches**
  against our independent verdicts; all independent methods agreed on all 44.
  Raw verifier JSON: `outputs/verifier_random_small_codes.json`; per-case
  comparison: `outputs/verifier_crosscheck.json`.

**Discrepancies found vs pinned verifier: none.** All seed, random, and
structured comparisons agree exactly.

## Files

- `independent_z7_checker.py` — independent methods A_grid, A_index, B_pairwise,
  B_fast and unified `check_code` (no verifier imports).
- `run_independent_tests.py` — deterministic exhaustive/random/structured/seed
  test driver; writes `outputs/independent_tests.json` and prints summary.
- `crosscheck_with_pinned_verifier.py` — generates random/structured
  witnesses, invokes pinned verifier as subprocess, compares verdicts for
  those and seeds; writes `outputs/verifier_crosscheck.json` and raw verifier
  captures. Use `--rerun-seeds` to re-execute verifier on all four seeds
  instead of reusing captured seed outputs.
- `make_seed_witnesses.py` — read-only conversion of d5/d8 seed text and
  d6/d10 seed JSON into schema-valid witness wrappers under `seed_witnesses/`.
- `outputs/` — captured JSON/log/time evidence and `verifier_schema.json`.
- `seed_witnesses/` — lossless wrappers for the four campaign seeds.
- `random_witnesses/` — 44 deterministic cross-check witnesses + `MANIFEST.json`.
- `submission.json` — machine-readable summary, hashes, and reproduction
  commands.

## Reproduce

Run from this directory with the pinned interpreter; writes only inside
this directory:

```bash
AG="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod6_audit/agents/qd-p6-w11"
CAMPAIGN="/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
cd "$AG"
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error make_seed_witnesses.py
$PY -B -W error run_independent_tests.py
$PY -B -W error crosscheck_with_pinned_verifier.py --rerun-seeds
$PY -B -W error build_submission.py
```

Optional verifier selftest (run from campaign root; capture into this
directory):

```bash
cd "$CAMPAIGN"
$PY -B -W error checks/verify_lower_and_quantum.py --selftest \
  > "$AG/outputs/verifier_selftest.txt"
```

## Honest scope / limitations

- This worker's assignment is the independent discrete $Z_7^d$ zero-conflict
  checker plus verifier cross-check. It is not the Pod-6 rational Farkas
  verifier, nor a Lean/POVM audit; those are separate Pod-6 workers.
- The d=2 exhaustive claim is exactly for all subsets of cardinality ≤4 and
  all subsets of the 4×4 window; all $2^{49}$ subsets were not enumerated.
- `conflict_bigint_difference_shifts` is a grid bitmask scaling like $7^d$
  bits and is used for d≤10 (the campaign seeds and random tests here);
  `check_code` switches to the index bitmask for d>10. No verdict relies on
  floating point. The fast direct path uses exact `int64` numpy arithmetic
  for small coordinate differences only.
- Timing values depend on host load from the concurrent 144-agent campaign;
  verdicts and hashes are deterministic.
