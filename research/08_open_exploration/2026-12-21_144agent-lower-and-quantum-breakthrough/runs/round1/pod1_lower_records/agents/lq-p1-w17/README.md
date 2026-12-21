# lq-p1-w17 — d=8 large-neighbourhood search from the M=12143 seed (Pod 1, Round 1)

Agent: `lq-p1-w17` (direct worker; Pod 1 `pod1_lower_records`).
Assignment: d=8 LNS / tabu from the read-only seed `seeds/d8_M12143.txt`
(12143 integer points in `Z_7^8`, sha256 `79e5decb5fe82755544db83093f5d57a28025e575aaaf2beea0f4b660542aa59`).

## Headline (honest)

- **Best exactly verified M at d=8: 12143 — equals the starting seed. No set of size > 12143 was found.**
  The re-verified witness is `witness_d8_M12143_baseline_reverified.json`
  (sha256 `e6f3080976cdf6458d7372b34f629974af54ef7639588fccb2cf50921aef11bc`).
  This is **NOT a new integer record and NOT a certified lower-bound improvement**:
  it is the campaign baseline seed, and `12143 < 12721` (the minimal d=8 size
  beating the certified baseline `3.2588407547461085`; `12143^(1/8) ≈ 3.23997`).
- **Exact negative result (complete):** an exhaustive exact gain scan over
  *every* `R = C(p)` that occurs as the exact conflict set of a non-occupied
  candidate `p` with `forb(p) <= 5` (358,880 distinct R-sets; 1866/32793/70961/121162/132098
  for r=1..5) proves `MIS(F_R) = |R|` for all of them. Hence **the seed admits
  no improving "star exchange" of order r <= 5** (remove the <=5 blockers of a
  candidate and re-pack the freed pool). Max gain = 0 everywhere.
- **Incomplete / blocker:** the session was interrupted by a harness restart.
  The planned LNS/tabu loop was not completed; an r=6 star scan had started
  but produced no r=6 result before it was killed (only its partial stdout
  remains in `work/star_gain_scan_T6_r6.out`). Nothing beyond r<=5 star
  exchanges is claimed. The interrupted r=6 scan is **not** a negative result.

All scripts were run with the pinned interpreter and environment lock:

```bash
TMPDIR=/tmp CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script.py>
```

## Files

| file | role |
|---|---|
| `z7lib.py` | library: seed loader, big-endian base-7 encode/decode, exact dense forbidden-count builder (separable 3-point cyclic rolling sums, uint16), fast flat-index neighbourhoods `Nbr` (6561 offsets), exact MIS branch & bound |
| `analyze_seed.py` | seed diagnostics: exact `forb` histogram, independence check, exclusive-candidate counts, `np.ix_` benchmark |
| `bench_neighborhoods.py` | benchmark + correctness of the flat-index neighbourhood representation |
| `small_exchange_scan.py` | **superseded weaker diagnostic** (T=5): MIS of the extras `X_R` alone against `r+1`; does *not* test gain moves that keep some R-points. Kept for provenance only |
| `star_gain_exact.py` | **the corrected exhaustive star-exchange gain scan** (T=5): exact `max_{X' indep} (|X'| - |N_R(X')|)` via branch & bound for every `R = C(p)`, `|R|<=5` |
| `star_gain_scan.py` | larger-r generalisation (same gain B&B, T = rmax parameter); T=6 r=6 run was interrupted before any r=6 result |
| `make_witness.py` | materialises the re-verified baseline seed as a `WITNESS_FORMAT.md` witness + SHA-256 sidecar (no search) |
| `verify_witness.py` | independent two-method exact verifier (below) |
| `work/analyze_seed.out`, `work/seed_diagnostics.json` | captured seed diagnostics |
| `work/bench_neighborhoods.out` | captured benchmark output |
| `work/small_exchange_scan_T5.out`, `work/small_exchange_scan_T5.json` | superseded weaker diagnostic output |
| `work/star_gain_exact_T5.out`, `work/star_gain_exact_T5.json` | **corrected exhaustive r<=5 negative** (captured output) |
| `work/star_gain_scan_T6_r6.out` | partial stdout of the interrupted r=6 scan (no result) |
| `work/make_witness.out` | witness materialisation log |
| `work/verify_baseline_witness.out` | captured two-method verification output (PASS, EXIT=0) |
| `work/verify_baseline_witness_v1_buggy.out` | provenance only: first verifier draft with an invalid closed-neighbourhood-disjointness test (spurious FAIL, superseded) |
| `witness_d8_M12143_baseline_reverified.json` | explicit 12143 integer points (re-verified baseline, not new) |
| `witness_d8_M12143_baseline_reverified.sha256` | SHA-256 sidecar |
| `submission.json` | machine-readable submission |

## Data structures and diagnostics (exact integer arithmetic)

Grid `Z_7^8` (`7^8 = 5,764,801`) is one flat `uint16` array `forb[p] = |S ∩ N[p]|`
with `N[p] = p + {-1,0,1}^8` (cyclic, 6561 points). `S` is independent iff
`forb[x] == 1` for every `x in S`. `forb` is built exactly by 8 separable
3-point cyclic rolling sums (`build_forb_idx`, ~0.4–0.8 s).

Seed diagnostics (`work/seed_diagnostics.json`):

- `forb[occupied] == 1` for all 12143 points (seed independent).
- `forb` histogram: `forb=0: 0` (seed is maximal), `1: 14337`, `2: 41279`,
  `3: 87152`, `4: 143882`, `5: 152770`, `6: 302259`, `7: 165894`,
  `8: 359136`, `9: 213968`, `10: 426251`, ... ; **max forb = 55**.
- Non-occupied points with `forb=1` ("exclusive candidates"): `14337 - 12143 = 2194`.
  Per occupied x, exclusive counts: `1: 10277`, `2: 1540`, `3: 324`, `4: 2`
  (so 326 x have >=2 exclusives, but no compatible pair — see below).
- Coordinate slice counts (0..6) are strongly non-uniform, e.g.
  coord 0: `[1817, 1492, 2178, 1492, 2178, 1492, 1494]`;
  coord 2: `[1502, 2168, 1510, 2142, 1502, 1817, 1502]`.
- Performance: `np.ix_` 8-D neighbourhood update = 2875 µs/op → unusable; flat
  index neighbourhoods (`Nbr`) + `forb[nf] -= 1` = **92.6 µs/op** (10,797 ops/s),
  gather sum 116.3 µs/op, full rebuild via flat nbrs 1.73 s. `Nbr` verified
  against brute-force `(c+delta) mod 7` decoding on 200 random points.

## Exhaustive negative: no improving star exchange for r <= 5

For `R ⊆ S`, the candidates that may enter after removing `R` are
`F_R = {p not in S : C(p) := S ∩ N[p] ⊆ R}`. Writing `R = C(p)` for a
candidate with `|R| = r`, `F_R = R ∪ X_R` with `X_R` the non-occupied
candidates whose conflict set is contained in `R`. Since `R` is independent,
`MIS(F_R) = r + max_{X' ⊆ X_R independent} (|X'| − |N_R(X')|)`: a gain move
needs `|X'| > |N_R(X')|`. `star_gain_exact.py` computes this max gain exactly
by branch and bound over `X_R` for every distinct `R = C(p)` arising from a
non-occupied `p` with `forb(p) <= 5`. This enumeration is complete for
improving star moves with `R = C(p)`, `|R| <= 5`, because any inserted `q` in
such a move has `C(q) ⊆ R`, hence `|C(q)| <= 5`, so it is in the collected pool.

Result (`work/star_gain_exact_T5.out` / `.json`):

| r | distinct R=C(p) | max |X_R| | best gain | R-sets with gain>0 |
|---:|---:|---:|---:|---:|
| 1 | 1,866 | 3 | 0 | 0 |
| 2 | 32,793 | 8 | 0 | 0 |
| 3 | 70,961 | 16 | 0 | 0 |
| 4 | 121,162 | 24 | 0 | 0 |
| 5 | 132,098 | 32 | 0 | 0 |

`no improving star exchange for r <= 5` (pool size 427,277 non-occupied
candidates with forb<=5; 358,880 distinct conflict sets; 113.9 s total).

Scope of this negative: it rules out only moves whose removed set is exactly
one candidate's conflict set `C(p)` with `|R| <= 5`. It does **not** rule out
`R` of size >= 6, nor unions `R` not equal to any single `C(p)`.

The earlier `small_exchange_scan.py` (T=5) output is a weaker diagnostic: it
only checked `MIS(X_R) >= r+1` over the extras *without* retaining compatible
R-points (its JSON key `max_MIS_size` is therefore not `MIS(F_R)`). Its
conclusion "improved: false" is consistent with, but strictly weaker than, the
corrected gain scan above; it is superseded.

## Witness and two-method exact verification

`make_witness.py` re-materialises the read-only seed as
`witness_d8_M12143_baseline_reverified.json` (canonical sorted order, 12143
points, `kind: discrete_z7`, `d: 8`) and writes its SHA-256 sidecar. This is the
only witness produced; it is the baseline seed, **not** a new record.

`verify_witness.py` performs two independent exact checks:

1. **Big-integer bitmasks (row-level, `Z_7^4` × `Z_7^4` split).** With
   `a = (x_0..x_3)`, `b = (x_4..x_7)`, each prefix row `a` is a 2401-bit Python
   integer `B[a]` whose bit `b` is set iff `(a,b)` is occupied; each suffix `b`
   has a precomputed 2401-bit integer `Nmask4[b]` (its 81-point closed
   4-coordinate neighbourhood). Two points conflict iff `a' ∈ N4(a)` and
   `b' ∈ N4(b)`, so for every occupied `x=(a,b)`
   `conf_count(x) = Σ_{a'∈N4(a)} popcount(Nmask4[b] & B[a'])` is the exact
   number of occupied points in `x`'s closed 8-coordinate neighbourhood.
   Independence requires `conf_count(x) == 1` for all `x` and
   `Σ_x conf_count(x) == M`. Captured: `total_closed_nbhd_inclusions=12143`,
   `expected=12143`, `bad_points=0` (1.2 s).
2. **Direct cyclic-coordinate / Chebyshev test.** For all `M(M−1)/2`
   unordered pairs, exact integer per-coordinate cyclic distance
   `min(|Δ|, 7−|Δ|)`; conflict iff all 8 distances are <= 1. Requires 0
   conflicting pairs and `min_pairs max_j dist >= 2`. Captured:
   `pairs=73720153`, `conflicting_pairs=0`, `min_over_pairs(max_j dist)=2`
   (40.6 s).

Captured result: `work/verify_baseline_witness.out` — format checks PASS,
method 1 PASS, method 2 PASS, `VERDICT: PASS`, `EXIT=0`, SHA-256 printed.
Format checks (kind, shape, `claimed_M == len(points)`, coordinates in
`[0,6]`, distinctness) are also run.

Note for provenance: a first verifier draft (`work/verify_baseline_witness_v1_buggy.out`)
tested pairwise disjointness of *closed* 3^8 neighbourhoods as big integers;
that is invalid because closed neighbourhoods of non-conflicting points can
overlap (coordinate distance exactly 2 gives a shared neighbour), so it
reported a spurious FAIL. It was replaced by the correct row-level bitmask
method above (equivalently one could use the pairwise-disjoint half-open cubes
`x+{0,1}^8`).

The certification statement is exact: `M=12143 < 12721`, with
`12721 = floor(3.2588407547461085^8) + 1`-type threshold from `TARGETS.md`;
`verify_witness.py` compares `M * 10^(16*8) > 32588407547461085^8` in exact
Python integers and reports `beats certified baseline: False`.

## Closed-bucket check

This is a constructive lower-bound exercise (explicit 0-conflict integer sets);
it does not propose or revive any classical upper-bound engine. No bucket 1–37
mechanism, no `POD1C`, no `T4-SHEARER-TC-1118`, and no `P3^⊠d` variance floor
is used. Closest bucket by topic is 19 (cube hole-counting / parity defect),
which is an upper-bound/hole-counting argument and is not used here.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod1_lower_records/agents/lq-p1-w17
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error make_witness.py
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py witness_d8_M12143_baseline_reverified.json
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error analyze_seed.py
TMPDIR=/tmp env CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error star_gain_exact.py 5
```

## Falsifier

Any explicit `Z_7^8` witness with `M >= 12144` that passes an independent exact
two-method 0-conflict check would show that this seed is improvable beyond
12143 (and would supersede the "no improvement found" statement, though not
the exact r<=5 star-exchange negative for the seed). The negative itself is
falsified by any `R = C(p)`, `|R| <= 5`, with an independent `X' ⊆ X_R`
satisfying `|X'| > |N_R(X')|`.

## Remaining work / blockers

- Session interruption (harness restart) prevented completion of the assigned
  LNS/tabu search; no LNS/tabu result is claimed.
- r=6+ star exchanges and general `R` (windows, unions) are open.
- `work/star_gain_scan_T6_r6.out` contains only 3 initial log lines from the
  killed process; it is not evidence of anything beyond setup.
