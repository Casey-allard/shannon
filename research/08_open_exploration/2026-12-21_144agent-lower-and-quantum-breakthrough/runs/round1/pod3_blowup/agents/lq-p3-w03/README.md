# lq-p3-w03 — twisted strong-product glueings (twists, multipliers, union glueings, conditional swaps)

Pod 3 (composition/blow-up/asymptotic lift engine), Round 1.
Timeline tree `tree-cf3b9aaf4be9b9c1`; tasks `lq-pod3`; shared task `task-24`.
Agent `lq-p3-w03`. All writes are inside this agent directory only.

## Outcome (one paragraph)

No baseline-beating witness was found. Every strong-power automorphism of
`C7^{⊠d}` is an isometry, so automorphism twists preserve cardinality exactly.
Every non-automorphism diagonal multiplier pattern on the d=4 seed (1288/1296
killed) and d=5 seed (7744/7776 killed) produces an explicit conflicting pair;
the only survivors are the `2^d` sign patterns (`a_j ∈ {1,6}`), i.e. the
automorphisms. Mixed twists `C={(a,g_a(b))}` with automorphism-valued `g_a`
are valid independent sets of exact size `|A||B|` (verified structurally and by
two exact methods on a materialised d=6 M=1080 example saved as a witness JSON).
Conditional non-automorphism maps can preserve independence on specially chosen
small factor sets (explicit survivor `B={(0,0),(2,0)}` under `x->(x0,2x1)`), but
`|C| ≤ |A||B|` always (equality iff every `g_a` is injective), so no size gain
is possible from conditional twists. Exact maximum independent sets of
`A ∪ g(A)` were computed by König bipartite matching for 2519 automorphisms at
d=4 and 501 at d=5 (including all d=4 translations and all d=4/d=5
coordinate permutations and sign patterns): `alpha(A ∪ g(A)) = |A|` in every
case, zero strict increases, zero matching deficit. Conditional coordinate
swaps preserve independence only after duplicate collapse (d4 M=8764, d5
M=101073, both below their plain products and below baseline) or exhibit exact
conflicts. Best exact sizes: d4=108, d5=367, d6=1080 (mixed twist), d8=8764
(degenerate conditional swap), d8=11664 (mixed twist), d9=39636, d10=134689
or 101073; none beats the certified baseline.

## Files

| file | purpose |
|---|---|
| `twist_common.py` | exact Z7 arithmetic, seed parser, two independent exact independence checkers, D14^d ⋊ S_d automorphism implementation, SHA-256, exact baseline comparison |
| `twist_automorphisms.py` / `automorphism_results.json` | Task 1: group definition/order, closure/inverse checks, isometry tests on d4 and d5 seeds |
| `nonauto_multipliers.py` / `nonauto_results.json` / `kill_records_nonauto.json` | Task 2: non-automorphism multiplier falsifiers, exhaustive diagonal multiplier classification, mixed twists, conditional non-auto analysis |
| `union_search.py` / `union_search.json` | Task 3: exact `A ∪ g(A)` maximum independent sets via König/Hopcroft-Karp (self-tested against pure-Python Hopcroft-Karp) |
| `conditional_swaps.py` / `conditional_swaps.json` | Task 3b: conditional half-swaps, alternate interleavings, coordinate-pair swaps |
| `compact_generators.json` | `representation: compact_generator` records for valid non-materialised lifts (mixed twists d8/d9/d10, conditional half-swap d8/d10) |
| `witness_mixed_twist_d6_M1080.json` | explicit valid witness JSON (d=6 M=1080, not a record) |
| `verify_witness.py` / `verification_report.json` | standalone two-method verifier for witness JSON files |
| `run_output.log` | captured exact stdout of all scripts |

Witness `witness_mixed_twist_d6_M1080.json`: witness_id
`lq-p3-w03-conditional-automorphism-twist-d6-M1080-v1`; 1080 distinct points in
`[0,6]^6`; point-list SHA-256
`944d680ce8d6dbabba3113928f2de6a665f6bb62d17d9c58b388b25c165af72f`; file
SHA-256 `a51fbe66e63b535b0947828f8493d1569af057fbac0c69fea8d21e214f5e29fc`.
Exact beat-baseline test at d=6: `1080*10^96 < 32588407547461085^6` (threshold
1198), so `beats_baseline = false`. Both exact methods (big-integer occupancy
bitmask shift on `3^6-1` closed-neighbourhood offsets; direct pairwise cyclic
Chebyshev loop) return zero conflicts.

## Exact commands

All Python was run with the pinned interpreter and environment:

```bash
cd research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod3_blowup/agents/lq-p3-w03
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error twist_automorphisms.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error nonauto_multipliers.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error union_search.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error conditional_swaps.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_witness.py
```

No installs, no OR-Tools, no GPU, no git, no `__pycache__`/`.pyc` left in the
directory. Temporary exploratory snippets used stdin only (nothing persisted
outside this directory).

## Task 1 — strong-power automorphism group

`Aut(C7^{⊠d}) = D14^d ⋊ S_d` (wreath product `D14 wr S_d`), order `14^d · d!`.
An element is `(perm, signs, shifts)` with
`g(x)_j = signs[j]*x_{perm[j]} + shifts[j] mod 7`, `signs[j] ∈ {1,6=-1}`.
Orders computed: d=1:14, d=2:392, d=3:16464, d=4:921984, d=5:64538880.

Checks in `automorphism_results.json`:
- all 14 maps `x -> s x + b` are bijections of Z7 and preserve C7 adjacency for
  all 49 pairs (`all_14_maps_bijective_and_adjacency_preserving=true`);
- 300 sampled compositions/inverses across d=1..5 satisfy
  `apply(g1, apply(g2,x)) = apply(g1∘g2, x)` and `apply(g1, inverse(g1,x))=x`;
- adjacency preservation exhaustive on all 49×49 pairs of Z7^2 for 20 random
  automorphisms and sampled on d=5;
- seed images: d4 M=108 with 36 distinct automorphisms tested, d5 M=367 with
  18 tested; every image has size exactly M, is distinct, is independent by
  both exact methods, and applying the inverse recovers the seed. Isometry =>
  pure automorphism twists can never increase size.

## Task 2 — non-automorphism multipliers and twisted products

### 2.1 Explicit kills, seed d5 M=367 (`kill_records_nonauto.json`)

Single-coordinate maps `x_j -> a x_j + b`, a∈{2,3,4,5}, b∈0..6:
140/140 tested maps yield a conflict (all 5 coordinates × 4 multipliers × 7
shifts). The 35 tested automorphism maps `a=6` (b=0..6 × 5 coords) all remain
independent. Uniform maps `x -> a x + b·1` for a∈{2,3,4,5}, b∈0..6: 28/28
conflict; a=6 all independent. Canonical conflicting pairs (b=0, multiplier in
coordinate 0):

| a | original pair | image pair under x0->a·x0 | image cyclic distance vector |
|---:|---|---|---|
| 2 | `(0,0,1,0,4)`, `(3,0,1,1,3)` | `(0,0,1,0,4)`, `(6,0,1,1,3)` | `[1,0,0,1,1]` |
| 3 | `(0,0,1,0,4)`, `(2,0,1,1,5)` | `(0,0,1,0,4)`, `(6,0,1,1,5)` | `[1,0,0,1,1]` |
| 4 | `(0,0,1,0,4)`, `(2,0,1,1,5)` | `(0,0,1,0,4)`, `(1,0,1,1,5)` | `[1,0,0,1,1]` |
| 5 | `(0,0,1,0,4)`, `(3,0,1,1,3)` | `(0,0,1,0,4)`, `(1,0,1,1,3)` | `[1,0,0,1,1]` |

Each image pair has all coordinate cyclic distances ≤1, so it is an exact
conflict in `C7^{⊠5}`. Note that these maps leave coordinates 1..4 unchanged
and the original pair is separated only by coordinate 0 at cyclic distance 3
(for a=2,3) or 2 (for a=4,5); scaling maps that separation to distance 1.
`kill_records_nonauto.json` has all 140 single-coordinate kills, all uniform
kills, and exhaustive sample kills by non-auto multiplier set.

### 2.2 Exhaustive diagonal multiplier classification

Diagonal map `x -> (a_1 x_1,...,a_d x_d) + b` (shifts cancel in pairwise
differences). The conflict condition after mapping is
`a_j Δ_j mod 7 ∈ {0,1,6}` for all j. For each coordinate and multiplier the
allowed original differences are `S0={0,1,6}` (a∈{1,6}), `S1={0,3,4}`
(a∈{2,5}), `S2={0,2,5}` (a∈{3,4}). Using exact difference-vector bitsets
(666 unique difference vectors up to sign at d=4; 4402 at d=5):

| d | patterns tested | killed | survivors | survivors exactly `{1,6}^d`? |
|---:|---:|---:|---:|---|
| 4 | 1296 | 1280 | 16 | true |
| 5 | 7776 | 7744 | 32 | true |

Thus every multiplier pattern with any `a_j ∈ {2,3,4,5}` fails independence of
the seed; only sign patterns (automorphisms) survive. First 4 survivor patterns
were reconfirmed by both exact methods.

### 2.3 Mixed twists `C = {(a, g_a(b)) : a∈A, b∈B}`

Proof of validity (also in `nonauto_results.json.why`): for two distinct pairs
`(a,b) ≠ (a',b')`:
- if `a ≠ a'`: since `A` is independent, some A-coordinate has cyclic
  distance ≥2, so the concatenated points differ by ≥2 in that coordinate
  regardless of the B-block;
- if `a = a'`: then `b ≠ b'`; `g_a` is a strong-power automorphism (coordinate
  permutation plus `x -> ±x+b`), hence an isometry, so `g_a(b)` and `g_a(b')`
  are separated in the B-block.
Injectivity: first block recovers `a`; for fixed `a`, `g_a` is bijective, so
size is exactly `|A||B|`. `g_a` choice in the script: rotate B coordinates by
`sum(a) mod db`, sign `+1/-1` by parity of `a_0+k`, shift by
`sum_j (j+1)a_j + k mod 7`. All `g_a` parameters validated as
`perm` a bijection and `signs∈{1,6}`; first and last fiber rechecked by both
exact methods.

| factors | d | M=|A||B| | injective | beats baseline (threshold) |
|---|---:|---:|---|---|
| d4 seed × d2 M10 | 6 | 1080 | true | false (1198) — full two-method verified, saved witness |
| d4 seed × d4 seed | 8 | 11664 | true | false (12721) |
| d4 seed × d5 seed | 9 | 39636 | true | false (41455) |
| d5 seed × d5 seed | 10 | 134689 | true | false (135093) |

### 2.4 Conditional non-automorphism maps

- **Survivor exists for special B:** `B={(0,0),(2,0)}` in Z7^2 is independent;
  the non-automorphism map `x -> (x_0, 2 x_1)` sends it to `{(0,0),(2,0)}`
  (coordinate 1 is 0 for both points), still independent. Multiplier 2 is not
  ±1 (edge 0–1 of C7 maps to non-edge 0–2), so this is genuinely non-automorphism.
  Hence applying non-auto maps conditionally can preserve global independence
  when the fiber B is chosen specially.
- **On the seeds:** no diagonal multiplier pattern with any non-auto entry
  survives (section 2.2), so no conditional twist using such maps on a seed
  fiber preserves independence.
- **No size gain ever:** `C` is the image of `A×B` under `(a,b)->(a,g_a(b))`,
  so `|C| ≤ |A||B|`; equality iff every `g_a` is injective. Verified injectivity
  for all four mixed twists above (distinct count equals product). A
  non-injective conditional map (e.g. `x->0`) collapses duplicates
  (`108*10=1080` raw pairs give only 108 points), never exceeding the product.
  Therefore no conditional twist can yield `|C| > |A||B|`, and product sizes
  from the seeds are below the certified thresholds in every tested dimension.

## Task 3 — union glueings `A ∪ g(A)` (exact bipartite MIS)

Because `A` and `g(A)` are independent, the conflict graph on `U=A∪g(A)` is
bipartite with parts `B1=A\g(A)`, `B2=g(A)\A`; vertices in `A∩g(A)` are
isolated. By König, `alpha(U)=|U| - nu = 2M - t - nu`, where `t=|A∩g(A)|` and
`nu` is the maximum matching size. Strict growth over M occurs iff
`nu < M - t` (no matching saturating a side). `union_search.py` computes the
exact conflict matrix in numpy and `nu` via
`scipy.sparse.csgraph.maximum_bipartite_matching`, self-tested against an
independent pure-Python Hopcroft-Karp (8 random automorphisms per dimension,
all matching sizes equal).

| d | family | tested | max alpha(A∪g(A)) | strict >M | max nu deficit | t range | stabilizers |
|---:|---|---:|---:|---:|---:|---|---:|
| 4 | all nonzero translations | 2400 | 108 | 0 | 0 | 0..63 | 0 |
| 4 | all nonidentity sign patterns | 15 | 108 | 0 | 0 | 2..20 | 0 |
| 4 | all coordinate permutations | 24 | 108 | 0 | 0 | 3..108 | 1 (identity) |
| 4 | random sample full group | 80 | 108 | 0 | 0 | 0..14 | 0 |
| 5 | deterministic sample of translations (250 of 16806) | 250 | 367 | 0 | 0 | 0..123 | 0 |
| 5 | all nonidentity sign patterns | 31 | 367 | 0 | 0 | 4..54 | 0 |
| 5 | all coordinate permutations | 120 | 367 | 0 | 0 | 0..367 | 1 (identity) |
| 5 | random sample full group | 100 | 367 | 0 | 0 | 0..21 | 0 |

No union exceeded the seed size; `any_strict_increase=false`,
`any_baseline_beating_witness=false`; therefore no union witness JSON was
created (no independent set of size ≥368 in d5 or ≥113 in d4 found). In every
tested nontrivial union, `nu = M-t`, i.e. the bipartite conflict graph has a
perfect matching saturating B1/B2. Limitation from the Round-1 wrap-up order:
d5 translation enumeration is a deterministic sample of 250 out of 16806 (the
full d4 translation family and all sign/permutation families at both d are
exhaustive; random full-group samples are 80 at d4 and 100 at d5).

### 3b. Conditional swaps / interleavings between two factors (`conditional_swaps.json`)

A label-dependent coordinate permutation `sigma_a` applied to `a||b` defines
`C={sigma_a(a||b)}`. Fixed permutations are isometries; label-dependent ones
were tested exactly with a vectorised Z7 occupancy/shift test (and the small
d4 M=100 analogous instance also by both independent methods).

| rule | d | raw pairs | distinct size | independent exact? | note |
|---|---:|---:|---:|---|---|
| R1 half-swap by parity of sum(a), A=B=d4 seed | 8 | 11664 | 8764 | **true** | duplicates 2900=58·50; not baseline (<12721) |
| R2 same rule, A=d4, B=translation by (1,0,0,0) of A | 8 | 11664 | 11664 | **false** | exact conflict pair below |
| R3 alternate interleaving by parity, A=B=d4 seed | 8 | 11664 | 8764 | **true** | isometric image of R1 word set |
| R4 coordinate-pair swap iff a_j∈{0,1,2}, A=B=d4 seed | 8 | 11664 | 10699 | **false** | exact conflict pair below |
| R5 half-swap parity, A=B=d5 seed | 10 | 134689 | 101073 | true (collision theorem; collision count enumerated) | 191 even/176 odd; 33616=191·176 collisions; not baseline (<135093) |
| R6 half-swap parity, A=B=d2 M10 set | 4 | 100 | 76 | **true** by two methods | duplicates 24 |

Collision theorem for R1/R3/R5: for `A=B` independent and
`W(a,b)=a||b` if `h(a)=0` else `b||a`, two distinct words can conflict only if
`(a,b)` with `h(a)=0` and `(a',b')` with `h(a')=1` satisfy `a≈b'` and `b≈a'`;
independence of A forces `a=b'` and `b=a'`, so the two words are identical.
Hence distinct image words are independent, and collisions are exactly
unordered pairs with differing parity, count `n0*n1`.

Explicit R2 conflict (d=8):
`point_i=[2,0,2,6,1,0,0,5]`, `point_j=[1,6,2,6,0,0,0,5]`,
cyclic distance vector `[1,1,0,0,1,0,0,0]` (max 1).
Explicit R4 conflict (d=8):
`[6,0,4,3,3,2,5,2]` vs `[5,6,3,2,2,1,4,1]`, distance vector
`[1,1,1,1,1,1,1,1]` (max 1). Both are genuine conflicts in `C7^{⊠8}`.

## Honest status and lessons for Round 2

- All claims here are exact finite arithmetic / graph-theoretic computations,
  status `computer-assisted (exact arithmetic)`; non-automorphism multiplier
  families and conflicting conditional swaps are `refuted`/`killed` with
  explicit conflicting pairs. No proof-verified new all-d bound; no baseline
  movement.
- Product, mixed-twist, and automorphism-union glueings of the current seeds
  cannot beat the certified baseline: every seed has rate below
  `3.2588407547461085` (d4 108^(1/4)=3.2236, d5 367^(1/5)=3.2580), and
  automorphism union MIS never grew in 3020 exact union computations. The only
  promising finite route would be a union `A ∪ g(A)` with matching deficiency
  `nu < M-t` at a new larger record, or new Pod 1/2 records whose dimensions
  compose to a product above the d-threshold (e.g. d5×d5 gives d10 M134689,
  just 404 below threshold 135093; a d10 factor pair near records could cross).
- d4 1296 and d5 7776 exhaustive multiplier patterns and explicit kills give a clean
  general falsifier: a coordinatewise affine map with any non-unit multiplier
  is not an isometry; only `a∈{1,6}` (plus coordinate permutation and shifts)
  belongs to the automorphism group preserving strong-product adjacency.
- The saved valid witness is a non-record control (d6 M1080 < 1198); it should
  not be reported as a lower-bound improvement.
