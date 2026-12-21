# Round 2 — Exact value of the C7 subspace-dimension constant

**Agent:** `qd-p1-w19` (Pod 1 Gap Lemma sub-track, Round 2, task-41)  
**Tree:** `tree-a7e8c2de89848c9d`; parent `qd-pod1`  
**Write scope:** only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w19/`

## Main theorem (sharp, solved)

Let `f(d)` be the maximum of `sum_i dim V_i` over all finite families of
subspaces `R_i^b <= C^d` (messages `i`, cyclic columns `b in Z_7`) satisfying

`R_i^b ⟂ R_j^{b'}  whenever  i != j  and  |b-b'|_cyc <= 1`,

with `V_i = sum_{b in Z_7} R_i^b`.

> **Theorem.** For every `d >= 1`,
>
> `f(d) = floor(7d / 2)`.
>
> In particular `f(4) = 14`, `f(5) = 17`, `f(6) = 21`, `f(7) = 24`, `f(8) = 28`.
> The Round-1 lower bounds `f(d) >= 3d` and `>= 3d+1` were not sharp.

This is proved by a matching upper bound (below) plus exact integer
constructions for `d = 1,2,3,4` and orthogonal direct sums for all larger `d`.
Consequently the `Sigma dim V_i <= 3d` lemma is maximally false in the sharp
sense; the exact sharp constant is `floor(7d/2)`.

## 1. Upper bound: `f(d) <= floor(7d/2)`

### Lemma 1 (dual cycle inequality)

Let `K_1,...,K_n` be subspaces of a finite-dimensional vector space `U` over
any field with `intersection_{i=1}^n K_i = 0`. Then (cyclic indices)

`sum_{i=1}^n dim(K_i ∩ K_{i+1}) <= (n-2) dim U`.

**Proof.** Strong induction on `n + dim U`.

- **Base `n = 3`.** Put `A = K_1∩K_2`, `B = K_2∩K_3`, `C = K_3∩K_1`.
  Pairwise intersections of `A,B,C` are `K_1∩K_2∩K_3 = 0`, so `A+B+C` is
  direct. Hence `dim A+dim B+dim C = dim(A+B+C) <= dim U`.

- **Step `n >= 4`, let `L = K_1∩...∩K_{n-1}`, `ell = dim L`.**
  - If `ell > 0`: quotient by `L`. The images `bar K_i` in `U/L` have trivial
    total intersection: if `pi(x_n)` lies in every `pi(K_i)` with `x_n in K_n`
    and `x_i in K_i` chosen with `pi(x_i)=pi(x_n)`, then `x_i-x_n in L <= K_i`,
    so `x_n in ∩_i K_i = 0`. For the `n-2` edges inside `{1,...,n-1}`, both
    subspaces contain `L`, so `dim(K_i∩K_{i+1}) = dim(bar K_i∩bar K_{i+1}) + ell`.
    For the two edges touching `K_n`, `L∩K_n=0`, and quotienting is injective
    and surjective on the intersections, so dimensions are unchanged. Thus
    `S = S_bar + (n-2)ell`; induction on `dim U` gives
    `S <= (n-2)(dim U-ell)+(n-2)ell = (n-2)dim U`.
  - If `ell = 0`: the first `n-1` subspaces have trivial intersection. By
    induction on `n` their cyclic sum is
    `S' = sum_{i=1}^{n-2} dim(K_i∩K_{i+1}) + dim(K_{n-1}∩K_1) <= (n-3)dim U`.
    With `c = dim(K_{n-1}∩K_1)`, `A = K_{n-1}∩K_n`, `B = K_n∩K_1`,
    `S = S' - c + dim A + dim B`. Since `A,B <= K_n`,
    `dim A+dim B = dim(A+B)+dim(A∩B) <= dim U + dim(A∩B)`, and
    `A∩B = K_1∩K_{n-1}∩K_n <= K_1∩K_{n-1}` has dimension `<= c`. Hence
    `S <= (n-3)dim U - c + dim U + c = (n-2)dim U`. ∎

### Corollary (primal cycle inequality for subspaces)

For arbitrary subspaces `R_0,...,R_6` of a complex vector space with
`W = sum_b R_b`,

`dim W <= (1/2) sum_{b in Z_7} dim(R_b + R_{b+1})`.

**Proof.** Put `K_b = R_b^⊥ ∩ W` (orthogonal complement inside `W`, or use
the annihilator in `W^*`). Then `∩_b K_b = (sum_b R_b)^⊥ ∩ W = 0`, and
`dim(R_b+R_{b+1}) = dim W - dim(K_b∩K_{b+1})`. Lemma 1 with `n=7` gives
`sum_b dim(K_b∩K_{b+1}) <= 5 dim W`, hence the cyclic sum is `>= 2 dim W`. ∎

### Proof of the upper bound

Fix a message `i` and apply the Corollary to `R_b = R_i^b`, so
`W = V_i`:

`dim V_i <= (1/2) sum_b dim(R_i^b + R_i^{b+1})`.

For a fixed edge `b`, put `S_i^b = R_i^b + R_i^{b+1}`. For `i != j`, every
pair of columns in `{b,b+1}` is at cyclic distance `0` or `1`, so
`S_i^b ⟂ S_j^b`. Therefore the `S_i^b` are pairwise orthogonal subspaces of
`C^d`, and `sum_i dim S_i^b <= d` for each `b`. Summing over `i` and over the
seven edges:

`sum_i dim V_i <= (1/2) sum_b sum_i dim S_i^b <= (7d)/2`.

Since the left side is an integer, `sum_i dim V_i <= floor(7d/2)`. ∎

This upper bound works over `C` with Hermitian orthogonality, and over `R`
with real orthogonality; all constructions below are real/integer.

## 2. Exact lower bounds: integer constructions

All base constructions use 1-dimensional blocks (one nonzero integer vector
per active slot `(message i, column b)`), and all forbidden inner products are
**exactly zero over Q**. The exact verifier `scripts/exact_verify_all.py`
computes every forbidden inner product with Python integers and every message
span rank with fraction-free Gaussian elimination over Q. Captured output:
`outputs/exact_verify_all.json` (ALL_OK True for d=1..12).

### `d = 1`: 3 slots, sum 3 = floor(7/2)

```
col:    0  1  2  3  4  5  6
msg:    0  .  1  .  2  .  .
vector: 1     1     1
```

Messages `0,1,2` at columns `0,2,4` with vector `(1)`; dims `1+1+1=3`.

### `d = 2`: 7 slots, sum 7 = 7 (matches upper bound)

Slot vectors (columns 0..6, message labels):

```
col 0: msg0 (1,1)
col 1: msg0 (1,0)
col 2: msg2 (0,1)
col 3: msg2 (2,1)
col 4: msg3 (-1,2)
col 5: msg1 (2,1)
col 6: msg1 (1,-1)
```

Dims: `msg0`: span{(1,1),(1,0)} = 2; `msg1`: span{(2,1),(1,-1)} = 2;
`msg2`: span{(0,1),(2,1)} = 2; `msg3`: span{(-1,2)} = 1. Sum `7`.
Adjacent different-message dot products: `(1,0)·(0,1)=0`,
`(2,1)·(-1,2)=0`, `(-1,2)·(2,1)=0`, `(1,-1)·(1,1)=0`.

### `d = 3`: 10 slots, sum 10 = floor(21/2)

```
msg0: (col 5, (1,0,-1))
msg1: (col 2, (0,1,0)), (col 3, (0,0,1)), (col 1, (1,0,0))
msg2: (col 5, (1,-2,1)), (col 4, (0,1,0))
msg3: (col 3, (1,0,0)), (col 6, (1,1,1)), (col 0, (0,1,0))
msg4: (col 1, (0,0,1))
```

Dims: `1 + 3 + 2 + 3 + 1 = 10`. All forbidden pairs have exact integer dot
product zero (checked by `scripts/exact_verify_all.py`).

### `d = 4`: extremal 14-line arrangement, sum 14 = 7d/2

This is the corrected extremal arrangement (replacing Round 1's sum-13 one).
Seven messages, two line slots each; all seven message spans have dimension 2:

```
slot  (msg, col)  integer vector in Z^4
 0    (0, 3)      ( 1, 0, 0, 0)
 1    (0, 5)      ( 2, 0, 0, 1)
 2    (1, 0)      ( 0, 2, 0, 1)
 3    (1, 4)      ( 0, 1, 0, 0)
 4    (2, 6)      ( 0, 0, 1, 0)
 5    (2, 2)      ( 0, 1, 1, 0)
 6    (3, 1)      ( 1, 1,-1,-2)
 7    (3, 4)      ( 0, 0, 1, 0)
 8    (4, 5)      ( 1, 0, 0,-2)
 9    (4, 6)      ( 1, 1, 0,-2)
10    (5, 0)      (-5, 1, 0,-2)
11    (5, 1)      (-6, 1,-1,-2)
12    (6, 3)      ( 0, 0, 0, 1)
13    (6, 2)      ( 0, 1,-1, 1)
```

The exact list is also in `outputs/exact_verify_all.json` under
`base_blocks.d4` and in `outputs/exact_d4_sum14.json`. Message supports:
`0:{3,5}, 1:{0,4}, 2:{6,2}, 3:{1,4}, 4:{5,6}, 5:{0,1}, 6:{3,2}`.
`dim V_i = 2` for all `i=0..6`, so `sum dim V_i = 14 = 7*4/2`.

Exact rational lifting of Round 1's sum-13 pattern was also completed:
`outputs/exact_d4_sum13.json` gives integer vectors for the 14-line pattern
`0:{3,4},1:{0,4},2:{6,2},3:{1,4},4:{5,6},5:{0,1},6:{3,2}`, with dims
`(1,2,2,2,2,2,2)` and sum 13. Thus both the Round-1 bound and the new sharp
bound have exact elementary certificates over Q (no numerical residual).

### All `d >= 1`: orthogonal direct sums

Take orthogonal direct sums of the base blocks for `d = 4` (sum 14) plus a
remainder block of size `r in {0,1,2,3}` with sums `f(0)=0, f(1)=3, f(2)=7,
f(3)=10`. For `d = 4k + r`:

`f(d) >= 14k + f(r) = 14k + floor(7r/2) = floor(7(4k+r)/2)`.

Messages of different blocks are kept distinct; all cross-block inner products
are zero by construction. The builder/verifier `scripts/exact_verify_all.py`
explicitly constructs and checks d=1..12, all exact, all attaining
`floor(7d/2)`. Hence together with the upper bound:

`f(d) = floor(7d/2)` for every `d >= 1`. ∎

In particular: `f(5)=17`, `f(6)=21`, `f(7)=24` (not `3d+1`).

## 3. Characterization of the d=4 extremal arrangement

For the explicit 14-slot sum-14 pattern above:

- **Slots / graph `H_14`**: 14 line vertices (rank-1 blocks), one per
  `(message,column)`; edges = forbidden orthogonality pairs. It has
  `|V|=14`, `|E|=32`, degrees 4–5, clique number `omega=4`, chromatic number
  `chi=4` (exact DSATUR backtracking). It contains four K4's:
  `(0,3,7,12)`, `(1,3,7,8)`, `(2,4,9,10)`, `(5,6,11,13)`.
  The first two K4s share two vertices and differ on two; the last two are
  disjoint. In C^4 any K4 of nonzero mutually orthogonal lines is an
  orthogonal basis, so these K4s are coordinate frames of the representation.
- **All message dims are 2**: `(2,2,2,2,2,2,2)`, sum 14.
- **Equality conditions forced by the upper bound.** Any d=4 arrangement
  attaining 14 must saturate both steps:
  1. for every message `i`, `dim V_i = 1/2 sum_b dim(R_i^b+R_i^{b+1})`
     (equality in the cycle inequality);
  2. for every adjacent column pair `b,b+1`, the spaces
     `S_i^b=R_i^b+R_i^{b+1}` are pairwise orthogonal and
     `sum_i dim S_i^b = 4`, so they form an orthogonal decomposition of C^4.
  The displayed integer arrangement is an explicit saturating example.
- **Relationship to the Round-1 sum-13 pattern.** With supports
  `0:{3,4}` (instead of `0:{3,5}`), the graph `H_4` has a K4
  `(0,3,7,12)` and vertices `1` and `8` each adjacent to three of its members;
  in C^4 this forces `v_1 || v_0` and `v_8 || v_12`, hence
  `dim V_0 = 1` (dims `(1,2,2,2,2,2,2)`, sum 13). Changing message 0's second
  slot from column 4 to column 5 breaks that forcing and yields the extremal
  sum-14 arrangement with all dims 2. The old sum-13 arrangement is therefore
  a strictly subextremal boundary case, not the maximum.

## 4. Honest status / caveats

| Item | Status |
|---|---|
| `f(4)=14` | **proved** (exact integer construction + upper bound) |
| `f(d)=floor(7d/2)` for all `d>=1` | **proved** (Lemma 1 + direct sums + exact verification d=1..12; formula covers all d) |
| Exact integer vectors d=1..4 and direct sums | verified exactly over Q (`exact_verify_all.py`, `ALL_OK True`) |
| Exact rational lifting of d=4 sum-13 and sharp sum-14 | **done** (integer vectors, no float residual) |
| Lemma 1 / upper bound | proved in full above; no computer assistance required |
| Earlier Round-1 `>=3d+1` / `<=7d` | superseded (now sharp formula) |

No claim on the general Gap strip inequality / `alpha*(C7⊠²)` is made here;
this report settles only the subspace-dimension constant that was the
uniform-H sufficient lemma from prior w07 R2-B. Note that the lemma being
false (sharp `floor(7d/2)`) means the uniform-H route via this dimension bound
cannot prove `Tr V_{P_a}<=3`; the Gap strip inequality itself remains open.

## Files

- `scripts/vecopt.py` — vectorized Stiefel optimizer (copied from own R1).
- `scripts/exact_d4.py`, `scripts/exact_d4_sum14.py` — exact integer checks of
  the d=4 sum-13 and sum-14 patterns.
- `scripts/exact_verify_all.py` — exact integer/rational verifier and direct
  sum builder for d=1..12; writes `outputs/exact_verify_all.json`.
- `scripts/analyze_H4.py`, `scripts/local_mutate_d4.py` — graph analysis and
  search that found the move from sum 13 to sum 14.
- `outputs/exact_d4_sum13.json`, `outputs/exact_d4_sum14.json`,
  `outputs/exact_verify_all.json`, `outputs/d4_sum14_real.json`,
  `outputs/local_mutations_d4.json`, `outputs/d4_sum13_real_construction.json`,
  `outputs/summary.json`.
- `README.md`, `submission.json`.
