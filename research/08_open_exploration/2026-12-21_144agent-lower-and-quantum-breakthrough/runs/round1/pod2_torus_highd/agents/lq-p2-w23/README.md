# lq-p2-w23 — quotient-code theory, structured B-avoiding subspaces, compressed coset certificates

Agent `lq-p2-w23`, Pod 2 (`pod2_torus_highd`), tree `tree-cf3b9aaf4be9b9c1`, shared task `task-23`.
All work is inside this directory only. No other path was written. No agents spawned.
Status: **computer-assisted (exact arithmetic)** plus rigorous written obstructions; **no
threshold-beating quotient witness was found**. Hard-stopped by the lead before running the
quotient-graph independent-set search mode (`quotient_search.py random` was not run) and
before executing `finalize_witnesses.py`.

## Files on disk

| file | role |
|---|---|
| `coset_toolkit.py` | exact self-contained quotient-code toolkit (a)-(f); `__main__` self-test passes |
| `find_blocks.py` | exhaustive/random search for small cube-injective blocks `A: F_7^d -> F_7^m`; writes `blocks.json` |
| `explore_f.py` | DFS exploration of weakly dissociated sets in `F_7^m` (m=2 exhaustive-normalised, m=3 randomised DFS — slow, superseded by random search) |
| `blocks.json` | output: explicit small blocks `m1_d2`, `m2_d5`, `m3_d7`, `m4_d10`, and all prefix restrictions |
| `quotient_search.py` | product family builder, exact `F = pi(B)\{0}` construction, numerical Hoffman bound, randomized quotient-graph independent-set solver (`greedy_independent_set`) |
| `product_table.json` | output: product-subspace table d=9..16 with exact `|F|`, Hoffman bound, theta feasibility |
| `products_run.log` | captured stdout of `quotient_search.py products` |
| `finalize_witnesses.py` | script to emit two non-record compressed certificates (d=8 k=4 M=2401; d=9 k=5 M=16807) and run `tools/pod2_exact.py`. **Written but not executed (hard stop).** |
| `submission.json` | final manifest |

## Toolkit (`coset_toolkit.py`) — exact, integer/F7 arithmetic only

Setup: `B_d = {0,+-1}^d \ {0}`; `Cay(Z_7^d, B_d) = C_7^{boxtimes d}`. `H <= F_7^d`, dim `k`,
`pi: F_7^d -> G = F_7^{d-k}` with kernel `H`, `F = pi(B_d)\{0}`.

* (a) `rref_f7`, `quotient_projection`: canonical quotient map `P` (`m x d`, `m=d-k`), canonical
  coset representative = vector with zero pivot columns and free coordinates = coset code;
  `kernel_basis_f7(A,d)` recovers `H = ker(A)`; `matrix_from_H`.
* (b) `find_B_in_H_mitm`: exact meet-in-the-middle decision `H cap B_d = {0}` in
  `O(3^{ceil(d/2)})` (so up to d=16: 3^8=6561 side sums). `enumerate_H`,
  `intersects_B_by_enumeration` (cross-check when `7^k <= 2e6`), `test_H_avoids_B`.
* (c) `build_connection_set(P,d)` / `connection_set_from_H`: exact `F = pi({0,+-1}^d)\{0}` as
  sorted base-7 codes by chunked enumeration of `3^d` cube vectors (d=14: 4.78M vectors done).
  `sample_connection_set` is a labelled heuristic only.
* (d) `verify_coset_independent`: exact pairwise base-7 difference-hash test of independence of
  a coset index set `S subset F_7^m` in `Cay(G,F)`; optional second exact translate-scan check.
* (e) `expand_cosets`: expands coset codes to explicit `Z_7^d` integer points (canonical rep + H).
* (f) `emit_quotient_certificate` / `verify_quotient_certificate`: compressed JSON
  `kind="discrete_z7_quotient_certificate"` with `d,k,m,H_basis,rref_rows,pivots,free_cols,
  quotient_projection,coset_reps,n_cosets,M,F_size,F_sha256,sha256_canonical,source,notes`;
  deterministic expansion recipe `expand_certificate.py <file>` is documented in the field
  `expansion` (expansion routine is `expand_cosets` in `coset_toolkit.py`). No certificate with
  a record-beating M was produced.

Self-test command and captured output (exact):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error coset_toolkit.py
d=2 H=span{(1,2)}: k 1 m 1 |F| 6 F [1, 2, 3, 4, 5, 6]
selftest OK; d=2 M=7 witness verified; bad subspace rejected
```

One important correction to the task wording: `H cap B_d = {0}` is **not** "`pi` injective on
`B_d`"; it is `pi^{-1}(0) cap B_d = {0}`, equivalently `pi` injective on the Boolean cube
`{0,1}^d` (because `B_d = {0,1}^d - {0,1}^d`). Distinct `b1,b2 in B_d` may collide under `pi`
through `b1-b2 in H` with some coordinate `+-2`; this is allowed and is exactly what makes `F`
smaller than `3^d-1`.

## Structured family search — small blocks and `f(m)`

Define `f(m) = max{d : exists linear pi: F_7^d -> F_7^m injective on {0,1}^d}`; equivalently
`d_max(m)` of weakly dissociated columns in `F_7^m`, equivalently the largest `d` admitting a
B-avoiding subspace `H <= F_7^d` of dimension `d-m`.

Rigorous upper bounds:
* counting: `2^d <= 7^m`  => `f(m) <= floor(m log_2 7)`;
* theta (see below): `7^{d-m} <= vartheta(C_7)^d` => `f(m) <= floor(m * log_7(vartheta)/(1-log_7(vartheta))) = floor(2.60773 m)`.

Found/verified values (explicit matrices in `blocks.json`):

| m | f(m) | evidence |
|---:|---:|---|
| 1 | 2 | `A=[1,3]`; `2^3=8>7` |
| 2 | 5 | `A=[[1,0,1,1,3],[0,1,2,4,1]]` (exhaustive-normalised DFS found it in 0.09 s); `2^6=64>49` |
| 3 | 7 | random-found `A` in `blocks.json` (51 trials); theta excludes 8: `7^{8-3}=16807 > vartheta^8=14677.9` |
| 4 | 10 | block-diagonal `A25 (+) A25`; theta excludes 11: `7^{11-4}=823543 > vartheta^11=535995` |
| 5 | 12 or 13 | lower `>=12` by product `f(2)+f(3)=5+7`; theta excludes 14: `7^{14-5}=40353607 > vartheta^14=19573094`; **13 not found** |
| 6 | >=15 | product `f(4)+f(2)=10+5=15`; theta upper 15 -> **f(6)=15 exact** |
| 7 | >=17 | product `f(4)+f(3)=10+7=17`; theta upper 18 |

Product closure `f(m1+m2) >= f(m1)+f(m2)` (block-diagonal `A`; cube injectivity factors). Using
the blocks `(m,d)=(2,5)` and `(1,2)` gives `f(m) >= floor(5m/2)` for all `m`.
`f(5)=13` would immediately give a threshold-beating witness: `H=ker(A) <= F_7^13` of dimension 8,
`|H|=7^8=5,764,801 > T_13=4,675,422`, rate `7^{8/13}=3.3117`. It is not excluded by theta
(`vartheta^13=5,899,655 > 5,764,801`), so this is the single clean open computational question
of the quotient family; a bounded search did not settle it. (Random 5x13 matrices have mean
`(3^13-1)/(2*7^5)=47.4` signed relations, so naive random search has probability ~e^-47;
structured/local search was not run before the hard stop.)

Small-d maximal quotient dimension `k_max(d)` (exact except d=13):

| d | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| k_max | 1 | 1 | 2 | 3 | 3 | 4 | 4 | 5 | 6 | 6 | 7 | 7 or 8 | 8 | 9 | 9 |

For d=9..12,14,15,16 the theta upper bound equals the product lower bound, so these are exact
(`k_max(13)=8` iff `f(5)=13`).

## Product-family results (`product_table.json`, `products_run.log`)

For each d=9..16 the maximal product dimension `k=d-m` and exact quotient data (d<=14):

| d | k | m | blocks m/d | 7^k | rate H only | F_size | F/(7^m-1) | Hoffman alpha (float) | theta s_max | s_min for T_d |
|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 9 | 5 | 4 | [1,1,2]/[2,2,5] | 16807 | 2.9478 | 2400 | 0.9996 | 1.000 | 2 | 3 |
| 10 | 6 | 4 | [2,2]/[5,5] | 117649 | 3.2141 | 2400 | 0.9996 | 1.000 | 1 | 2 |
| 11 | 6 | 5 | [1,1,1,2]/[2,2,2,5] | 117649 | 2.8904 | 16806 | 0.9999 | 1.000 | 4 | 4 |
| 12 | 7 | 5 | [1,2,2]/[2,5,5] | 823543 | 3.1115 | 16806 | 0.9999 | 1.000 | 2 | 2 |
| 13 | 7 | 6 | [1,1,1,1,2]/[2,2,2,2,5] | 823543 | 2.8514 | 117648 | 1.0000 | 1.000 | 7 | 6 |
| 14 | 8 | 6 | [1,1,2,2]/[2,2,5,5] | 5764801 | 3.0403 | 117648 | 1.0000 | 1.000 | 3 | 3 |
| 15 | 9 | 6 | [2,2,2]/[5,5,5] | 40353607 | 3.2141 | – | – | – | 1 | 2 |
| 16 | 9 | 7 | [1,1,1,2,2]/[2,2,2,5,5] | 40353607 | 2.9879 | – | – | – | 5 | 5 |

All product quotients with maximal blocks have `F = G\{0}` (verified exactly for d<=14), i.e. the
quotient Cayley graph is complete, `alpha=1` (Hoffman bound 1.000), so the only coset set is
`S={0}` and `M=7^k`. **No product quotient reaches the certified threshold** (max `7^{k/d}`
product rate is `7^{0.6}=3.2141`). The theta s_max / s_min columns (see next section) show the
maximal-k product families cannot be repaired by adding cosets either.

Block prefix `F` sizes computed exactly (useful for mixed blocks): m1: d1 2, d2 6; m2: 49-vertex G,
`|F|`=8,22,40,48 for d=2,3,4,5; m3: 26,74,184,332,342 for d=3..7; m4: 40,48,146,440,1126,2008,2400
for d=4..10.

## Obstruction note (rigorous statements; non-rigorous items labelled)

**T1 (coset criterion).** For `S subset G`, `X=pi^{-1}(S)` is independent in `Cay(Z_7^d,B_d)` iff
(i) `H cap B_d = {0}` and (ii) `S` is independent in `Cay(G,F)`, `F=pi(B_d)\{0}`.
*Proof:* two points in one coset differ by `h in H`; two points in classes `c1 != c2` differ by an
element whose image is `c1-c2 != 0`; conflict iff `c1-c2 in pi(B_d)=F union {0}`.

**T2 (avoidance criterion / counting bound).** `H cap B_d={0}` iff `pi` is injective on `{0,1}^d`
iff no nonzero `c in {0,+-1}^d` has `pi(c)=0`. Hence `2^d <= 7^{d-k}`, i.e.
`k <= d(1-log_7 2)=0.643793 d`.

**T3 (theta / Lovasz bound).** Any union of H-cosets is an independent set in `Z_7^d`, so
`M = s*7^k = |X| <= alpha(C_7^{boxtimes d}) <= vartheta(C_7)^d`, with
`vartheta(C_7)=7 cos(pi/7)/(1+cos(pi/7))=3.3176672073940954`. Therefore `k <= floor(d log_7 vartheta) = floor(0.616518 d)`
and `s <= floor(vartheta^d/7^k)`. This is a classical, rigorous upper bound (multiplicativity of
Lovasz theta); it is not a new closed-bucket proposal.

**T4 (elementary size bounds).** With `D=pi({0,1}^d)`, `|D|=2^d` and `F=(D-D)\{0}`:
* `|F| <= min(7^{d-k}-1, 3^d-1)`;
* `(S-S) cap (D-D) = {0}` when `S` is independent, so `(s,d) -> s+d` is injective:
  `S x D -> G`; hence `s <= floor(7^{d-k}/2^d)` and `M <= 7^k floor(7^{d-k}/2^d) <= (7/2)^d = 3.5^d`
  (consistent with the fractional clique cover bound);
* Kneser: `|D-D| >= min(7^{d-k}, 2^{d+1}-|H_stab|)`; if `D-D != G` then
  `|F| >= 2^{d+1}-7^{d-k-1}-1` (since a proper stabiliser has size <=7^{d-k-1}); crudely
  `|F| >= 2^d-1`. (`D` itself is aperiodic because a stabiliser order `7^j` would divide
  `|D|=2^d`.)

**T5 (what the bounds force at d=9..14).** Combining `T_9..T_14` thresholds with T3/T4 gives the
following exact feasible coset counts `s` for a union-of-cosets witness to beat the certified
threshold (`s_min=ceil(T_d/7^k)`, `s_max=floor(vartheta^d/7^k)`; packing bound
`floor(7^{d-k}/2^d)`):

* d=9: k=5: s_min=3 > s_max=2 -> **infeasible** (maximal-k quotient cannot beat threshold).
  k=4: s in [18,20] (packing bound 32); k=3: s in [121,141] (packing bound 229).
* d=10: k=6: s_min=2 > s_max=1 -> infeasible. k=5: s in [9,9]; k=4: [57,67]; k=3: [394,471].
* d=11: k=6: s_min=4 = s_max=4 -> **exactly s=4 pinned at the theta ceiling** (packing 8).
  k=5: [27,31]; k=4: [184,223]; k=3: [1284,1562].
* d=12: k=7: s=2 exactly, which is equivalent to `f(5)>=13` (A extends by one column);
  k=6: [13,15]; k=5: [86,105].
* d=13: k=8: s=1 exactly, exists iff `f(5)>=13` (wins at rate `7^{8/13}=3.3117`);
  k=7: [6,7]; k=6: [40,50].
* d=14: k=8: s=3 exactly pinned at theta ceiling; k=7: [19,23]; k=6: [130,166].
* d=15: k=9: s_min=2 > s_max=1 -> infeasible. k=8: [9,11].
* d=16: k=9: s=5 exactly pinned at theta ceiling; k=8: [29,37].

So the linear quotient family is **not ruled out** by any of these inequalities (3.25884 <
vartheta=3.31767 < 3.5), but every route to a threshold-beating quotient witness either drops `k`
far below the maximal product dimension and needs a large near-maximum independent set in a huge
quotient graph, or sits exactly on the theta/ceiling with a razor-thin slack (d=11,14,16), or
reduces to the single open value `f(5)=13` (d=12,13). The maximal product families are provably
stuck at `alpha=1` (complete quotient graph) and therefore cannot beat the threshold.

**T6 (first-moment heuristic — NOT certified).** For a uniformly random `k`-dimensional subspace
`H <= F_7^d`, `E|H cap B_d| = (7^k-1)/(7^d-1) * (3^d-1) ~ (3/7)^d 7^k`. This is `<1` roughly when
`k < d log_7(7/3) = 0.435425 d`; random subspaces exist only below that rate, while the rigorous
theta ceiling is `0.616518 d`, so any `k` above ~0.435d requires structured subspaces (which do
exist: e.g. `k/d=3/5=0.6` at d=4 via `m=2,d=5`). Also `|F|` behaves heuristically like `min(3^d,7^{d-k})`
for random structures, giving random-graph independence estimates `M ~ O(d (7/3)^d)` far below
the threshold; special H with `|F|` exponentially below `3^d` would be needed. All labelled
heuristic, not certified.

**No threshold-beating exact witness was produced.** The only exact certificates verified in
this session are the toolkit self-test (d=2, H=span{(1,2)}, M=7, full `verify_discrete` path) and
the exact quotient data in `product_table.json`. `finalize_witnesses.py` (two non-record
certificates d=8 k=4 M=2401 and d=9 k=5 M=16807) is written but was not executed before the hard
stop.

## Closed-bucket / constraint check

This work is a constructive lower-bound study plus classical upper-bound inequalities (Lovasz
theta, Kneser, fractional clique cover). It does not revive any closed Bucket 1-37 upper-bound
proposal, does not claim a theta improvement, and no numerical value is reported as certified.
The obstruction statements are labelled theorem vs heuristic as above.
