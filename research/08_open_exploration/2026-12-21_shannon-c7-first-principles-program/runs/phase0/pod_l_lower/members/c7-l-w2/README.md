# c7-l-w2 — Linear/arithmetic box-avoiding codes in F_7^n

Worker: `c7-l-w2` (Pod L, lower-bound/equality architecture).
Direction: largest F_7-linear subspace H <= F_7^n disjoint from the box
`B_n = {-1,0,1}^n \ {0}`, plus arithmetic/cyclic families.

## 1. Objects and exact dictionary

- `D_7(m)` = maximum size of a **dissociated** set `S = {c_1,...,c_n} <= F_7^m`,
  i.e. all `2^n` subset sums are distinct, equivalently no nonzero
  `x in {-1,0,1}^n` has `sum_i x_i c_i = 0`.
- `L_n` = maximum dimension of an F_7-subspace `H <= F_7^n` with
  `(H \ {0}) cap {-1,0,1}^n = empty`.

Exact equivalence (proved in report): if `M` is the `m x n` matrix whose
columns are a dissociated set of size `n`, then `H = ker M` has dimension
`n - m` and `H cap B_n = empty`; conversely the columns of any `m x n`
parity-check matrix for such `H` are dissociated. Hence

```
L_n = n - min{ m : D_7(m) >= n }.
```

A subspace `H` of dimension `L` is a code of size `7^L` in `(Z/7Z)^n`, so it
gives the lower bound `Theta(C7) >= 7^{L/n}`. Equivalently a dissociated set
of size `n` in `F_7^m` gives a linear code of length `n`, dimension `n-m`,
rate `7^{(n-m)/n}`.

This is also equivalent to a **linear map F_7^n -> F_7^m injective on the
Boolean cube {0,1}^n**: collisions of two Boolean vectors differ by a
`{-1,0,1}` vector, so injectivity is exactly dissociatedness. The trivial
counting bound is `2^n <= 7^m`, i.e. `D_7(m) <= floor(m log_2 7)`.

## 2. Proved finite values and bounds

All witnesses below were re-checked by `scripts/verify_claims.py` with an
independent meet-in-the-middle over all `{-1,0,1}`-coefficients (not by
subset-sum counting). Output: `outputs/verification.json`.

| m | lower `floor(5m/2)` | upper `theta` | upper counting | exact / status |
|:-:|:-:|:-:|:-:|:--|
| 1 | 2 | 2 | 2 | **2 exact** |
| 2 | 5 | 5 | 5 | **5 exact** (counting) |
| 3 | 7 | 7 | 8 | **7** (given theta upper) |
| 4 | 10 | 10 | 11 | **10** (given theta upper) |
| 5 | 12 | 13 | 14 | **12 or 13 open** |
| 6 | 15 | 15 | 16 | **15** (given theta upper) |
| 7 | 17 | 18 | 19 | 17..18 open |
| 8 | 20 | 20 | 22 | **20** (given theta upper) |
| 9 | 22 | 23 | 25 | 22..23 open |
| 10 | 25 | 26 | 28 | 25..26 open |
| 11 | 27 | 28 | 30 | 27..28 open |
| 12 | 30 | 31 | 33 | 30..31 open |

Here:
- **Lower bound** `D_7(m) >= floor(5m/2)` for all `m`: unconditional. It follows
  from the direct-sum inequality `D_7(m1+m2) >= D_7(m1)+D_7(m2)`, the exact
  values `D_7(1)=2`, `D_7(2)=5`, and induction.
- **Counting upper**: `D_7(m) <= floor(m log_2 7)`.
- **Theta upper**: `D_7(m) <= floor(m / (1 - log_7 theta(C7)))`
  `= floor(2.606193906... m)`. Proof: a dissociated `n`-set in `F_7^m` gives
  an independent set `H` of size `7^{n-m}` in `C7^{boxtimes n}`, and
  `alpha(C7^{boxtimes n}) <= theta(C7)^n` (Lovasz theta), so
  `n - m <= n log_7 theta`. This is a rigorous consequence of the standard
  theta upper bound `theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)) = 3.317667207...`.
  It is what closes m=3,4,6,8 exactly; counting alone is weaker there.

### Explicit witnesses (base-7 integers in `outputs/verification.json`)

- `D_7(1)=2`: `{1, 2}`.
- `D_7(2)=5`: `{(1,0),(0,1),(2,1),(4,1),(1,3)}` (ints `[1,7,9,11,22]`).
- `D_7(3)=7`: `{(1,0,0),(2,0,0),(0,1,0),(0,0,1),(0,2,1),(0,4,1),(0,1,3)}`
  (direct sum of `{1,2}` and the 5-witness).
- `D_7(4)>=10`: direct sum of two 5-witnesses; `D_7(6)>=15`: three 5-blocks;
  `D_7(8)>=20`: four 5-blocks; `D_7(5)>=12`: two 5-blocks plus `{1,2}`.
  All are verified.

## 3. The linear code at n=5 (explicit)

Take columns `c_1,...,c_5 in F_7^2` = the 5-witness. Parity-check matrix

```
M = [ 1 0 2 4 1 ]
    [ 0 1 1 1 3 ]
```

`H = ker M <= F_7^5` has dimension 3 and size `7^3 = 343`. Direct exhaustive
check over all 343 codewords and all `C(343,2)=58,653` pairs:
`bad_pairs = 0`, `box_hits_nonzero = 0` (`outputs/verification.json`,
section `linear_code_n5`, includes all 343 codewords encoded in base 7).
Therefore `alpha(C7^5) >= 343` and

```
Theta(C7) >= 343^{1/5} = 7^{3/5} = 3.2140958497160383...
```

This is a proved explicit linear-code lower bound (weak compared with the
known `367^{1/5}=3.25884...` record, but it is the seed of the exact linear
rate family). Taking `k` coordinate-copies gives a linear code in `F_7^{5k}`
of dimension `3k` and rate `7^{3/5}`; for all `n = 5k + r` one may append
`[2,1]` blocks from `D_7(1)=2`.

## 4. The linear rate: what is proved vs conjectured

Let `R_lin = limsup_n L_n/n` (equivalently the best asymptotic rate of this
linear-subspace family, `7^{R_lin} <= Theta(C7)`). Proved:

```
3/5  = 0.6  <=  R_lin  <=  log_7 theta(C7) = 0.6162986960946103...
```

- Lower `3/5`: block construction above.
- Upper `log_7 theta`: every linear-subspace independent set is an
  independent set in `C7^n`, so `7^{L_n} <= alpha(C7^n) <= theta(C7)^n`.
- Elementary counting alone gives only `R_lin <= 1 - 1/log_2 7
  = 0.6437928128919779 > log_7 theta`, so counting alone does **not** rule out
  reaching theta from below (and the trivial bound `D_7(m) <= floor(m log_2 7)`
  is not tight: it would allow `D_7(3)=8`, explicitly excluded by the theta
  bound; the theta bound is non-vacuous here).

**Conjecture C:** `D_7(m) = floor(5m/2)` for every `m`. It matches every exact
value above (`m=1,2,3,4,6,8`) and the lower bound for all `m`. If true then
`L_n = n - ceil(2n/5)` and `R_lin = 3/5` exactly, so the linear-subspace
route has limiting rate `7^{3/5} = 3.2140958497...`, strictly below
`theta(C7)=3.3176672074...` (gap `0.1035713577...`). **C is open**; the first
open case is `D_7(5) in {12,13}` (12 proven; 13 not found, not excluded).

We did **not** prove `R_lin < log_7 theta`. The theta bound is currently the
only all-`m` upper bound below counting; it caps the linear route at theta but
does not separate it from theta.

## 5. Arithmetic / algebraic families tested (negative results)

- **Cyclic power family** `S = {1, alpha, ..., alpha^{n-1}}` in
  `F_{7^m} = F_7[t]/(f)`, `f` monic irreducible of degree `m`. This is the
  cyclic `[n, n-m]` code generated by the minimal polynomial of `alpha`; `S`
  is dissociated iff no nonzero polynomial of degree `<= n-1` over `F_7` with
  coefficients in `{-1,0,1}` is divisible by `f`.
  Exhaustive search over **all** monic irreducible degree-`m` polynomials:
  - `m=2, n=5`: 21 tested, none (`outputs/cyclic_m2_n5.json`).
  - `m=3, n=7`: 20 tested, **found** `f = t^3+t^2+t+2` (vectors
    `[1,7,49,341,44,308,156]`).
  - `m=4, n=10`: 588 tested, none (`outputs/cyclic_m4_n10.json`).
  - `m=5`: **all 3360** irreducible degree-5 polys tested, none for `n=12`
    and none for `n=13` (`outputs/cyclic_m5_n12.json`,
    `outputs/cyclic_m5_n13.json`). So this cyclic family does not even reach
    the block bound 12 at `m=5`.
- **Randomized greedy** (FFT over subset-sum/difference sets)
  `scripts/greedy_dissoc.py`: reaches `D_7(2)=5`, `D_7(3)=7`, `D_7(4)=10`
  (matching exact values), but only `n=11` for `m=5` (3/3 runs; block gives
  12). Outputs `outputs/greedy_m*.json`.
- **Simulated annealing on `5 x n` matrices minimizing the number of nonzero
  `{-1,0,1}` relations** (exact meet-in-the-middle count):
  at `n=12` it reaches 0 residual in ~2s (and a separate subset-sum local
  search found a different verified 12-vector witness in 16s,
  `outputs/ls_m5_n12_check.json`). At `n=13` a 20s run reached residual
  `R=4` (`outputs/anneal_m5_n13_best.json`), but inspection shows this is a
  degenerate collinear configuration: the only relations involve columns
  `1,4,7` with `c_4 = -c_1`, `c_7 = -2 c_1`. Replacing one column then gives
  `R=2` when it equals the negative of another column. Likewise the separate
  subset-sum local search stalled at 436 colliding subset-pairs after 71s.
  These runs therefore give **no positive evidence** for a 13-set; they only
  illustrate easy degenerate local minima. `D_7(5)=13` was neither found nor
  excluded. (If 13 existed, the resulting linear code `7^{8/13}` would give
  `Theta(C7) >= 7^{8/13} = 3.3117712551...`, a large improvement over the
  certified `3.25884...` lower record. This is why the small case matters.)
- **Non-subgroup algebraic sets** (quadratic forms, trace codes, polynomial
  fibers, Reed–Solomon-type sets): not tested in this pass. Blocked by time;
  any such family's rate is of course also capped by `theta(C7)`.

## 6. Blockers / honest limitations

1. `D_7(5)` unknown (12 or 13); no proof of Conjecture C beyond m<=4,6,8.
2. No upper bound `D_7(m) <= (5/2)m + O(1)`; theta only gives
   `2.60619 m + O(1)`. Exhaustive DFS for `D_7(3)<=7` (m=3,n=8) did not finish
   in a 300s run and was killed; the value 7 relies on the rigorous theta bound.
3. The linear-subspace family cannot exceed theta; proving it is strictly
   below theta needs a new linear-subspace-specific bound (Fourier/Delsarte/
   LP/polynomial method) or Conjecture C.
4. Reaching theta by arithmetic families would require `D_7(m)/m -> 2.60619...`;
   best construction is `2.5`, a gap of `0.10619` per dimension.

## 7. Files

- `scripts/dissoc_small.py` — exact DFS for dissociated sets in `F_7^m`.
- `scripts/verify_claims.py` — independent exact verification (`outputs/verification.json`).
- `scripts/cyclic_search.py` — exhaustive cyclic/power-family search over irreducibles.
- `scripts/greedy_dissoc.py` — randomized greedy (FFT difference sets).
- `scripts/local_search_dissoc.py` — subset-sum simulated annealing.
- `scripts/anneal_relations.py` — meet-in-the-middle relation-count annealing.
- `scripts/improve_relation_state.py` — exhaustive 1-column neighborhood of a state.
- `outputs/` — JSON evidence (`verification.json` is the main certificate).

All Python was run with `CUDA_VISIBLE_DEVICES=""` and
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs, no
network, no git, no compiled artifacts.
