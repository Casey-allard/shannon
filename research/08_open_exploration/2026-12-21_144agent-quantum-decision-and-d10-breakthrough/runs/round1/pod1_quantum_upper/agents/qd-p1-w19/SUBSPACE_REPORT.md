# Subspace-dimension lemma for C7-cyclic cross-orthogonal ranges

**Agent:** `qd-p1-w19` (Pod 1 Gap Lemma sub-track, Round 1)  
**Task:** `task-35`; tree `tree-a7e8c2de89848c9d`; parent `qd-pod1`

## Bottom line (refutation)

The sufficient lemma of prior Round-2 seat `lq-p4u-w07` (R2-B),

> `sum_i dim V_i <= 3d` for subspaces `R_i^b <= C^d` with
> `R_i^b ⟂ R_j^{b'}` whenever `i != j` and `|b-b'|_cyc <= 1`,

is **FALSE for d = 4 and hence for every d >= 4**. We exhibit an explicit
7-message, 14-line configuration in **R^4** with

`sum_i dim V_i = 13 > 12 = 3d`,

verified independently by `scripts/verify_construction.py` (max forbidden
inner product `1.05e-15`, max unit-norm error `4.44e-16`).  Equivalently, the
complex version is false too (the vectors are real).

Consequences:

- The sharp value `f(d) = max sum_i dim V_i` is **strictly larger than 3d**
  for all `d >= 4`.  By direct sum with 1-dimensional blocks,
  `f(d) >= 3d + 1` for every `d >= 4`.
- The proposed route to the uniform-H strip inequality via R2-B is dead:
  the subspace bound cannot imply `Tr V_{P_a} <= 3`.
- This does **not** refute the Gap strip inequality itself (which remains
  open), nor any `alpha*(C7⊠²) <= 10` conclusion.  It only refutes the
  sufficient subspace-dimension lemma and closes that proof path.

The exact maximum `f(d)` is **not determined** in this seat.  We have the
rigorous bounds `3d + 1 <= f(d) <= 7d` for all `d >= 4` (`7d` is the trivial
column-budget bound; no matching upper bound was proved).  A limited random
seeded search at d=4 found no feasible pattern with `sum dim V_i > 13`, but
this is not an upper-bound proof.

## Exact combinatorial structure

- The column confusability graph is the 7-cycle with loops: vertices `Z_7`,
  `b ~ b'` iff `|b-b'|_cyc <= 1`.
- Slots are pairs `(message i, column b)` carrying a subspace `R_i^b`.  After
  choosing an orthonormal basis of each block `R_i^b`, the orthogonality
  requirements define a graph `H` on the basis vectors:
  - every block is a clique (its basis vectors are orthonormal);
  - for `i != j`, every basis vector of `R_i^b` is adjacent (orthogonal) to
    every basis vector of `R_j^{b'}` when `|b-b'|_cyc <= 1`.
- A rank pattern is feasible in `C^d` iff `H` has a complex orthogonal
  representation in dimension `d` (`xi_C(H) <= d`).  The maximum
  `sum_i dim V_i` is the maximum over allowed patterns `H` and orthogonal
  representations of the sum of the ranks of the message spans.

For the d=4 counterexample graph `H_4` (14 vertices, one per line slot):
`|V(H_4)| = 14`, `|E(H_4)| = 31`, clique number `omega(H_4) = 4` (the four
mutually orthogonal lines of each saturated clique), chromatic number
`chi(H_4) = 4` (exact DSATUR backtracking), and `xi_R(H_4) <= 4` (real
representation given below).  A 4-colouring exists but does not bound the
message spans of an arbitrary orthogonal representation, which is exactly why
the naive colouring argument fails.

## Explicit d=4 counterexample

Messages `i = 0..6`, columns `b in Z_7`; each active slot carries one line
(rank 1).  There are 14 active slots:

```
i : columns used
0 : 3, 4
1 : 0, 4
2 : 6, 2
3 : 1, 4
4 : 5, 6
5 : 0, 1
6 : 3, 2
```

Real unit vectors (columns of the 4x14 matrix saved with 15-digit precision
in `outputs/d4_sum13_real_construction.json`; 6-dp display):

```
slot (i,b)   vector in R^4
0  (0,3) [ 0.096113, -0.661414, -0.099525,  0.737149]
1  (0,4) [ 0.096113, -0.661414, -0.099525,  0.737149]
2  (1,0) [-0.542657, -0.299314,  0.779335, -0.092587]
3  (1,4) [ 0.730323, -0.329043, -0.400879, -0.444584]
4  (2,6) [-0.291589,  0.067051, -0.064180,  0.952030]
5  (2,2) [-0.511721,  0.599015,  0.062841,  0.612678]
6  (3,1) [ 0.488798, -0.366952,  0.287048,  0.737581]
7  (3,4) [ 0.247030,  0.631777, -0.575327,  0.456982]
8  (4,5) [ 0.629577,  0.234777,  0.705967,  0.223884]
9  (4,6) [ 0.746841, -0.469042,  0.373985,  0.286989]
10 (5,0) [ 0.250455,  0.828200,  0.498652,  0.051996]
11 (5,1) [ 0.500891,  0.616807,  0.556938, -0.241822]
12 (6,3) [ 0.629577,  0.234777,  0.705967,  0.223884]
13 (6,2) [-0.498324, -0.355072,  0.776836, -0.148735]
```

`V_i = span_b R_i^b` has dimensions

`(dim V_0, ..., dim V_6) = (1, 2, 2, 2, 2, 2, 2)`, total `13 > 3*4 = 12`.

Note `R_0^3 = R_0^4` (so dim V_0 = 1), while every other message uses two
independent lines.  The pattern was found by seeded projected-gradient search
on the Stiefel/line manifold (`scripts/vecopt.py`, search driver `scripts/opt.py`,
`scripts/search.py`), then re-optimized in the **real** sphere model and saved by
`scripts/save_real_construction.py`; the independent verifier
`scripts/verify_construction.py` only loads the JSON and checks all forbidden
inner products and span ranks (it shares no optimizer code).

### Exact arithmetic status

The construction is certified numerically to `~1e-15` (real vectors, unit
norm).  An exact rational realization in `Q^4` was not completed in this
seat; `outputs/d4_sum13_real_construction.json` stores decimal vectors, so
this is a **high-precision real feasibility certificate**, not a rational
exact certificate.  No rational/cyclotomic lifting is claimed.  The saved
vectors have a K4 of mutually orthogonal lines that can be normalized to the
standard basis; the remaining orthogonality equations are rational bilinear
equations and are a natural target for an exact `Q` lift.

## Lower bound for all d >= 4 (explicit direct sums)

For `d >= 5`, split `C^d = C^4 ⊕ C^{d-4}` orthogonally:

- On `C^4` place the 13-dimensional d=4 counterexample above.
- On each extra orthogonal coordinate `e_j` (`j=5..d`), add three 1-dimensional
  messages, each supported on a single column in `{0, 2, 4}`:
  `R_{new,j,0}^{0} = C e_j`, `R_{new,j,1}^{2} = C e_j`,
  `R_{new,j,2}^{4} = C e_j` (zero in other columns).
  Columns `0,2,4` are pairwise cyclic distance >= 2, so no cross-message
  orthogonality is required inside this 1-D block; different 1-D blocks are
  orthogonal by construction.

Each added block contributes `3` to `sum_i dim V_i`, giving
`13 + 3(d-4) = 3d + 1`.  Thus

`f(d) >= 3d + 1` for all `d >= 4`.

For `d=5`: `f(5) >= 16`; `d=6`: `f(6) >= 19`; `d=7`: `f(7) >= 22`; etc.
Explicit vectors are the block-diagonal concatenation of the 4x14 matrix above
with standard basis vectors in the extra coordinates, as described.

## Search evidence and bounds (honest ledger)

| item | status |
|---|---|
| d=4 explicit 14-line configuration with `sum dim V_i = 13` | verified numeric 1e-15 (`outputs/verify_output.json`) |
| `f(4) > 3*4`; `f(d) >= 3d+1` for all `d >= 4` | proved (given verified vectors) |
| exact maximum `f(d)` / matching upper bound | **open** |
| trivial upper bound `f(d) <= 7d` | proved: at each column `sum_i dim R_i^b <= d`, and `dim V_i <= sum_b dim R_i^b` |
| earlier 3d equality `f(d) >= 3d` (d=1,2,3 exact attainment; w10) | consistent but no longer sharp for d>=4 |
| d=4 random search over line patterns (m in 6..9, 1-3 lines/message) | found feasible sums 11,12,13; no >13 found (not proof) |
| d=3 random search over 2-lines-per-column patterns | feasible max observed 7 (<9); no counterexample found |
| d=4 translation-covariant offset patterns `O={0,s}` | infeasible in C^4 (loss floor >0); feasible in C^5 with sum 14 < 15 |
| exact rational / Q(zeta7) lift | not obtained |

## Files

- `scripts/vecopt.py` — vectorized complex Stiefel optimizer (fast rank-1 path).
- `scripts/opt.py`, `scripts/lines.py`, `scripts/search.py` — search/optimizer
  variants used to locate the pattern.
- `scripts/analyze_H4.py` — exact chromatic/clique analysis of `H_4`, real
  feasibility check.
- `scripts/save_real_construction.py` — regenerates and saves real vectors.
- `scripts/verify_construction.py` — independent load-and-check verification.
- `outputs/d4_sum13_real_construction.json` — vectors + slots + residuals.
- `outputs/verify_output.json` — independent verification output.
- `outputs/summary.json` — machine-readable summary.
- `README.md`, `submission.json`.

Environment: `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3
-B -W error`.  No git, no installs, no protected paths; writes only under this
agent directory.
