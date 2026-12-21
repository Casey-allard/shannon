# c7-a-w1 — Phase 1: PSD box power law, clique-cover lift, and C7^4 sign-rank

**Agent:** `c7-pod-a/c7-a-w1` (direct worker, Pod A)
**Tree/task:** tree-6be26c8968d658d3, Phase-1 task-54 claimed by lead
**Date:** 2026-12-21
**Status:** living checkpoint (updated with optimization outcome).

## Summary (current)

- **Exact clique-cover number `bar_chi(C7^3) = 49`.**
  Lower bound 49: every 3D box `a+{0,1}^3` meets exactly two coordinate slices,
  and each `C7^2` slice needs `bar_chi(C7^2)=14` cliques, so
  `2m >= 7*14 = 98`.  This is also the LP optimum when all 21 slice-cover cuts
  are added (LP with vertex-cover constraints alone gives the fractional
  `(7/2)^3 = 42.875`).
  Upper bound 49: explicit linear-kernel cover
  `{a in Z7^3 : a1 + 2 a2 + 3 a3 == 0 (mod 7)}` (49 boxes); the subset sums of
  weights `(1,2,3)` hit every residue mod 7, so every vertex lies in one box.
  (MILP for `C7^2` returns 14 exactly; for `C7^3` the LP with slice cuts gives
  49 and the explicit cover attains it, so no branch-and-bound is needed.)
- **Explicit rank-146 strict Gram for `C7^4`** from the block-simplex lift
  `C7^3` (49-clique cover) `boxtimes` `C7` (rank-2 heptagon witness):
  integer vectors `V in Z^{2401 x 146}`, `rank_Q=146` certified by modular
  ranks 146 mod three primes, **all 2,785,160 unordered non-edges negative**
  (max non-edge inner product `-1`, min `-90,099,952`), diagonal positive
  (`min 99,993,674`, `max 100,009,372`).  Hence
  `r_+(C7^4) <= 146` (`Phi_Box(C7^4) <= 147`).
- **Rank-budget lower bound:** `alpha(C7^4)=108` (known anchor, consistent with
  `r_+(C7^2)=10` squaring) gives `r_+(C7^4) >= 107`.  So currently
  `107 <= r_+(C7^4) <= 146`.
- **Truncation probe.**  Best rank-k spectral truncations of the rank-146
  witness are all infeasible (positive non-edge entries):
  rank 145: max `+1.67e-9` (raw +0.167);
  rank 120: max `+5.71e-6` normalized (raw +571.1), with 1,165,101 unordered
  positive non-edges (2,330,202 ordered);  rank 107: max `+4.86e-6`.
- **Optimization outcome.**  Fixed `04_optimize_truncated.py` (log-flush bug
  fixed) ran 20 iterations at k=120: max `+5.7226e-6`, positive ordered
  pairs 2,330,202 -> 2,278,942; not strict.  Squared-hinge L-BFGS
  (`05_optimize_hinge.py`, 20 iterations) reached max `+9.18e-6` but reduced
  positive unordered pairs from 1,165,101 to 1,097,023; still not strict.
  Scale sweep (`07_scale_sweep.py`): scaling block columns by t=20 gives
  normalized max `+1.62e-8` (smallest), but raw max `+646` and still
  1,142,414 positive unordered pairs.  **Rank 120 was NOT reached.**
  Alternate rank-153 lift (`C7^2 boxtimes C7^2`, 14 cliques + rank-10 witness)
  has much worse truncations (normalized max `+0.56` at k=120; rank-153 full
  lift is strict).  Structural reason within the block-disjoint family:
  keeping the 98 block dimensions fixed, cross-clique non-edges force 49
  mutually-negative clique vectors, which need rank >=48 by the Phase-0
  obtuse-rank lemma; so block-diagonal truncations cannot go below 146
  without coupling blocks.
- Finite-level rank values are not `Theta(C7)` bounds.  No all-`n` power law
  `r_+(C7^{2k}) <= 11^k - 1` or `r_+(C7^4) <= 120` is claimed; k<=120 is
  currently **not certified** (open negative numerical result).

## 1. Objects

### 1.1 Clique cover of `C7^d`

`C7` has no triangles, so its cliques are vertices and edges.  In the strong
product `C7^d`, a clique is contained in a box
`a + {0,1}^d` (`a in Z7^d`, coordinates mod 7); maximal cliques are these
`2^d`-boxes.  `bar_chi(C7^d)` is the minimum number of boxes covering
`Z7^d`.  Our explicit construction for `d=3` is the index-7 subgroup
```
S = { a in Z7^3 : a1 + 2 a2 + 3 a3 = 0 mod 7 },   |S| = 49.
```
For every `v`, some `delta in {0,1}^3` gives `delta1+2 delta2+3 delta3 = f(v)`
mod 7 (subset sums are 0,1,2,3,3,4,5,6 = all residues), so `v = a+delta` with
`a in S`.  The LP with the 21 valid slice constraints
`sum_{boxes meeting slice (k,t)} x_a >= 14` has optimum 49, matching the
explicit cover.

### 1.2 Block-simplex lift

If `H1` has a cover by `m` cliques `C_i` and `H2` has a strict Gram/vector
coloring `W(z)` of rank `s` with `W(z).W(w) <= -eps < 0` on non-edges, then
`H1 boxtimes H2` has a strict Gram matrix of rank `m*s + (m-1)`:
for `p in C_{c(p)}`, set
```
v_{p,z} = ( 0,..., alpha W(z) in block c(p),...,0 ; beta S_{c(p)} )
```
with `S_i` `m` vectors in `R^{m-1}` with pairwise negative inner products
(e.g. regular simplex).  For different cliques the block parts are orthogonal
and only the simplex part `-beta^2/(m-1)` (or our integer negative values)
remains; for the same clique, a non-edge of the strong product must have
`z,w` a non-edge of `H2`, giving `alpha^2 W(z).W(w) + beta^2 ||S_c||^2 <0`
after choosing `beta` small relative to `eps/||S_c||^2`.

For `C7^4 = C7^3 boxtimes C7`, `m=49`, `s=2`, rank `= 49*2 + 48 = 146`.
For comparison, `C7^2 boxtimes C7^2` with the certified rank-10 witness gives
`14*10+13 = 153`, and `C7 boxtimes C7^3` with rank-41 witness gives
`4*41+3 = 167`; the `C7^3` cover/`C7` split used here is best among these.

### 1.3 Exact integer witness construction (script 02)

- `W(z) in Z^2` are rounded regular-heptagon directions at radius `10000`.
  Exact integer Gram: every non-edge of `C7` (cyclic distance 2 or 3) has
  `W(z).W(w) in [-90,100,000, -22,245,899]`; diagonal norms positive and rank 2.
- Integer simplex vectors `S_c in Z^{48}`:
  `S_c = 49 e_c - 1` for `c<48`, and `S_{48} = -1`.
  Diagonal norms are `2351` (`c<48`) or `48` (`c=48`); off-diagonal inner
  products are in `[-50,-1]`, all negative.  `W` non-edge magnitude `>2351`.
- `V in Z^{2401 x 146}` assembled with block `c(p)` equal to `W(z)` and simplex
  part `S_{c(p)}` (no square-root normalization needed: positive diagonal
  scaling preserves all signs and rank).
- Verification: structural all-pairs formula checked on 200 random pairs
  against direct dot products; full 2401x2401 integer Gram has positive
  diagonal `[99,993,674, 100,009,372]`; ordered non-edge entries all negative,
  max `-1`, min `-90,099,952`; unordered non-edge count `2,785,160`.
- Exact rank: columns `<=146` and Gaussian elimination mod
  `1,000,000,007`, `1,000,000,009`, `998,244,353` all give rank `146`, so
  `rank_Q=146`.

## 2. Laws / claims table (Phase 1)

| item | status | evidence |
|---|---|---|
| `bar_chi(C7^2)=14` | computer-assisted exact | HiGHS MILP in `01`, optimal, gap 0 |
| `bar_chi(C7^3)=49` | proved + computer-assisted | slice counting lower `ceil(7*14/2)=49`; explicit kernel cover 49; LP with slice cuts =49 |
| rank-146 strict Gram for `C7^4` | computer-assisted exact | integer `V`, all nonedges negative, rank mod primes =146; `outputs/02_lift_C7_4.json`; lead independently verified |
| `r_+(C7^4)<=146` | proved from witness | positive diagonal scaling normalizes to diag 1, same rank and strict signs |
| `r_+(C7^4)>=107` | proved from known `alpha(C7^4)=108` | `alpha<=1+r_+` (Phase 0 Lemma 3.1) |
| spectral truncations k=145..107 | numerical falsified strict feasibility | max non-edge positive for all tested k; `03_truncation_probe.json` |
| rank-120 optimization | not reached yet (initial 20-iter pass) | see section 3; will update with hinge optimizer |

## 3. Optimization / improvement below 120

We want a rank `k<=120` strict Gram matrix (target `r_+<=120`; lower bound
107).  Starting points tested:

1. **Spectral truncation of rank-146 lift** (`03_truncation_probe.py`):
   top-k eigenvectors of `V V^T`, then row-normalized.  Values:
   `k=146`: max nonedge `-1.0e-8` normalized (strict);
   `k=145`: `+1.67e-9`; `k=144`: `+6.30e-6`; `k=140`: `+3.50e-6`;
   `k=128`: `+4.68e-6`; `k=120`: `+5.71e-6` (positive ordered count
   2,330,202; 1,165,101 unordered); `k=115`: `+5.45e-6`;
   `k=110`: `+5.26e-6`; `k=107`: `+4.86e-6`.
   All `k<=145` tested are infeasible strict.
2. **20-iteration L-BFGS logsumexp pass** (`04_optimize_truncated.py`,
   `k=120`, betas 2e4..2e6, 5 iterations each): max `+5.71e-6` initially,
   `+6.40e-6`, `+5.72e-6` after stages; positive ordered pairs 2,330,202 ->
   2,278,942; not strict.  Saved `outputs/opt_V_C7_4_k120.npy` (this is a
   non-feasible iterate, not a witness).  Message to lead: **`k<=120` is NOT
   yet feasible**; rank 120 remains open.
3. **Fixed `04_optimize_truncated.py` rerun** (20 iterations, `outputs/04_optimize_k120.json`):
   final max `+5.7225987526e-6`, 2,278,942 ordered positive pairs; not feasible.
4. **Squared-hinge L-BFGS** (`05_optimize_hinge.py`, 20 iterations, betas/margins
   0,5e-7,1e-6,2e-6): max `+9.1756e-6`, positive unordered pairs
   1,165,101 -> 1,097,023; not feasible.  Saved
   `outputs/hinge_V_C7_4_k120.npy` (non-feasible iterate).
5. **Alternate rank-153 lift** (`06_alt_lift_153.py`, `C7^2 boxtimes C7^2`):
   full rank-153 lift strict (max non-edge `-4.516e-5`), but truncations have
   normalized max `+0.560` at k=120, `+0.000443` at k=140, `+0.000429` at
   k=146; far worse than the rank-146 lift truncations.  `alt_lift_C7_4_rank153.npy`
   saved; not feasible at k<=120.
6. **Block/simplex scale sweep** (`07_scale_sweep.py`): multiplying the 98
   block columns by t (simplex fixed) while keeping the full rank-146 lift
   strict; at t=20 the rank-120 truncation normalized max is `+1.615e-8`
   (smallest; raw `+646.04`), positive unordered pairs 1,142,414; t=5 gives
   `+2.39e-7`; t=2 gives `+1.36e-6`.  All still have positive raw signs.
   (When blocks are orthogonal, cross-clique non-edges force 49 mutually
   negative clique vectors; rank>=48 for the simplex part, so a purely
   block-diagonal truncation cannot go below 98+48=146.)

**Bottom line:** rank 120 is a strong open optimization target; neither
truncation nor short smooth optimization reached it.  The best certified value
remains `r_+(C7^4) <= 146` with lower bound 107.

## 4. Single missing lemma (Phase 1)

A strict rank-`k` Gram matrix for `C7^4` with `k<=120` (or any explicit power
law controlling `r_+(C7^{2k})`).  Concretely: find `V in R^{2401 x 120}` with
`V V^T` having diagonal `>0` and all 2,785,160 non-edge inner products `<0`;
or prove impossible by a low-rank/SDP certificate.  The spectral truncations
show the rank-146 lift is within `~6e-6` normalized of feasibility at k=120,
so the obstacle is quantitative (1.16M slightly-positive pairs), not a known
rank barrier.

## 5. Reproduce / paths

All paths under
`.../runs/phase1/pod_a_algebraic/agents/c7-a-w1/`:
```
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/01_clique_cover_c7_3.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/02_lift_C7_4.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/03_truncation_probe.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/04_optimize_truncated.py 120 20
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/05_optimize_hinge.py 120 20
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/06_alt_lift_153.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/07_scale_sweep.py
```
Outputs: `outputs/01_clique_cover_c7_3.json/.log`,
`outputs/02_lift_C7_4.json/.log`, `outputs/witness_C7_4_rank146.npy`,
`outputs/03_truncation_probe.json/.log`, `outputs/trunc_V_C7_4_k*.npy`,
`outputs/04_optimize_k120.json/.log`, `outputs/opt_V_C7_4_k120.npy`,
`outputs/05_hinge_k120.json/.log`, `outputs/hinge_V_C7_4_k120.npy`,
`outputs/06_alt_lift_153.json/.log`, `outputs/alt_lift_C7_4_rank153.npy`,
`outputs/07_scale_sweep.json/.log`.
Phase-0 deliverables remain at
`runs/phase0/pod_a_algebraic/agents/c7-a-w1/` (read-only from this phase).
