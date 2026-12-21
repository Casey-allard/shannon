# c7-l-w2 — Phase 1: arithmetic/dissociated linear codes, push and algebraic alternatives

Worker `c7-l-w2`, Pod L (`task-56`). Phase 0 report:
`runs/phase0/pod_l_lower/members/c7-l-w2/`; Phase 0 synthesis, OBJECT §6.1,
BLOCKER §3(4), §5(c) read. No non-Phase-1 path was modified.

## 1. Systematic-form reformulation (new, proved)

Let `B_m = {-1,0,1}^m`. For `L = n - m`, any `[n, n-m]_7` linear code with an
information set of size `L` is, after permuting coordinates,
`H = { (u, uB) : u in F_7^L }` for an `L x m` matrix `B` over `F_7`.
Since `H` is linear,

```
H cap B_n = {0}  <=>  for all nonzero u in B_L:  uB not in B_m.       (*)
```

Thus `D_7(m) >= n` with `L=n-m` iff such a `B` exists. The search space is
`F_7^{L m}` with `(3^L - 1)` explicit constraints, and it is exactly the
original systematic generator form of a box-avoiding linear code. This is the
form used in `scripts/systematic_search.py`.

## 2. Exact finite witnesses found in Phase 1 (all independently re-checked)

`verify_phase1.py` checks all `3^L - 1` nonzero `u in B_L` directly.
Output: `outputs/phase1_summary.json`.

| (m,L) | n | bad u count | size of H |
|:--:|:--:|:--:|:--:|
| (4,6) | 10 | 0 | 7^6=117649 |
| (5,7) | 12 | 0 | 7^7=823543 |

For (5,7), `D_7(5)>=12` was already known by the direct-sum block
construction (two 5-blocks + one 2-block). The new matrix is a different,
verified systematic witness (`sys_m5_L7_n12.json`). `sys_m4_L6_n10.json`
also gives a systematic witness for the known `D_7(4)=10`. The trivial
small cases (m,L)=(2,3),(3,4) were solved in <0.01s by the same script.

## 3. `D_7(5) in {12,13}` — NOT decided

- Lower bound 12 is proved (direct sum; also systematic witness).
- Upper bound 13 is the theta cap `floor(5*2.606193906)=13`; counting gives 14.
- **No 13-vector witness was found.** Systematic simulated annealing
  (`systematic_search.py`, exact bad-u objective, with penalties excluding
  zero rows, `+/-`-duplicate rows, and row dependencies) reached the best
  residual **R = 8** bad domain vectors (4 pairs `{u,-u}`) in a 25 s run
  (`outputs/sys_m5_L8_n13_pen2_seed12.txt`; cleaned in
  `outputs/best_m5_L8_R8.json`). This state is a strict 1-entry local
  minimum. Without those penalties the search falls into trivial
  degeneracies (`R=2` from `row_i = +/- row_j`, or `row_i in B_5`, or
  `row_i = 0`, or a 3-term dependency among rows); those are NOT evidence.
  Thus the best honest residual for a *nondegenerate* 5x8 matrix is R=8.
- **MILP cutting-plane formulation** (`scripts/milp_cut.py`): exact
  linearisation of each disjunctive constraint `uB not in B_5` via integer
  `s=7q+r`, binaries marking `r in {0,1,6}`, and `sum_j bad_j <= 4`; solved
  lazily on violated `u`. It did not converge in the time tried (validation
  on the known feasible `m=5,n=12` also stayed at "undecided" after 8 cuts,
  591 active constraints, 70 s), so no infeasibility proof was obtained.
- **Exact exhaustive search is still open.** A full MILP with all 6560
  disjunctions is large; a naive branch-and-bound is not completed. The
  earlier row-type count reduction (`scripts/setcover_rows.py`) is
  **INVALID for exact conclusions**: `S_r` depends on the actual coordinate
  signs/permutations of the row, not only on the coefficient multiset; a
  row's type determines its active set only up to a permutation of the
  universe. Replacing rows by type representatives independently is not
  sound, and the program immediately produced false negatives on known
  feasible cases `(L,m)=(7,5),(6,4),(4,3)`. Its outputs
  (`setcover_L8_m5_*.json`, `setcover_L11_m7_*.json`) are retained only as a
  documented failed approach and **must not be cited as upper bounds**.

## 4. Pushing density above 2.5 — no improvement found

Known: `D_7(m) >= floor(5m/2)` for all m (unconditional direct sums),
`D_7(m) <= floor(2.606193906... m)` (theta), and
`3/5 <= R_lin <= log_7 theta = 0.6162986960...`.

To beat the linear rate `7^{3/5}=3.2140958497`, one needs some `m` with
`D_7(m) > floor(5m/2)`. First candidates and Phase-1 status:

| m | target n | ratio n/m | status |
|:-:|:-:|:-:|:--|
| 5 | 13 | 2.6 | open; best heuristic residual R=8 (no witness) |
| 7 | 18 | 2.571 | open; systematic SA 75s seeds reached R=216,260 bad u; no witness (`sys_m7_L11_n18_seed*.txt`) |
| 9 | 23 | 2.556 | not reached computationally; only 22<=D_7(9)<=23 known |
| 10 | 26 | 2.6 | not reached computationally; 25<=D_7(10)<=26 |

So Phase 1 produced **no linear-code lower bound above 7^{3/5}=3.2140958497**.
All-n density needed for the theta limit is
`D_7(m)/m -> 1/(1-log_7 theta) = 2.606193906097783...`; block density 2.5
leaves a gap 0.106193906... per dimension. This remains the missing lemma.

## 5. Arithmetic/algebraic alternatives (small tests; no rate gain)

- **Cyclic/power family** (from Phase 0; exhaustive over all monic
  irreducibles): fails for `(m,n)=(2,5)` [21], `(4,10)` [588], `(5,12)` [3360],
  `(5,13)` [3360]; works only for `(3,7)` [20, `f=t^3+t^2+t+2`]. Already
  recorded; no new positive family.
- **Affine cosets / subspaces avoiding the width-2 difference box.**
  A coset `a+H` is independent iff `H cap D_n = {0}` with
  `D_n={-2,-1,0,1,2}^n`, since `B_n-B_n=D_n`. Hence the coset trick is
  strictly stronger than `H cap B_n={0}` for the same `H`: it can only shrink
  the allowable linear dimension (it never raises the linear rate).
  Tests: in `F_7^2` no line avoids `D_2` (8 lines checked); in `F_7^3`
  exactly 8 of 57 lines avoid `D_3` (e.g. `span{(1,2,3)}`), so a 7-point
  coset code in `C7^3` exists but rate `7^{1/3}=1.913` is far below
  `7^{3/5}`. Exhaustive over all `7^6=117,600` `3x2` matrices: **no** `B`
  maps `D_3\{0}` outside `D_2`, so no codim-2 dimension-3 subspace in
  `F_7^5` avoids the width-2 box. No all-n coset family improves 2.5.
  Source: `scripts/verify_phase1.py`, `outputs/phase1_summary.json`.
- **Quadratic forms / trace-polymer fibres / Reed–Solomon-type nonlinear
  images** were not tested to a positive constuction. Structural screen:
  a fiber of `r` independent scalar equations in `F_7^n` has about
  `7^{n-r}` points; even ignoring independence, to stay below
  `theta^n = 7^{0.616298696 n}` requires `r/n >= 1-log_7 theta = 0.383701304`.
  Any such family that reached rate theta would need an
  `0.383701n`-codimension nonlinear system whose fibers are exactly
  independent. No candidate or all-n theorem was found; this is open.
- **General upper bound attempt.** Combinatorial Nullstellensatz /
  Alon–Füredi: if `H` has codimension `m` and avoids `B_n\{0}`, all `m`
  linear forms `L_j` defining `H` vanish only at `0` on `B_n`, and
  `P(x)=prod_j (1 - L_j(x)^6)` has degree `6m`, vanishes on `B_n\{0}` and
  is nonzero at `0`. The Alon–Füredi grid bound gives `6m >= 2n`, i.e.
  `D_7(m) <= 3m`. This is weaker than counting (`2.807m`) and theta
  (`2.606193906m`); **no bound below the Lovász theta cap was proved**.

## 6. Bottom line

- Phase-1 proved no new corridor value; no finite claim is a Theta proof.
- New valid content: systematic reformulation `(*)`; verified systematic
  witnesses for `(m,L)=(4,6)` and `(5,7)`; exact best nondegenerate 5x8
  residual `R=8` (honest open status for `D_7(5)`); MILP formulation; a
  corrected warning that the row-type set-cover reduction is invalid; small
  affine/coset negative results; and the all-n density requirement restated.
- **Blockers:** decide `D_7(5)` (12 vs 13), or prove
  `D_7(m) <= (5/2+o(1))m`; or find any `m` with `D_7(m)>floor(5m/2)`.
  Next: complete exact search (`D_7(5)` with symmetry/canonical augmentation
  or full MILP/SAT); test `D_7(7)>=18`; find a linear-subspace-specific
  Fourier/Delsarte bound below `log_7 theta`.

## 7. Files

- `scripts/systematic_search.py` — SA over systematic `L x m` matrices;
  validated on (2,3),(3,4),(4,6),(5,7). **Important:** its penalty excludes
  zero rows, row `+/-` duplicates and row dependencies; `best_R` includes
  these penalties.
- `scripts/milp_cut.py` — exact cutting-plane MILP formulation (unfinished).
- `scripts/setcover_rows.py` — **invalid type relaxation** (see §3 warning).
- `scripts/verify_phase1.py` — final exact witness/residual verification.
- `outputs/phase1_summary.json` — main verified summary.
- `outputs/best_m5_L8_R8.json` — best n=13 residual state and its 8 bad `u`.
- `outputs/sys_*`, `outputs/setcover_*`, `outputs/milp_*` — raw logs.

All runs: `CUDA_VISIBLE_DEVICES=""`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs, network, git, compiled artifacts or writes outside this member dir.
