# qd-p1-w05 — exact rational redundancy analysis (blocker 3)

**Pod:** Pod 1 — quantum upper (`alpha*(C7⊠²) ≤ 10`)  
**Tree / task:** `tree-a7e8c2de89848c9d` / `task-35`  
**Source (read-only):** prior round-2 `lq-p4u-w06` m=11 K-lift export:
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/`

## Bottom line

I independently reloaded the 44 inequality rows and 53 equality rows of the
m=11 degree-4 K-lift export and redid the linear algebra **exactly over Q**
(sparse `Fraction` Gaussian elimination, exact integer load, exact Fraction
witness substitution over all 4,957 columns; no float rank is used for any
claim).

**The prior shorthand "23 of 44 inequalities are rank-redundant" is rank
arithmetic, not an inequality-redundancy certificate.**  `rank_Q(A_ineq)=21`,
so relative to any 21-row row-space basis 23 rows are linearly peripheral —
but **no linearly independent inequality subset can preserve the feasible
set**, because all 19 rows of the irredundant set `S19` are conically essential
and those 19 rows are themselves linearly dependent (`rank_Q(S19)=18`).

Correct exact counts:

| object | count |
|---|---:|
| inequality rows in export | 44 |
| equality rows in export | 53 |
| `rank_Q(A_ineq)` | **21** |
| `rank_Q(A_eq)` | **27** (confirmed) |
| `rank_Q([A_eq; A_ineq])` | **44** |
| `dim(rowspace(A_eq) ∩ rowspace(A_ineq))` | **4** |
| greedy 21-row row-space basis of `A_ineq` | 21 kept, 23 peripheral (signed reconstruction) |
| **inequality-only nonnegative reduction** | **32 kept, 12 implied** (exact nonnegative integer witnesses) |
| **minimal feasible-set-preserving set using the model's equalities** | **19 kept, 25 implied** (exact nonnegative rational witnesses; all coefficients integers, denominators 1, hence divide 8) |
| rank of the 19-row essential set | **18** (so it is linearly dependent) |
| equality rows dependent | **26** = 18 identically-zero rows + 8 nonzero dependencies |
| combined dependency count `97 - 44` | **53** = 26 equality-only + 23 inequality-only + **4 mixed** |

## Deliverables

- [`scripts/redundancy.py`](scripts/redundancy.py) — deterministic standalone
  script; reloads the read-only prior export, verifies its SHA-256 hashes, and
  runs all exact checks.
- [`outputs/redundancy_report.json`](outputs/redundancy_report.json) — full
  machine-readable report: counts, exact rational witnesses, equality
  reconstruction, exact combined-overlap identities, separation points, and
  32 boolean exact checks (all `true`).
- [`outputs/minimal_inequalities.npz`](outputs/minimal_inequalities.npz) —
  exact integer rows, row-index maps, rational numerator/denominator matrices
  for all reconstructions and witnesses, and exact rational separation points.
- `outputs/run_stdout.txt` — captured successful run log.

Run from this directory (takes well under 2 minutes):

```bash
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/redundancy.py
```

Output hashes from the final run:

- `outputs/redundancy_report.json`:
  `13b9c87d3597f7594dfa427eb92d577773556e8da86b8386927a9e7309d4c1e9`
- `outputs/minimal_inequalities.npz`:
  `0feceebc5cc098ab2585597c691074e178a432337fefc1241292527410cf0751`

## Exact witness format

All inequality rows are written as `a_j^T x ≤ b_j` (`A_ineq` row `j`,
`b_ineq[j]`; only `b_ineq[1]=1`, all others 0). All equality rows are
`e_k^T x = 0` (`A_eq` row `k`, all `b_eq[k]=0`).

A dropped inequality row `d` is certified redundant by rational coefficients

```
a_d = sum_{j in kept_ineq_rows} lambda_j * a_j
      + sum_{k in equality_rows_used} mu_k * e_k
b_d >= sum_j lambda_j * b_j
```

with **`lambda_j >= 0`** (nonnegative, rational) and **`mu_k in Q` free**
(equalities are two-sided). Exact verification in the script is by `Fraction`
substitution over all 4,957 columns: the sparse combination equals the target
row identically, every `lambda_j >= 0`, and `b_d - sum lambda_j b_j >= 0`.

- In JSON, nonzero rational entries are strings `"numerator/denominator"`
  with positive denominator.
- In the NPZ, each rational matrix is stored as integer numerator and positive
  integer denominator arrays with the same shape. Column order is the
  corresponding kept-row-index array; row order is the corresponding
  dropped-row-index array (both documented in `npz_key_conventions` in the
  report).

For the 19-row reduction, the only equality rows ever needed are the four
low-variable equality rows:

- `A_eq[0] = -b_0` (column 11)
- `A_eq[1] = -b_1` (column 12)
- `A_eq[2] = -b_4` (column 15)
- `A_eq[27] = -L + L_b`, where `L = a_0 + 4a_1 + 4a_2 + 4a_3 + 4a_4 + 8a_5 + 8a_6 + 4a_7 + 8a_8 + 4a_9`
  and `L_b = b_0 + 4b_1 + 4b_2 + 4b_3 + 4b_4 + 8b_5 + 8b_6 + 4b_7 + 8b_8 + 4b_9`.

### Example witnesses (integers; all 25 are in the report/NPZ)

- Row 3 (`-A`, duplicate of row 4) = `4·row10 + 4·row14 + 4·row18 + 4·row22 + 8·row26 + 8·row30 + 4·row34 + 8·row38 + 4·row42` (all retained singleton `-a_i` rows).
- Row 0 (`-p`) = `row2 + row6 + 4·row10 + 4·row14 + 4·row18 + 4·row22 + 8·row26 + 8·row30 + 4·row34 + 8·row38 + 4·row42`.
- Row 7 (`-b_0`) = `A_eq[0]` (equality multiplier `mu_0=1`, `lambda=0`).
- Row 5 (`-L+b_0`) = `row6 + Σ_{i=1..9} c_i·row(a_i singleton) - A_eq[0]` with `c=(c_1,…,c_9)=(4,4,4,4,8,8,4,8,4)`.
- Row 13 (`-L+b_2`) = `A_eq[27] + A_eq[0] + 4·A_eq[1] + 4·A_eq[2] + 3·row15 + 4·row19 + 8·row27 + 8·row31 + 4·row35 + 8·row39 + 4·row43`.
- All 25 minimum-set witness coefficients are integers (max denominator 1,
  which divides 8). The equality-only reduction uses no equality rows and its
  12 witnesses also have integer coefficients.

## Row index sets

- **`S19` — minimal feasible-set-preserving inequality rows (with equalities):**
  `[1, 2, 6, 10, 14, 15, 18, 19, 22, 26, 27, 30, 31, 34, 35, 38, 39, 42, 43]`
  (19 rows: row 1 `49p≤1`, row 2 `-p+L≤0`, row 6 `-a_0≤0`, the nine
  `-a_i≤0` singletons for `i=1..9`, and the seven retained `-b_i≤0`
  singletons for `i∈{2,3,5,6,7,8,9}`).
- **`D25` — the 25 rows implied modulo equalities:**
  `[0, 3, 4, 5, 7, 8, 9, 11, 12, 13, 16, 17, 20, 21, 23, 24, 25, 28, 29, 32, 33, 36, 37, 40, 41]`.

  For every row in `S19` the report also gives an **exact rational separating
  point** (21 low variables `[p,a_0..a_9,b_0..b_9]`) satisfying all equalities
  and all other 18 rows of `S19` while strictly violating that row. Hence no
  row of `S19` can be dropped; `S19` is exactly the minimal subset preserving
  the linear feasible set given the equalities.

- **Inequalities-only reduction (no equality rows in the derivation):**
  `S32 = complement of D12` where
  `D12 = [0, 3, 4, 8, 12, 16, 20, 24, 28, 32, 36, 40]`; 32 kept, 12 implied by
  exact nonnegative integer witnesses on `S32` alone.
- **Canonical greedy 21-row row-space basis `B21`:**
  kept `[0, 2, 3, 5, 8, 9, 12, 13, 16, 17, 20, 21, 24, 25, 28, 29, 32, 33, 36, 37, 41]`,
  peripheral `D23 = [1, 4, 6, 7, 10, 11, 14, 15, 18, 19, 22, 23, 26, 27, 30, 31, 34, 35, 38, 39, 40, 42, 43]`.
  Exact signed rational coefficients reconstruct all 44 rows in this basis
  (see `rank_basis21_all` in the NPZ and `rank_basis_21.all44_exact_reconstruction`
  in the report). These are **row-space** identities only, not feasible-set
  certificates. A numerical HiGHS screen finds a nonnegative modulo-equality
  witness for only 4 of these 23 rows (`4,7,11,23`); the other 19 include
  conically essential rows. Using the greedy 21-row set to "remove 23
  inequalities" would change the feasible set.

## Equalities and combined redundancies

- `A_eq`: 53 rows, exact rank 27. Canonical greedy kept rows:
  `[0,1,2,3,4,5,6,7,8,9,10,11,12,14,16,18,20,22,24,26,27,38,40,42,44,46,48]`.
  Dropped 26 rows:
  `[13,15,17,19,21,23,25,28,29,30,31,32,33,34,35,36,37,39,41,43,45,47,49,50,51,52]`.
  The 18 identically-zero equality rows are
  `[13,15,17,19,21,23,25,28,29,30,31,32,33,34,35,36,37,52]`; the 8 nonzero
  dependent rows are `[39,41,43,45,47,49,50,51]` (rows 39/41/43/45/47/49/51
  are exact halves of 38/40/42/44/46/48/50, plus row 50).
  Exact rational reconstruction coefficients for all 26 dropped rows are in
  the report/NPZ (`equalities.witnesses`, `eq_recon_dropped_num/den`).
- Combined `[A_eq; A_ineq]` has rank **44**, four less than `27+21=48`.
  Explicit 4-dimensional intersection basis:
  - `A_eq[0] = A_ineq[7] = -b_0`,
  - `A_eq[1] = A_ineq[11] = -b_1`,
  - `A_eq[2] = A_ineq[23] = -b_4`,
  - `A_eq[27] = A_ineq[5] - 4A_ineq[11] - 4A_ineq[15] - 4A_ineq[19] - 4A_ineq[23] - 8A_ineq[27] - 8A_ineq[31] - 4A_ineq[35] - 8A_ineq[39] - 4A_ineq[43]`
    (mixed-sign row-space identity: not a conic implication).
- Numerical HiGHS feasibility screens (explicitly numerical, not exact):
  `eq27` is in neither the positive nor negative cone of the inequality rows;
  no kept equality row is droppable given the other 26 equalities + all
  inequalities (rows 0,1,2 have one conic direction feasible, the opposite
  infeasible; all other kept equality rows are infeasible in both directions).
  Exact rowspace/dependency statements are over Q; conic non-implication for
  equalities is supported by these LP statuses.

## Scope / honesty

- This seat certifies exact linear-algebra and inequality-cone redundancy
  facts for the exported m=11 K-lift. It makes **no** new SDP bound, no
  `alpha*(C7⊠²) ≤ 10` claim, and does not modify any prior/pod artifact.
- The 19-row minimal set is minimal for the **full linear constraint system**
  (equalities retained; PSD blocks unchanged and not needed for the
  implication proofs). Any solver should use `S19` (or `S32` if equalities are
  not allowed in the derivation), not a greedy 21-row row-space basis.
