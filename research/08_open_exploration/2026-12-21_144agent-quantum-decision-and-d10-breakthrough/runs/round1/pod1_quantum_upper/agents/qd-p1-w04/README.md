# qd-p1-w04 — Blocker 1: exact-zero bloat, 552 missing zero rows, and derived sum-rule equalities (m=11)

**Status: computer-assisted exact structural cleanup complete. No SDP solve and no
bound/certificate claim.** Pod 1 / tree `tree-a7e8c2de89848c9d` / shared `task-35`.
All writes are inside this agent directory; the prior Round-2 export is read-only.

## What was done

Read-only source: prior `runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/`
(hashes re-checked against its own `SHA256.json`, all match). Variables are the
4,957 real parameters of the as-built full-K degree-4 lift: old 392 + X 20 +
E 1,463 + T 3,082 (offsets old 0, X 392, E 412, T 1875).

### 1. Explicit-zero audit / cleaned matrices

| matrix | shape | stored nnz | true nnz | explicit zeros |
|---|---:|---:|---:|---:|
| `A` | 19,593×4,957 | **749,500** | **269,877** | **479,623** |
| `A_eq` | 53×4,957 | 262,721 | **955** | 261,766 |
| `A_ineq` | 44×4,957 | 218,108 | **251** | 217,857 |
| PSD rows (0..19,495) | 19,496×4,957 | 268,671 | 268,671 | 0 |

The 53 equality rows and 44 inequality rows were stored dense in the source CSC
export. `clean_A.npz`, `clean_A_eq.npz`, `clean_A_ineq.npz` re-store only the true
nonzeros (`clean_A = vstack(PSD rows, clean_A_eq, clean_A_ineq)`, no explicit
zeros). `b_eq=0`, `b_ineq` has a single nonzero (`1` at row 1), `b` has 2 nonzeros
(one PSD constant `1`, one inequality `1`), `q` has one nonzero (`-1` at `p`).

### 2. The 552 missing exact zero rows (verified)

For a confusable different-message site pair `(b,c)` (i.e. `msg(b)≠msg(c)` and
vertices equal/adjacent), `A_c A_b = 0`; cyclicity of `τ = Tr/d` then gives
`X[b,c]=τ(A_b H² A_c)=0`, `E[b,c]=τ(A_b B_0(Q0)² A_c)=0`,
`T[b,c]=τ(A_b H B_0(Q0) A_c)=0`. The as-built lift only hard-coded the
Q0-specific subset (`e_zero` 162 orbits, `t_zero` 84 orbits).

* **X: 3 orbits** ids `[0,1,4]` (orbit keys `[0,0,0],[0,0,1],[0,1,1]`),
  columns `[392, 393, 396]` (3 real columns).
* **E: 177 extra orbits**, 177 real parameter columns (15 swap-fixed orbits
  contribute 1 column each; 162 paired orbits contribute 2 columns per pair).
  Orbit ids and columns are listed in `outputs/cleanup_report.json`
  (`missing_zero_rows.E.orbit_ids`, `.parameter_columns`,
  `.orbit_to_parameter_columns`).
* **T: 186 extra orbits**, 372 real parameter columns (2 per complex orbit).
  Orbit ids and columns are in the same field of the report.

Total **3 + 177 + 372 = 552 independent unit rows** (exact rank 552). They are
rows 53..604 of `E_aug_core_778.npz` and of `E_aug_full_793.npz`.

### 3. Derived sum-rule equalities

Using `H = Σ_u A_{i,u}` for every message `i` and cyclicity of `τ`:

* **X single-index sum**: `Σ_u X[(i,u),c] = τ(H³ A_c)` independent of `i`
  (equivalently `Σ_d n_d X_same(d) = Σ_d n_d X_diff(d)`): **1 row**.
* **E single-index sums**: `Σ_u E[(i,u),c]=τ(H B_0² A_c)` independent of `i`;
  `Σ_v E[b,(j,v)]=τ(A_b B_0² H)` independent of `j`: **56 unique real rows**.
* **T single-index sums**: `Σ_u T[(i,u),c]=τ(H² B_0 A_c)` independent of `i`;
  `Σ_v T[b,(j,v)]=τ(A_b H B_0 H)` independent of `j`: **116 rows** (56 + 60).
* **Core single-index set = 173 candidate rows, exact rank 167** (over Q). This
  matches `w14`'s 173-row sum-rule basis exactly (verified: mutual containment,
  both rank 167, rank of union 167).
* **Cross relations (extra, derived here)**: double sums over both indices
  collapse one `Σ_v A_{j,v}=H` factor, giving
  `Σ_{u,v} E[(i,u),(j,v)] = τ(H² B_0²) = Σ_{w,w'∈Q0} X[(0,w),(0,w')]`
  (5 rows) and
  `Σ_{u,v} T[(i,u),(j,v)] = τ(H³ B_0) = 4·Σ_u X[(0,u),(0,0)]`
  (10 rows). These are **15 more candidate rows adding 3 independent rows**;
  the combined **188-row set has exact rank 170**.

Rows are exported in both conventions: `sumrule_rows_*.npz` and
`E_aug_*.npz` store integer `c`-rows with `c·x = 0`; the matching
`A_eq_aug_*.npz = -E_aug_*` conforms to the source convention `A_eq x = 0`.

### 4. Exact rank over Q and honest variable count

Exact rational sparse RREF over Q (`Fraction`) of all augmented equality rows:

| system | rows (53 old + 552 zero + sumrules) | rank over Q | nullity / free variables |
|---|---:|---:|---:|
| old 53 rows only | 53 | 27 | 4,930 |
| old + 552 zero rows | 605 | 579 | **4,378** |
| + core 173 sum-rule rows | 778 | **746** | **4,211** |
| + 15 cross relations | 793 | **749** | **4,208** |

The previous estimate "4,954 vars / 17-X" only removed the 3 X zero coordinates
(4,957−3=4,954). It ignored the 177 E and 372 T zero coordinates. The honest
counts are **4,378** after removing all 552 zero rows, **4,211** after the core
173 sum-rule rows (167 independent), and **4,208** with the 15 cross relations
(+3 independent). Pivot families (core 167 case): 27 old + 4 X + 231 E + 484 T
= 746; free families: 365 old + 16 X + 1,232 E + 2,598 T = 4,211.

### 5. Inequality audit (correction of the "23 redundant" wording)

44 rows, exact coefficient rank **21**, augmented `[A | -b]` rank **22**. Only
**one exact duplicate pair** exists: rows (3,4), both `a0<=S` with identical
coefficients and rhs (one is removable). The 23/44 coefficient-rank deficiency
is *not* semantic redundancy: all inequalities are supported on the 21
first-level variables `(p,a_d,b_d)`, and e.g. `p>=0` vs `Np<=1` have
proportional coefficient rows but opposite normals and different rhs, so both
are needed. After eliminating equalities, rows 7, 11, 23 (`b0>=0,b1>=0,b4>=0`)
become identically `0>=0` because the closed-orbit equalities force
`b0=b1=b4=0`. All 44 rows are retained in the reduced matrices; nothing is
silently dropped.

### 6. Cleaned equality-eliminated reduced systems

* `system_zero_elim_4378.npz` — 4,378 variables after eliminating old 53
  rows (rank 27) and fixing 552 zero columns; keeps sum-rule rows
  (`E_core_173`, `E_cross_15`, `E_full_188`) and `A_psd`, `A_ineq`, `q`,
  `b_psd`, `b_ineq`. This is the lead/w14 4,378-variable model.
* `reduced_system_core_4211.npz` — 4,211 free variables after exact RREF
  substitution of old + 552 zero + 173 core sum-rule rows. Contains
  `A_psd` (19,496×4,211, 457,880 nnz), `b_psd`, `A_ineq` (44×4,211, 202 nnz),
  `b_ineq`, `q` (one nonzero). No explicit zeros stored.
* `reduced_system_full_4208.npz` — stronger 4,208-variable model including
  the 15 cross relations: `A_psd` 19,496×4,208, 867,404 nnz; `A_ineq` 202 nnz.
* `pivot_parameterization_{zero_only_4378,core_4211,full_4208}.npz` — exact
  rational sparse maps `x = N y` (`pivot_cols`, `free_cols`, COO `N_row`,
  `N_col`, `N_num`, `N_den`; max denominator 8). For each system the identity
  `E_aug · (D·N) = 0` holds **exactly over the integers** (D=lcm denominators;
  residual 0), and the free rows of N are the identity, so N is a nullspace
  basis. `reduced_system_*.npz` stores sparse matrices in a safe
  `allow_pickle=False` format as `{prefix}_data/_indices/_indptr/_shape` CSC
  arrays (load with `scipy.sparse.csc_matrix`), not pickled objects.

**Float caveat.** Equality rows, RREF, N, and all rank claims are exact over Q.
PSD block coefficients in the prior export are float64 algebraic numbers; the
reduced `A_psd` arrays are their float64 images `A_psd @ N_float`. A small
number of tiny entries appear (core: 8,149 entries < 1e-12; full: 9,211;
min abs 3.3e-24) from algebraic cancellations; **no thresholding was applied**,
so a downstream solver should be aware of them. The source PSD rows themselves
have min abs nonzero 1.4e-13.

## Files

Scripts (`scripts/`):
* `common_clean.py` — shared read-only loaders, orbit/zero-column identification,
  sum-rule row generator, exact sparse RREF over Q.
* `gen_sumrule_rows.py` — builds the 188 unique candidate rows (already cached
  in `outputs/sumrule_candidates*.{npz,json}`; `finalize_cleanup.py` recomputes
  them if deleted).
* `finalize_cleanup.py` — end-to-end builder of all outputs and manifest.
* `verify_cleanup.py` — independent verifier (83 checks, all PASS).

Outputs (`outputs/`): `cleanup_report.json` (full machine-readable counts,
lists of orbit ids/columns, pivot lists, derivation formulas), `SHA256.json`
(manifest of all outputs), `clean_A*.npz`, `b*.npy`, `q.npy`,
`sumrule_rows_{core_173,cross_15,full_188}.npz`, `sumrule_labels.json`,
`E_aug_{core_778,full_793}.npz`, `A_eq_aug_{core_778,full_793}.npz`,
`augmented_labels_{core,full}.json`, `pivot_parameterization_*.npz`,
`reduced_system_*.npz`, `system_zero_elim_4378.npz`, and the cached candidates.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w04
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/finalize_cleanup.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/verify_cleanup.py
```

`finalize_cleanup.py` takes ~20 s (60 s more if rebuilding sum-rule candidates
from scratch); `verify_cleanup.py` takes a few seconds and must print
`ALL 83 CHECKS PASSED`.

## Honest open items / non-claims

* No SDP solve was run and **no alpha*(C7⊠2) bound or Farkas certificate is
  claimed**; `max p` remains not equal to `alpha*`.
* The 173/167/4,211 system matches `w14` and the lead's message; the 15 cross
  relations (188/170/4,208) are an additional valid strengthening derived here
  but not included in `w14`'s basis.
* PSD block coefficients remain float64 from the prior export; only the
  equality/rank/pivot structure is exact over Q.
