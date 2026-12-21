# qd-p1-w04 — Round 2: exact equality system for the VQ model

**Status: exact verification + additional valid identities found; no SDP solve or
certificate claim here.** Pod 1 / task-41 / round 2. Only read the VQ model
directory and this session's own files; all writes are in this agent directory.

## 1. Verified VQ equality system (793 rows)

Input `model/VQ_full_Aeq793_all.npz` (all 18 model-file hashes match
`VQ_MODEL_SHA256.json`). It is exactly identical (elementwise) to the Round-1
`E_aug_full_793` (53 old + 552 zero + 188 sum-rule rows).

* shape **793 × 4957**, nnz **16,548** (integer, no explicit zeros).
* rank over F_p = **749** for both p = 1,000,003 and p = 1,000,000,007.
* exact RREF over Q (Fraction, true reduced form): rank **749**, nullity
  **4,208** = 365 old + 14 X + 1,232 E + 2,597 T. Pivot families: 27 old +
  6 X + 231 E + 485 T.
* The model's 749-row subset (`VQ_full_Aeq749.npz` with
  `VQ_eq749_row_indices.npy`) is a subset of the 793 rows and has rank 749
  (mod-p verified); our own greedy 749-row basis is also exported.

## 2. T_4208 exactness verified

`model/VQ_T_4208_float.npz` is a 4957×4208 CSR matrix with 18,745 nonzeros,
all entries in `(1/8) Z` (max fractional part of `8*T` = 0). Checks:

* **E793 @ (8 T) = 0 exactly over the integers** (integer residual 0);
  `E793 @ T` also has max float residual 0.0.
* T's free rows are the identity (8·e_j), and its pivot rows equal
  `-8 * RREF[P, free]` from the exact RREF of E793, so T is exactly the
  rational nullspace basis found in Round 1 (`x = T z`, z ∈ R^4208).

## 3. Search for identities beyond the 188 sum-rule rows

* **Zero-product scan:** expanded all active X/E/T orbits into pure A-words
  over message 0 / Q0 and checked term-by-term zero products. Result: exactly
  the known **552** zero columns (X 3, E 177, T 372) and **no additional
  forced-zero orbits**.
* **Cyclicity/reality search over H and Q0 subset sums:** enumerated 772
  aggregate moments obtained by summing X/E/T over full messages (`H`) and/or
  Q0 cliques `B_a` for all messages, grouped by abstract operator word modulo
  cyclic rotation, S_m relabeling and `B_a B_b = 0 (a≠b)`. This produced 34
  candidate real rows (rank 33); **7 are independent of the known 722 new-var
  rows (188 sum-rule rank 170 + 552 zeros)**.
* The **7 new valid real identity rows** (exact integer, c·x = 0 convention,
  exported in `new_identities_7_exact.npz`; formulas in
  `new_identities_labels.json`):
  1. `Re[ X(B0,B0) − T(H,B0) ] = 0`
  2. `Im[ X(B0,B0) − T(H,B0) ] = 0`
  3. `Im[ E(H,B0) − E(B0,H) ] = 0`
  4. `Re[ E(H,B0) − T(B0,B0) ] = 0`
  5. `Im[ E(H,B0) − T(B0,B0) ] = 0`
  6. `Im[ T(B0,H) ] = 0`
  7. `Im[ T(B1,H) ] = 0`

  Here `B_a = Σ_{u∈Q0} A_a^u`, `B0=B_0`, `H = Σ_u A_i^u`, and e.g.
  `X(B0,B0)=Σ_{b,c∈Q0}X[b,c]`, `T(H,B0)=Σ_{b∈msg0,c∈Q0}T[b,c]`.
  Operator derivations: `X(B0,B0)=τ(B0 H² B0)=τ(H² B0²)=T(H,B0)`;
  `E(H,B0)=τ(H B0³)=τ(B0³ H)=E(B0,H)`;
  `T(B0,B0)=τ(B0 H B0²)=τ(H B0³)=E(H,B0)`;
  `T(B0,H)=τ(B0 H B0 H)` and `T(B_a,H)=τ(B_a H B0 H)` are real by cyclic
  reversal.
* **Rank/free-dim impact:** E793 rank 749/nullity 4208 → E800 = 793+7 rows
  has rank **756** (mod two primes 1000003/1000000007 both 756; exact RREF 756),
  nullity **4,201** (free families 365 old + 14 X + 1,229 E + 2,593 T; pivot
  families 27 old + 6 X + 234 E + 489 T). New-var rank goes 722 → 729.
  The 7 new rows are supported only on X/E/T; old variables (degree ≤3) and
  new degree-4 variables cannot mix because `H=Σ_u A_i^u` preserves word length
  and zero products only kill words. The 2 remaining raw `Re` rows from the
  aggregate moment values `T(B0,H),T(B1,H)` are genuine nonzero moments, not
  identities, and were excluded.

## 4. Exported files (`outputs/`, SHA-256 in `outputs/SHA256.json`)

* `equality_rows_793_exact.npz`, `equality_rows_800_exact.npz` — exact integer
  sparse equality rows (c·x=0 convention, matching model E793), no explicit zeros.
* `new_identities_7_exact.npz`, `new_identities_labels.json` — the 7 new rows.
* `equality_rows_749_basis.npz` + `_indices.npy`,
  `equality_rows_756_basis.npz` + `_indices.npy` — greedy independent row bases.
* `rational_T_4208.npz` (COO `row,col,num,den`, shape, lcm denominator 8) and
  `T_4208_scaled8_integer.npz`; `rational_T_4201.npz` and
  `T_4201_scaled8_integer.npz` — exact rational/pivot parameterizations for
  E793 and E800; both satisfy `E · (8T) = 0` exactly over the integers.
* `round2_cleanup_report.json` — machine-readable verification receipts;
  exploration diagnostics `zero_expansion_scan.json`,
  `subset_search_summary.json`, `subset_search_groups.json`,
  `subset_search_new_rows*.json`, `explicit_new_identities.json`,
  `square_search_summary.json`.

## Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w04
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/round2_finalize.py
```
`scripts/round2_finalize.py` (~29 s) rebuilds all exported equality rows,
parameterizations, report and SHA-256 manifest. Supporting search scripts:
`explore_zero_expansions.py`, `search_subset_identities.py`,
`identify_new_identities.py`.

## Honest caveats

* No SDP solve, primal/dual bound or Farkas certificate was produced in this
  assignment; `alpha*(C7⊠2)` remains undecided in this work.
* The equality/rank/pivot structure is exact over Q; PSD block coefficients in
  the VQ model remain float64 images per the interface and are not touched here.
* The cyclicity search covers sums over full messages and Q0 cliques; it is not
  a claim that all conceivable nonlocal operator identities have been exhausted.
  The 7 new rows are rigorously derived valid identities.
