# qd-p1-w08 — Alternative high-precision solver and conditioning seat (Pod 1)

| Field | Value |
| :--- | :--- |
| Agent | `qd-p1-w08` (worker 08, Pod 1) |
| Pod | `pod1_quantum_upper` — quantum `alpha*(C7⊠²) <= 10` |
| Tree / task | `tree-a7e8c2de89848c9d` / shared task `task-35` |
| Campaign | `research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/` |
| Write scope | only `runs/round1/pod1_quantum_upper/agents/qd-p1-w08/` |
| Status | **diagnostics only; no certificate.** `alpha*(C7⊠²) ∈ {10,11}` remains open. |

## 0. Bottom line (honest)

- **No CLARABEL high-precision certificate was obtained by w08.** After the harness
  restart the lead instructed "FINALIZE now … avoid long solver runs"; w08 did not
  launch further CLARABEL runs. Reference timing (lead `qd-pod1`): direct CLARABEL on
  the cleaned 4,378-var K-lift takes ~15.5 s setup and completes **no iteration within
  75–90 s** wall on this loaded host (prior full-K w06: 577/589 s for 1 iteration,
  `MaxTime`, non-PSD points). So high-precision CLARABEL is not reachable in the
  available window.
- **The m=11 K-lift is numerically FEASIBLE near `p = 1/49`** (lead SCS receipts,
  diagnostic only): un-augmented cleaned model `p = 0.020405447`, `min PSD eig =
  -5.31e-5`; augmented model with all 167 independent sum-rule rows `p = 0.020407797`,
  `min PSD eig = -6.03e-5`. SCS residuals: `eq_resid <= 1.3e-8`, `ineq_viol <=
  3.7e-9`. This is **not** a proof (PSD violated by ~6e-5, inaccurate status) but it is
  strong evidence that no Farkas infeasibility certificate exists for this relaxation
  and that the degree-4 clique-localizer K-lift cannot certify `alpha* <= 10`.
- **Missing degree-4 sum-rule identities were independently derived, validated and
  rank-reduced**: 2,232 raw complex rows → **rank 167** (mod p) in the reduced
  4,378-var coordinates — exactly the 167 extra rows in the lead's augmented model.
  Adding them **does not** remove the near-feasible SCS point.
- **Conditioning diagnosis**: the prior export had 63.99 % explicit zeros in A
  (749,500 stored vs 269,877 true nnz); 3,366 structurally zero PSD rows (of 19,496);
  53 equality rows of exact rank 27; 21 of 44 inequalities implied by nonnegativity;
  column norms span `1.41 .. 2297.8` (ratio 1.62e3), row norms span `2.47e-14 ..
  3331.6`; naive Ruiz equilibration is dominated by near-zero rows (row scale range
  1.4e-3 .. 1.9e14), so zero/structurally-empty rows must be dropped before scaling.
  Structural block reduction (drop 552 zero-product parameters) shrinks PSD dimensions
  from sum 762 to 735 and triangle rows from 19,496 to 18,170 (16,130 active).

## 1. Files

Scripts (`scripts/`):
- `explore_export.py` — read-only scan of the prior w06 m11 export (shape/nnz/zeros/norms) and w01 RREF.
- `structure_scan.py` — per-block structural zero-row / unused-index scan.
- `sumrules.py` — generator + validator of the missing degree-4 sum-rule identities (random POVM & Hales m=10 end-to-end checks); writes `outputs/sumrule_rows_raw.npz`, `outputs/sumrule_kinds.json`, `outputs/sumrules.log`.
- `finalize_findings.py` — compiles `outputs/w08_findings.json` (structure, conditioning, sum-rule rank, residual checks, solver status, dual-only Farkas formulation); `outputs/finalize.log`.

Outputs (`outputs/`):
- `w08_findings.json` — machine-readable summary of all findings (main deliverable).
- `sumrule_rows_raw.npz` — 2,232 complex rows × 4,957 params, 301,488 complex nnz (exact integer/±i coefficients).
- `sumrule_kinds.json` — row family labels.
- `sumrules.log`, `finalize.log` — captured console receipts.
- `MANIFEST_SHA256.json` — SHA-256 of all files in this agent directory (except itself).

Root: `submission.json`, `README.md`.

## 2. Structure & conditioning findings

### 2.1 Prior export (w06, m=11) — read-only
| quantity | value |
|---|---:|
| A shape | 19,593 × 4,957 |
| A stored nnz | 749,500 |
| A true nnz after dropzeros | **269,877** (63.99 % were explicit zeros) |
| equality rows | 53 (true nnz 955 vs stored 262,721); exact rank over Q **27**; 18 rows identically zero after cleaning |
| inequality rows | 44 (true nnz 251 vs stored 218,108); all nonzero |
| PSD rows | 19,496 in 22 blocks; **3,366 structurally zero rows**; 16,130 active |
| PSD block real dims | `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]` |
| b nonzero rows | 3,444 (M2_triv (0,0) constant = 1), 19,550 (`Np<=1` rhs = 1) |
| q nonzero | q[0] = −1 (max p) |

Per-block structural zero indices (diagonal zero ⇒ row/col zero): old blocks
`A1_triv 42→38`, `A1_std 20→16`, `B1_triv 24→22`, `B1_std 12→10`, `B2_triv 24→22`,
`B2_std 12→10`, `E_triv 48→44`, `E_std 24→20`; K blocks `A1_triv 84→82`,
`A1_std 40→38`, `B1_triv 48→46`, `B1_std 24→22`, `E_triv 96→94`, `E_std 48→46`;
the others unchanged. Total reduced dim 735 (from 762), reduced triangle rows 18,170
(from 19,496; 16,130 active). Removing these unused indices is exact (zero diagonal
in a PSD matrix forces the row/column to be zero).

### 2.2 The 552 zero-product parameters
Independent orbit regeneration from prior `clique_localizers` reproduces exactly
w01's sets: **X 3** columns `[392,393,396]`; **E 177** real parameter columns
(`[745,746,755,756,785,786,787,788,789,790,797,798,799,800,865,866,867,868,869,870,…]`);
**T 372** real columns (`[2533,2534,2543,2544,2573,2574,2575,2576,2577,2578,2585,2586,2587,2588,2653,2654,2655,2656,2657,2658,…]`).
They are confusable different-message pairs (`E,T` vanish by `A_c A_b=0`; `X` by
`tau(A_b H^2 A_c)=tau(H^2 A_c A_b)=0`).

**Caution:** in the w06 export (and lead's `Aord_clean.npz`) these 552 columns are
**not** structurally zero columns of A (e.g. column 392 has 222 stored nonzeros;
col 745 has 10). They are fixed to 0 in the lead's `reduction_map.npz` via the
orbit-derived zero-product identities, not by column-zero detection. w08 verified
the lead `T` map indeed has no free column for any of the 552.

### 2.3 Lead cleaned reduced model (`Ared.npz`, row order `[53 eq][44 ineq][19496 PSD]`)
- shape **19,593 × 4,378**, nnz **276,629** (0 explicit zeros), rows `[53 eq][44 ineq][19496 PSD]`.
- zero rows in reduced coordinates: eq **53**, ineq **3**, PSD **3,477**; total 3,533.
  (After pivot substitution, 3 PSD rows and 3 inequality rows in the ineq/PSD block become empty.)
- inequality rows: rank **17** mod p in reduced coordinates (44 rows; 21 rows
  `a_d<=S`, `b_d<=S` (d=0..9) and the duplicated explicit `a0<=S` are implied by
  `a_e,b_e>=0` since `S=sum_e n_e a_e`, all orbit counts `n_e>=1`; the remaining 23
  rows `p>=0, Np<=1, S<=p, 10 a_d>=0, 10 b_d>=0` have rank 17 too).
- column norms: min 1.414, max 2297.77, ratio **1.62e3** (old-free 6..2298;
  X/E/T-free 1.41..251.5); column nnz 2..1110 (median 36).
- row norms: nonzero rows 2.47e-14 .. 3331.6.
- qred nonzero: `qred[0] = -1`.
- Generic Ruiz (10 iters on A only): column scales in [1.0, 1.32]; row scales in
  [1.43e-3, 1.88e14] — the huge row scale comes from near-zero rows, so **drop zero
  rows and shrink blocks before any Ruiz/equilibration**. No Ruiz-scaled solve was run.

## 3. Missing degree-4 sum-rule identities (independently derived)

Valid operator identities from `sum_u A_{i,u} = H` for every message `i`:
- `X[b,c]=tau(A_b H^2 A_c)` (20 real orbit vars): summing over `c` in message `j` gives
  `tau(A_b H^3)`, independent of `j`; same summing over `b`.
- `T[b,c]=tau(A_b H B_0 A_c)`: summing over `c` in message `j` gives
  `tau(A_b H B_0 H)`, independent of `j`; same over `b`.
- `E[b,c]=tau(A_b B_0^2 A_c)`: summing over `c` in message `j` gives
  `tau(A_b B_0^2 H)`, independent of `j`; same over `b`.
- There is **no** old-moment RHS: `sum_b E[b,c] = tau(H B_0^2 A_c)` is degree 4,
  not an old degree-3 moment. (My first draft used `tau(B_0^2 A_c)`; that was wrong
  because `H` and `B_0` need not commute. It was removed.)

Generated as formal `sum over msg 1 − sum over msg 0` orbit-symbol rows, mapped to
active parameters (zero-product orbits dropped), then to the 4,378 reduced coords:
- **2,232 raw complex rows**, 301,488 complex nnz. Families: X 196, E 998, T 1,038.
- Real+imag split: 4,464 real rows. **Rank mod p = 167** in reduced coordinates.
  This matches exactly the lead's augmented model: 746 rows total = 27 old independent
  + 552 zero-product + **167** sum rules (`SX 1 + SE 54 + ST 60 + ST2 52`).
- **Validation 1 (random POVM tuples, `sum_u A_i^u = H`, no zero-product assumption):**
  message-sum spreads for X/T/E: `1.74e-17 / 1.30e-18 / 1.02e-19` (sum-rule error 8.9e-16).
- **Validation 2 (m=10 Hales classical deterministic protocol: d=1, H=1, A_i^u=1 at the
  code vertex, orbit-averaged SDP moments):** the identical generator at m=10 gives
  2,048 rows; **max |row·x| = 5.55e-17** end-to-end (confirms parameter maps,
  Hermiticity pairing and zero-orbit dropping).
- **Residual checks on lead SCS points:** my 2,232 rows evaluated on lead's
  `scs_aug_x.npz` (4,957 original coords) have max abs **7.67e-12** (satisfied);
  evaluated via `x_orig = T @ scs_probe_x` (un-augmented reduced SCS point) have max
  abs **0.148** (un-augmented point strongly violates sum rules, as expected).
- **Effect on feasibility:** lead's augmented SCS run (746 eq rows, all 167 sum rules)
  still reaches `p = 0.0204078`, min PSD eig `-6.03e-5`, residual `1.24e-8`. So the
  sum-rule tightening does not exclude m=11 in this relaxation.

## 4. Solver status (shared-pod receipts)

| run | status | value / residual |
|---|---|---|
| w08 CLARABEL (this finalize window) | not run | finalize instruction "avoid long solver runs"; harness restarted |
| lead CLARABEL cleaned Ared (4,378 vars) | timed bench | setup ~15.5 s; no iteration in 75–90 s |
| prior w06 CLARABEL full K (4,957 vars, dirty A) | MaxTime 1 iter | 577/589 s; min primal eig −1.946/−1.954; non-PSD |
| lead SCS un-augmented m=11 K-lift | solved inaccurate (time limit) 8,828 it, 200 s | p 0.020405447, dobj −0.020402964, min PSD eig **−5.31e-5**, ineq 0, eq 0 |
| lead SCS augmented (552 zero + 167 sum rules) | solved inaccurate 2,861 it, 181.6 s | p 0.020407797, dobj −0.020407202, min PSD eig **−6.03e-5**, eq 1.24e-8, ineq 3.66e-9 |
| lead SCS homogeneous cone `p=1` (diagnostic) | solved 1,850 it, 46.2 s | min PSD eig −6.34e-4, ineq viol 4.76e-4 |
| lead degree-3 m=10 max-p | optimal 9.34 s | p = 0.0204081632653 = 1/49 |
| lead degree-3 m=11 fixed p=0.02 / 0.020408 | infeasible 18.9 / 49.4 s | — |
| lead degree-3 m=11 fixed p=0.01 | optimal 7.83 s | p=0.01, but block min eig ~−2.1e-5 |

**Honest reading:** SCS is a first-order diagnostic and its points violate PSD by
~5–6e-5 at m=11; no exact or interval certificate exists. But the objective sits at
~1/49 (the m=10 classical value and the `Np<=1` ceiling) for both the 552-zero-only
and the sum-rule-augmented models, and the min eigenvalue is small and improves with
iteration. This is numerical evidence the m=11 K-lift is feasible, not infeasible.
No `npa_degree4` manifest, no rational Farkas certificate, and no claim about
`alpha*(C7⊠2)` is made by w08.

## 5. Dual-only Farkas formulation (derived; not run)

Conic primal: `min q^T x  s.t.  A x + s = b, s ∈ K = {0}^neq × R_+^nineq × ∏ S_+^{n_i}`,
`q = -e_p` (maximize `p`).

- Weak-duality dual: `min b^T z  s.t.  A^T z = e_p, z ∈ K*` (value = `p_max >= 0`).
- Pure infeasibility Farkas certificate at fixed `p = p0` (append row `x_p = p0` to
  `A,b`): `∃ z ∈ K*, λ: A^T z + λ e_p = 0` and `b^T z + λ p0 < 0`. Equivalently
  `min (b^T z − p0) s.t. A^T z = e_p, z ∈ K*` equals `p_max − p0`.
- **Why no certificate can exist here:** if the near-feasible points at
  `p ≈ 0.0204 > 0` are genuinely feasible, then every dual-feasible `z` has
  `b^T z >= p_max >= 0.0204 > 0` by weak duality. So a negative-margin Farkas vector
  does **not** exist for this K-lift (numerically). A dual-only solve would only be
  diagnostic here (and its optimum is the same `p_max`); it cannot produce an
  exclusion certificate. Implementing it is worthwhile only after a genuinely
  stronger model (e.g. Gap-strip inequality or higher degree) is built.

Suggested well-conditioned dual-only variant if a stricter model appears: drop all
zero rows, eliminate equalities, block-shrink, then solve
`min b^T z s.t. A^T z = e_p, z ∈ K*` with the PSD variables scaled by block trace
normalization; check sign of optimum, not just solver status.

## 6. Reproduction

```bash
cd runs/round1/pod1_quantum_upper/agents/qd-p1-w08
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/explore_export.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/structure_scan.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/sumrules.py     # ~55 s
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/finalize_findings.py  # ~5 s
```

Reads only prior w06 export / w01 RREF / lead `qd-pod1` outputs (read-only). Writes
only under this directory. No `__pycache__`/`.pyc`/binaries left.

## 7. Proof-status ledger

| Claim | Status |
|---|---|
| Export structure, explicit zeros, zero rows, block dims | verified by exact scan (w08) |
| 552 zero-product columns handled in lead reduction map | verified independently (matches w01) |
| Sum-rule identities (2232 rows, rank 167) | derived, validated on random POVMs (<2e-17) and Hales m=10 (5.6e-17); rank mod p = 167 = lead augmented rows |
| Un-augmented m=11 K-lift feasible near p=1/49 | **numerical only** (SCS, min eig −5.3e-5); not a proof |
| Augmented (sum-rule) m=11 K-lift feasible near p=1/49 | **numerical only** (SCS, min eig −6.0e-5); not a proof |
| `alpha*(C7⊠2) <= 10` certificate | **none** from w08 / this model; relaxation too weak numerically |
| CLARABEL high-precision solve | not completed (host too loaded; no iteration in 75–90 s) |
| Farkas infeasibility certificate | none; numerically impossible for this model if feasible |
