# VQ_VALIDITY_REVIEW — independent audit of the V_Q Gram localizer model

- Agent: `qd-p1-w01` (Pod 1, `pod1_quantum_upper`); lead `qd-pod1`
- Task: `task-41` (Round 2); tree `tree-a7e8c2de89848c9d`
- Scope: independent validity/correctness audit of the `V_Q`-strengthened
  degree-4 clique-localizer model in
  `runs/round2/pod1_quantum_upper_vq/model/` and its interface
  `VQ_MODEL_INTERFACE.md`.
- Writes only under
  `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w01/`.
- Result: **PASS — K_V is a valid PSD constraint for every protocol, the
  exported model is internally consistent, hashes match, and the 10-block
  reduction reproduces the full 1080×1080 K_V spectrum up to float32
  roundoff. Two documentation statements in `VQ_MODEL_INTERFACE.md` are
  inaccurate (not validity errors) and are flagged in §5.**

All audit numbers below were recomputed by `scripts/run_vq_audit.py` using an
independent clean-room core (`scripts/vq_audit_core.py`; no prior-campaign
code imported). Machine-readable results:
`outputs/hash_and_interface_audit.json`,
`outputs/mathematical_and_spectrum_audit.json`, log
`outputs/run_vq_audit.log`.

## 1. Verdict summary

| Audit item | Result | Evidence |
|---|---|---|
| K_V derived and PSD for all protocols | **PASS** (Gram of `{Hw, V_Q w}`) | §2.1, scalar/random Gram test |
| K_V not implied by the K_i blocks | **PASS** (Schur factor m; explicit scalar counterexample; SCS evidence) | §2.2, `non_implication_scalar_counterexample` |
| `L_{(H−V_Q)^2}`, `L_{V_Q^2}` compressions of K_V | **PASS** (compression errors exactly 0.0) | §2.3, `compression_*_err = 0.0` |
| 10-block reduction dims / 13,552 rows | **PASS** (10 blocks, dims, row sums, labels) | §2.4, §3.2 |
| Full-space 1080×1080 spectrum vs reduced blocks | **PASS** (expanded multiset max diff 8.63e-9; min eig agrees to 4.84e-11) | §4.2 |
| Hashes / file bytes | **PASS** 21/21 files match `VQ_MODEL_SHA256.json` | §3.1 |
| Interface consistency (shapes, signs, perm, prior concat, equalities, T, reduced model) | **PASS** | §3.2–§3.5 |
| Interface documentation accuracy | **2 minor inaccuracies flagged** (§5) | §5 |

No mathematical validity error was found in K_V or in the exported
coefficient blocks. SCS diagnostics remain diagnostics only; this audit does
not produce or certify an `alpha*(C7⊠²) ≤ 10` upper-bound certificate.

## 2. Mathematical derivation and validity

### 2.1 K_V is a Gram matrix, hence PSD for every protocol

Protocol (m=11 messages, local dimension d arbitrary): `H >= 0`, `Tr H = 1`,
`A_i^u >= 0`, `Σ_u A_i^u = H`, `A_i^u A_j^v = 0` for `i ≠ j` and confusable
`u,v`; `tau(X) = Tr(X)/d`, `tau(1) = 1`.  For `Q0 = {(0,0),(0,1),(1,0),(1,1)}`:

```
B_i(Q0) = Σ_{u∈Q0} A_i^u  >= 0,     V_Q = Σ_{i=0}^{m-1} B_i(Q0) >= 0.
```

`H` and `V_Q` are self-adjoint.  Let `W = span{1} ∪ {A_{j,x}}` (dimension
`D = 1 + 49m = 540`), with inner product `⟨U,V⟩ = tau(U^† V)`.  Define

```
K_V = [[ L_{H^2},     L_{H V_Q}  ],
       [ L_{V_Q H},   L_{V_Q^2}  ]]  >= 0,
L_{XY}[w,w'] = tau(w^† X Y w').
```

`K_V` is the Gram matrix of the 2D vectors `{H w : w∈W} ∪ {V_Q w : w∈W}`:
its (1,1) block is `⟨Hw,Hw'⟩ = tau(w^† H^2 w')`, (1,2) is
`⟨Hw,V_Q w'⟩ = tau(w^† H V_Q w')`, (2,1) is the conjugate transpose, and
(2,2) is `⟨V_Q w,V_Q w'⟩`.  A Gram matrix is PSD for arbitrary self-adjoint H
and V_Q, so `K_V >= 0` for every protocol.  Equivalently
`K_V = L_{(cH+dV_Q)^2}` in the cone sense for all real `c,d`.  This is valid
independent of whether `H` and `V_Q` commute or `V_Q <= H` (the latter is
false for non-uniform H and is not used).

Audit test: random Hermitian `H,V_Q` on `d=4` with 6 random words gave a
12×12 Gram matrix with Hermitian error 0 and min eig `+6.68` (PSD).  The proof
above is exact; the random test is only a sanity check.

### 2.2 K_V is not implied by the ten K_i blocks

For each message i and the same Q0,

```
K_i = [[L_{H^2}, L_{H B_i}], [L_{B_i H}, L_{B_i^2}]] >= 0.
```

Because every two vertices of Q0 are confusable, `B_i B_j = 0` for `i ≠ j`.
Hence `V_Q^2 = Σ_i B_i^2` and

```
Σ_i K_i = [[m L_{H^2},      L_{H V_Q}],
           [L_{V_Q H},      L_{V_Q^2}]] >= 0.
```

This is a **different** matrix from `K_V`: its top-left block is `m L_{H^2}`
versus `L_{H^2}`; the cross and bottom blocks coincide.  When `L_{H^2} > 0`,
Schur complements give

```
Σ_i K_i >= 0  <==>  L_{V_Q^2} >= (1/m) L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q},
K_V >= 0      <==>  L_{V_Q^2} >=        L_{H V_Q}^* L_{H^2}^{-1} L_{H V_Q},
```

so K_V is the m-times stronger condition; PSD of `Σ_i K_i` does not imply
PSD of `K_V`.  Explicit scalar (single-mode) counterexample: take
`m=11`, each `K_i = [[1, 1/m],[1/m, 1/m^2]]` (PSD, rank 1).  Then
`Σ_i K_i = [[m,1],[1,1/m]]` is PSD (eigs `m + 1/m, 0`), while
`K_V = [[1,1],[1,1/m]]` has eigenvalues `≈ 1.0456, −0.5530` (indefinite).
Audit output: `K_i min eig −2.74e−19`, `ΣK_i min eig 8.8e−18`, `K_V min
eig −0.5530041794`.

Numerical evidence at the Round-1 SCS bridge point: direct `K_0(x)` min eig
`−1.15e−17` (PSD to machine precision) while direct `K_V(x)` min eig
`−0.042622297477` (14 negative eigenvalues).  A ~0.043 violation is many
orders larger than the SCS feasibility tolerance, consistent with K_V being
the missing valid constraint.  (The bridge point is a diagnostic, not a
feasible protocol.)

### 2.3 `L_{V_Q^2}` and `L_{(H−V_Q)^2}` are compressions of K_V

For vectors of words,

```
L_{V_Q^2}       = [0, I] K_V [0; I]^T          (principal bottom-right block),
L_{(H−V_Q)^2}   = [I, −I] K_V [I; −I]^T
                = L_{H^2} − L_{H V_Q} − L_{V_Q H} + L_{V_Q^2}
```

since `(H−V_Q)^2 = H^2 − H V_Q − V_Q H + V_Q^2` and `L` is linear in the
degree-2 operator.  Therefore both are valid PSD localizers directly as Gram
matrices of `{V_Q w}` and `{(H−V_Q) w}`, and both are implied by `K_V >= 0`.
They are strictly weaker than K_V (congruence/principal compression does not
conversely imply K_V >= 0).

At the SCS point the full-space audit gives compression errors exactly `0.0`
and min eigenvalues: `L_{V_Q^2} = +0.0025893491` (PSD), `L_{(H−V_Q)^2} =
−0.0750860864` (also violated at this diagnostic point; a compression of an
indefinite K_V can be negative).  Also `L_{V_Q^2} = Σ_i L_{B_i^2}` because
`B_iB_j=0`; see §5 for the correction to the "m × old block AA" wording.

### 2.4 Ten-block symmetry reduction

`V_Q` is invariant under `S_m` and `D4(Q0)`, and `K_V` commutes with
`H0 = S_{m-1} × D4(Q0)` (fixing message 0 and the square Q0).  On `C^49` the
four D4 irreps have multiplicities `(A1,A2,B1,B2,E) = (10,3,6,6,12)`, so in
the same D4-adapted H0 basis as the prior K blocks the 1080×1080 K_V
block-diagonalizes into 10 complex Hermitian blocks of size `2b`
(outer 2×2 in H/V_Q doubles the old localizer block size `b`):

```
A1_triv b=21 -> nc=42 (realified 84, svec rows 3570)
A1_std  b=10 -> nc=20 (realified 40, svec rows 820)
A2_triv b= 6 -> nc=12 (realified 24, svec rows 300)
A2_std  b= 3 -> nc= 6 (realified 12, svec rows 78)
B1_triv b=12 -> nc=24 (realified 48, svec rows 1176)
B1_std  b= 6 -> nc=12 (realified 24, svec rows 300)
B2_triv b=12 -> nc=24 (realified 48, svec rows 1176)
B2_std  b= 6 -> nc=12 (realified 24, svec rows 300)
E_triv  b=24 -> nc=48 (realified 96, svec rows 4656)
E_std   b=12 -> nc=24 (realified 48, svec rows 1176)
total realified svec rows = 13,552; with the 22 prior blocks 33,048.
```

Multiplicities in the **full complex 1080-dim K_V**: each `*_triv` block
appears with multiplicity `dim(rho)` (1 for A1,A2,B1,B2; 2 for E); each
`*_std` block appears with multiplicity `dim(rho) * (m−2) = 9·dim(rho)`.
Check: `42 + 9·20 + 12 + 9·6 + 24 + 9·12 + 24 + 9·12 + 2·48 + 18·24 = 1080`.
§4 verifies the expanded reduced eigenvalues reproduce the direct full
spectrum.

## 3. Hash and interface consistency audit (all PASS)

### 3.1 Hashes/bytes

All **21/21** files listed in `model/VQ_MODEL_SHA256.json` (`files` +
`extra_files`) match their exact on-disk SHA-256 and byte counts (see
`outputs/hash_and_interface_audit.json → hash.hash_checks`).

### 3.2 Shapes, dimensions, svec ordering, signs

- `VQ_psd_dims.npy`, `VQ_psd_labels.json`, manifest and `VQ_blocks_meta.json`
  all agree: 32 blocks, dims
  `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,
  84,40,24,12,48,24,48,24,96,48]`; rows per block `d(d+1)/2`; old 22 =
  19,496 rows; VQ 10 = **13,552** rows; total 33,048.
- `VQ_svec_col_row_perm.npy` is a permutation; it equals the explicit
  blockwise row-major `(i outer, j>=i)` → column-major `(j outer, i<=j)` map
  for every block; `VQ_full_Apsd_colmajor == VQ_full_Apsd_rowmajor[perm,:]`
  exactly (via `Ac - A[perm,:]` nnz 0).
- `Apsd_rowmajor` shape `(33048, 4957)`, nnz 3,463,538; `Aineq44` shape
  `(44,4957)`, nnz 251; `E793` shape `(793,4957)`; `Aeq749` shape
  `(749,4957)`, nnz 12,864; `T` shape `(4957,4208)`.
- **Sign convention verified:** `VQ_blocks_rowmajor.npz` `R_k` is the
  positive svec map `R_k x = svec(K_V(x))`.  The model's full PSD rows store
  `A = −R`, so the VQ slice of `Apsd_rowmajor` is exactly `−R_k` for all 10
  blocks (max |A_slice + V_k| = 0.0).  Thus the conic slack
  `s = b − A x = R_k x = svec(K_V(x)) >= 0`, the intended PSD direction.
  (The current `export_vq_model.py` line 54 indeed contains the required
  unary minus; earlier text in this audit session briefly mis-read it — the
  on-disk model and manifest are correct.)
- Prior concatenation: first 19,496 PSD rows equal the prior w06 m=11
  export's PSD rows; `Aineq44` equals prior inequality rows; `b_psd` has its
  unique nonzero at row 3,444 (=1, `old:M2_triv` top-left constant); `b_ineq`
  unique nonzero at row 1 (=1, `49p<=1`); `q=-e_0`; all match the prior
  export and manifest.

### 3.3 Equality rows, exact rational parameterization T, reduced model

- `Aeq749 == E793[keep,:]` with `keep` = `VQ_eq749_row_indices.npy`; lengths
  749; rank over F_p (two structurally independent checks in export; here
  p=1,000,003) is **749** for both `E793` and `Aeq749`.
- `T*8` is integer (`T_denominators` in {1,2,4,8}); `E793 @ (8T) == 0`
  exactly over integers; `T[free_cols,:] = I_4208` for the 4,208 free columns
  of `pivot_parameterization_full_4208.npz` (749 pivots + 4208 free = 4957).
- Reduced arrays identities all exact: `Apsd_red_rowmajor == Apsd@T`,
  `Apsd_red_colmajor == Ac@T`, `Aineq_red == Aineq@T`, `qred == T^T q`;
  manifest nnz counts match (6,811,320 PSD rows; 202 inequality nnz).

### 3.4 Model update order / scope hygiene

No `__pycache__`/`.pyc`/binaries were left; only this agent's directory was
written.  Git was not used.

## 4. Spectrum audit at the Round-1 SCS bridge point

The Round-1 bridge point was reconstructed independently from
`round1/pod1_quantum_upper/agents/qd-pod1/outputs/reduction_map.npz` and
`scs_probe_x.npz`: `x = T_map @ x_r` (4957-vector, p = 0.020405447160986193,
norm 0.3425466194).

### 4.1 Direct full-space build

Independent direct build of `K_V(x)` and `K_0(x)` from the definitions
(`vq_audit_core.py`) gives:

| quantity | value |
|---|---:|
| `K_V` shape / Hermitian error | 1080×1080 / 0.0 |
| `K_V` min eig (float64) | **−0.04262229747729385** |
| `K_V` max eig | 2.6737433987 |
| `K_V` # eigenvalues < −1e−8 | 14 |
| prior direct probe (`vq_block_probe.json`) | −0.042622297477293514 |
| `K_0` min eig | −1.1452e−17 |
| `K_0` max eig | 2.6737433901 |

Our direct reconstruction matches the prior direct probe to 3.4e−16,
independently validating the moment parameterization/order and the
`K_0`/`K_V` full-space builders.

### 4.2 Exported 10 reduced blocks vs full 1080×1080 spectrum

Evaluating `R_k x` for the 10 exported float32 blocks, reconstructing the
realified matrices and their complex Hermitian blocks, and expanding the
complex eigenvalues by the full-space multiplicities (`dim(rho)` for triv,
`dim(rho)(m−2)` for std) gives:

- min eig over the 10 reduced blocks: **−0.042622297525739636** (realified)
  / −0.04262229752573979 (complex); max 2.6737433901;
- expanded multiset (1080 eigenvalues) vs direct float64 1080 eigenvalues:
  **max abs difference 8.6341e−9**, L2 difference 2.97e−8;
- all 10 complex blocks have Hermitian error 0 (as reconstructed);
- second check at a random point in the exact equality subspace
  (`x = T_4208 z`, `z~N(0,0.01²)`, `|E793 x|_∞ = 4.2e−15`): expanded reduced
  spectrum vs direct full 1080 spectrum max abs diff **7.19e−7**, L2
  1.49e−6 — confirms the block coefficient maps are correct across the whole
  coefficient space, not just at the SCS point.

### 4.3 Compressions at the SCS point

| operator | min eig at x_SCS | compression error |
|---|---:|---:|
| `L_{V_Q^2}` (bottom-right of K_V) | +0.0025893491 | 0.0 |
| `L_{(H−V_Q)^2}` (`[I,−I] K_V [I;−I]^T`) | −0.0750860864 | 0.0 |

Both identities hold exactly; the negative value of the second compression
at this non-feasible diagnostic point is not a contradiction (it is a
compression of an indefinite K_V).  At any genuine protocol both are PSD.

## 5. Flagged documentation inaccuracies (not model errors)

1. **`VQ_MODEL_INTERFACE.md` §2 line 27: "`L_{V_Q^2}` is also `m ×` old block
   AA".**  False as a statement about the H0-reduced block coefficient
   matrices.  What is true is `L_{V_Q^2} = Σ_i L_{B_i^2}` where the sum is
   over the S_m-conjugates; it is not `m` times the representative `K_0`
   AA block because the `S_m`-average mixes the `S_{m-1}` trivial/standard
   message sectors.  Audit numbers: HH (=`L_{H^2}`) is identical between VQ
   and K blocks (max diff 0); at SCS x the full-space differences are
   `max|AA_VQ − m·AA_K0| = 2.114141` and `max|HA_VQ − m·HA_K0| = 0.230241`;
   the coefficient-row differences are in
   `outputs/mathematical_and_spectrum_audit.json → block_relation_vs_Ki`.
   Only the statement "`L_{H^2}` is top-left of every `K_i` and `K_V`" is
   correct as written.
2. **`VQ_MODEL_INTERFACE.md` §3 line 52: direct 1080×1080 min eig stated as
   `−0.042622297525739636` equal to the reduced-block union.**  The two
   numbers were computed from different precision paths.  The direct
   float64 1080×1080 value is `−0.04262229747729385` (matching the prior
   direct probe `−0.042622297477293514` to 3.4e−16); the value
   `−0.042622297525739636` is the float32-exported reduced-block union.  The
   4.84e−11 difference is float32 storage roundoff.  Both are correct within
   their precision; the interface should not claim they are the same
   float64 digits.

No error was found in the hash manifest, the exported arrays, their signs,
the 10-block reduction, the equality/T/reduced parameterization, or the
validity of K_V.  The two items above are documentation wording fixes; they
do not affect the SDP semantics or require re-export.

## 6. Honest scope / gaps

- This audit certifies **validity of the added constraint** and **correctness
  of the exported model relative to that constraint**, not that the
  strengthened SDP is infeasible at m=11, and not any `alpha*(C7⊠²)` bound.
  SCS diagnostics remain non-certificates; no CLARABEL/exact rational Farkas
  certificate was obtained by this seat.
- The Round-1 SCS bridge point is not a feasible protocol point (prior
  cleaned SCS min PSD eig ≈ −5.3e−5, K_0 min ≈ −1e−17); spectra evaluated
  there are diagnostic.
- The exact-rational `VQ_exact_rational_*` variant mentioned as future work
  in the interface does not exist yet in `model/`; this audit covers the
  float64/float32 exported model.  Any future rational Farkas certificate
  must rebuild the VQ blocks in the exact integer/rational isotypic basis.
- Numerical tolerances: equality/T checks are exact integer/modular; spectrum
  comparisons are float64 vs float32 exports (reported max differences).
- `Gap` strip inequality and all other Round-1 caveats remain open and are
  out of scope for this audit.

## 7. Reproduce

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w01
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_vq_audit.py
```

(~23 s; deterministic fixed RNG seed 20261221; writes only the two JSON
outputs and the log.)
