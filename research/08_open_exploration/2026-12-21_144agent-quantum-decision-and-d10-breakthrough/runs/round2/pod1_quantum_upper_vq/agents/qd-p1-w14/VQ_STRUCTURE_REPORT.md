# VQ_STRUCTURE_REPORT — structure of the VQ-strengthened m=11 degree-4 K lift

**Agent:** `qd-p1-w14` (Pod 1, Round 2, `task-41`, `tree-a7e8c2de89848c9d`)
**Scope:** write only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w14/`.
**Model:** `runs/round2/pod1_quantum_upper_vq/model/` — V_Q-strengthened model
(4,957 variables, 32 realified PSD blocks, block real dims summing to **1,219**,
**33,048** svec rows, 749 independent equality rows, 44 inequality rows,
`q = -e_0`, objective max `p = x_0`).
**Model version used: the CORRECTED-SIGN export** (sign erratum fixed 11:23 ET):
`VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`,
manifest `VQ_MODEL_SHA256.json` sha256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`.
All 21 manifest file hashes verified (`outputs/rank_checks.json`,
`outputs/MODEL_HASHES_USED.json`).

**Status:** exact ranks/nullspaces + exact rational trivial dual + numerical
facial-reduction kernels + negative symmetry-splitting / small-ansatz dual tests.
**No `alpha*(C7⊠²) ≤ 10` certificate.**

---

## 0. Bottom line

1. **Ranks (exact, modular + integer checks):** `Aeq749` (749×4957, 12,864 nnz)
   has exact rank **749** and nullspace **4,208**; `Aeq793` also rank 749;
   `Aineq44` has rank **21** (nullspace 4,936); combined `[Aeq749; Aineq44]` has
   rank **766** and nullspace **4,191**, so the inequality rows contribute
   `766 − 749 = 17` new independent directions (4 dimensions of the inequality
   row space lie in the equality row space). Ranks identical mod p = 1,000,003
   and 998,244,353.
2. **Exact nullspace parameterization `T`** (`VQ_T_4208_float.npz`, 4957×4208,
   18,745 nnz): `8·T` is an **exact integer matrix** (max |8T − round(8T)| = 0),
   `Aeq749·(8T) = 0` and `Aeq793·(8T) = 0` **exactly in int64** (max abs 0);
   rank(T) = 4208 mod p; `Apsd @ T` equals `VQ_red4208_Apsd_rowmajor.npz`
   exactly (max abs diff 0.0); `T^T q = VQ_red4208_q.npy` (diff 0.0).
3. **Facial reduction over all 32 blocks and the 4,208-dim affine hull:**
   common kernels `K = {v : B_k(x)v = 0 ∀ x ∈ null(Aeq749)}` computed for all
   32 blocks (complex blocks in complex form, real M2 blocks in real form).
   **61 real block dimensions removed** (1,219 → **1,158**); PSD svec rows
   **33,048 → 30,517** (2,531 rows saved, 7.7%). Nonzero affine-hull kernels in
   **17/32 blocks**; 14/32 already have a kernel over all variable directions
   (40 real dims). The two new VQ blocks with kernels are `VQ:A1_triv` and
   `VQ:A1_std` (4 realified dims each = 2 complex dims); the other 8 VQ blocks
   have **no** common kernel. This is a modest reduction, no dramatic shrink.
4. **Diagonal-dual LP optimum is still exactly `1/49`.** LP over all 1,219
   diagonal PSD dual entries + 749 equality + 44 inequality multipliers
   (4,957 stationarity equations, 2,012 unknowns): HiGHS optimum
   `0.02040816326530612 = 1/49`; the optimal dual is the trivial exact rational
   certificate `z_psd = 0, y_eq = 0, λ_{'Np<=1'} = 1/49` (inequality row 1 is
   exactly `49 e_0^T x ≤ 1`, checked: one nonzero, col 0, value 49). Same for
   the block-scalar identity ansatz (32 scalars, 825 unknowns) and for a
   **rotated-diagonal** ansatz using the S_m-split basis on the VQ triv blocks
   (2,012 unknowns). **No ansatz gives `D < 1/49`.**
5. **Symmetry analysis:** the H0 = S_{m−1} × D4(Q0) reduction is already the
   maximal symmetry adapted to the reduced variable space. The natural full-S_m
   decomposition of the triv-sector word space (S_m-invariant `δ+c` directions
   vs standard_{m−1} `c` directions) does **not** block-diagonalize the reduced
   VQ blocks: max relative off-block norm is 0.618–0.707 for all 5 VQ triv
   blocks (same order as the K blocks, 0.707; old triv blocks 0.69–0.71).
   A generic-combination commutant/irreducibility test shows the coefficient
   algebras of the VQ blocks (after removing the common-kernel zero subspace)
   are irreducible (single component), so there is no further orthogonal block
   decomposition. Schur complements do not provide a smaller equivalent SDP
   (the common top-left block `L_{H²}` is a matrix variable, not an invertible
   constant).
6. **Honest status:** the diagonal/trivial dual cannot certify exclusion
   (`D = 1/49 > 0`); this matches the corrected-sign SCS diagnostics (primal
   `p ≈ 0.0204`). No certificate; exclusion of m=11 remains open.

---

## 1. Input model and hash verification

Files used (all hashes checked against `model/VQ_MODEL_SHA256.json`, 21/21 OK):

| file | sha256 (prefix) | role |
|---|---|---|
| `VQ_full_Apsd_rowmajor.npz` | `51caee1a03049087…` | 33,048×4957 svec rows (corrected sign, A = −R) |
| `VQ_full_Aeq749.npz` | `c46eabc8cf242857…` | 749×4957 independent equality rows |
| `VQ_full_Aeq793_all.npz` | `38f4c0afc4a87c81…` | 793 rows (all valid augmented rows) |
| `VQ_full_Aineq44.npz` | `0c29dca8d392d085…` | 44×4957 inequality rows |
| `VQ_T_4208_float.npz` | `a808274ebb0a3fb9…` | 4957×4208 nullspace parameterization |
| `VQ_red4208_Apsd_rowmajor.npz` | `3d1a3a2d6ae8e74f…` | `Apsd @ T` |
| `VQ_full_q.npy`, `VQ_full_bpsd.npy`, `VQ_full_bineq.npy` | hashes in `outputs/MODEL_HASHES_USED.json` | `q=-e_0`, `b_psd[3444]=1`, `b_ineq[1]=1` |
| `VQ_psd_dims.npy`, `VQ_psd_labels.json` | — | 32 blocks, labels, dims |

Values: `q` nonzero only index 0 (`−1`); `b_psd` nonzero only row 3444 (`=1`,
`old:M2_triv` top-left constant); `b_ineq` nonzero only row 1 (`=1`).
Aeq data is int64; Aineq is integer-valued float; `T` is float with
half-integer entries (8T integer). `ineq` labels from the interface:
row 1 = `'Np<=1'`, row 1 is exactly `49·e_0`.

## 2. Exact ranks and nullspaces

Modular rank over GF(p) (p = 1,000,003 and 998,244,353; identical results):

| matrix | rows × cols | rank | nullspace dim |
|---|---:|---:|---:|
| `Aeq749` | 749 × 4957 | **749** | **4,208** |
| `Aeq793` | 793 × 4957 | **749** | 4,208 |
| `Aineq44` | 44 × 4957 | **21** | 4,936 |
| `[Aeq749; Aineq44]` | 793 × 4957 | **766** | **4,191** |
| `[Aeq793; Aineq44]` | 837 × 4957 | **766** | 4,191 |

Inequality rows restricted to null(Aeq749): independent contribution
`766 − 749 = 17`; intersection of inequality and equality row spaces has
dimension `21 − 17 = 4`.

**Exact T check** (`scripts/07_export_summary.py`):
`8T` integer; `Aeq749 @ (8T) = 0` and `Aeq793 @ (8T) = 0` exactly (int64 product,
max abs 0); rank(T) = 4208 mod p; `max|Apsd@T − Ared| = 0.0`;
`max|T^T q − qred| = 0.0`.

Note: the equality/inequality matrices are **not** changed by the VQ sign
erratum; only the VQ PSD rows (all 10 VQ blocks) were sign-flipped. Our
facial-kernel computation is invariant under a uniform sign flip of the
homogeneous part of a block (it maps `x` to `−x` inside the linear subspace
`null(Aeq)`), and we used the corrected files anyway.

## 3. Facial reduction over the 32 blocks (4,208-dim affine hull)

Method (`scripts/03_facial_vq.py`): for each block with homogeneous coefficient
matrices `L_j` (`B_k(x) = C0 + Σ_j x_j L_j`; complex Hermitian blocks of complex
size `s = nreal/2` processed as complex `s×s`, old M2 real blocks real):

`G = Σ_{j,k} P_{jk} L_j^* L_k = Σ_j L_j^* L_j − Σ_{m,n} C_{mn} U_m^* U_n`,
`P = I − Aeq^T (Aeq·Aeq^T)^{-1} Aeq` (projector onto the 4,208-dim nullspace),
`U_m = Σ_j (Aeq)_{mj} L_j`, `C = (Aeq·Aeq^T)^{-1}`.
`ker G = {v : B_k(x) v = 0 ∀ x ∈ null(Aeq)}` after intersecting with the
constant-term kernel (`C0 v = 0`; only `old:M2_triv`, which gives `v_0 = 0`).
Realified kernel dimension = 2 × complex kernel dimension for complex blocks.
`eigh` threshold `1e-8 · max|eig|`. Gram condition number 9.0e4 (749×749).

Per-block results (realified dims; `kfull` = kernel over all 4,957 variable
directions, `kaug` = kernel over the 4,208-dim affine hull):

| block | dim | kfull | kaug | reduced dim | svec rows before → after |
|---|---:|---:|---:|---:|---:|
| old:A1_triv | 42 | 6 | 8 | 34 | 903 → 595 |
| old:A1_std | 20 | 6 | 8 | 12 | 210 → 78 |
| old:A2_triv | 12 | 0 | 0 | 12 | 78 → 78 |
| old:A2_std | 6 | 0 | 0 | 6 | 21 → 21 |
| old:B1_triv | 24 | 2 | 2 | 22 | 300 → 253 |
| old:B1_std | 12 | 2 | 2 | 10 | 78 → 55 |
| old:B2_triv | 24 | 2 | 2 | 22 | 300 → 253 |
| old:B2_std | 12 | 2 | 2 | 10 | 78 → 55 |
| old:E_triv | 48 | 4 | 4 | 44 | 1176 → 990 |
| old:E_std | 24 | 4 | 4 | 20 | 300 → 210 |
| old:M2_triv | 50 | 0 | 0 | 50 | 1275 → 1275 |
| old:M2_std | 49 | 0 | 1 | 48 | 1225 → 1176 |
| clique_K:A1_triv | 84 | 2 | 6 | 78 | 3570 → 3081 |
| clique_K:A1_std | 40 | 2 | 6 | 34 | 820 → 595 |
| clique_K:A2_triv | 24 | 0 | 0 | 24 | 300 → 300 |
| clique_K:A2_std | 12 | 0 | 0 | 12 | 78 → 78 |
| clique_K:B1_triv | 48 | 2 | 2 | 46 | 1176 → 1081 |
| clique_K:B1_std | 24 | 2 | 2 | 22 | 300 → 253 |
| clique_K:B2_triv | 48 | 0 | 0 | 48 | 1176 → 1176 |
| clique_K:B2_std | 24 | 0 | 0 | 24 | 300 → 300 |
| clique_K:E_triv | 96 | 2 | 2 | 94 | 4656 → 4465 |
| clique_K:E_std | 48 | 2 | 2 | 46 | 1176 → 1081 |
| VQ:A1_triv | 84 | 0 | 4 | 80 | 3570 → 3240 |
| VQ:A1_std | 40 | 0 | 4 | 36 | 820 → 666 |
| VQ:A2_triv | 24 | 0 | 0 | 24 | 300 → 300 |
| VQ:A2_std | 12 | 0 | 0 | 12 | 78 → 78 |
| VQ:B1_triv | 48 | 0 | 0 | 48 | 1176 → 1176 |
| VQ:B1_std | 24 | 0 | 0 | 24 | 300 → 300 |
| VQ:B2_triv | 48 | 0 | 0 | 48 | 1176 → 1176 |
| VQ:B2_std | 24 | 0 | 0 | 24 | 300 → 300 |
| VQ:E_triv | 96 | 0 | 0 | 96 | 4656 → 4656 |
| VQ:E_std | 48 | 0 | 0 | 48 | 1176 → 1176 |
| **total** | **1219** | **40** | **61** | **1158** | **33,048 → 30,517** |

* Blocks with nonzero kernel: 14/32 over all variables, **17/32** over the
  affine hull. VQ blocks contribute only `VQ:A1_triv` and `VQ:A1_std`
  (2 complex dims = 4 realified dims each).
* Saved svec rows: 1,432 (kfull) / **2,531** (kaug); real dims 61 removed.
* **Kernel reliability (honest).** All kernels are numerical (`eigh`). For
  `VQ:A1_triv` the two smallest eigenvalues are `−3.75e−10, 4.82e−9`, next
  eigenvalue `1.16e3`, `eigmax = 2.44e7`; for `VQ:A1_std`
  `3.26e−11, 9.70e−11`, next `1.16e3`, `eigmax = 1.12e5` — a clean gap
  (`outputs/vq_a1_kernel_diagnostic.json`). Random-nullspace residuals:
  `VQ:A1_triv` abs 1.48e−5 but **relative to ‖M(x)‖: 1.1e−9** (M norm ~1.3e4);
  `VQ:A1_std` abs 3.89e−6, **relative 3.5e−9**; taking a 4-complex-dim
  trial subspace gives relative residual 1e−2 (confirms kernel is 2 complex
  dims). All other blocks residual ≤ 3.2e−11 (mostly ≤1e−13). No exact
  algebraic verification in Q(√2,√10) was done.
* Kernels saved in `outputs/common_kernel_vq.npz` (keys `<label>|full`,
  `<label>|aug`; complex eigenvectors for complex blocks, real for M2).
  `outputs/common_kernel_vq.json` has full per-block metadata.

## 4. Diagonal / small-ansatz dual search

Dual of `min q^T x` s.t. `A_psd x + s_psd = b_psd, s_psd ⪰ 0`,
`Aeq x = 0`, `Aineq x + s_ineq = b_ineq, s_ineq ≥ 0`:
`max −b^T z` s.t. `A_psd^T z_psd + Aeq^T y + Aineq^T λ = −q`, `z_psd ∈ PSD`,
`λ ≥ 0`, `y` free; primal upper bound `D = b_psd^T z_psd + b_ineq^T λ`
(`b_psd` only row 3444, `b_ineq` only row 1).

**Ansätze tested as LPs** (`scripts/02_dual_lp.py`, `06_rotated_diag_lp.py`;
HiGHS, presolve, tolerance 1e-9):

| ansatz | PSD dual unknowns | total unknowns | optimum | stationarity ‖·‖∞ | nonzero dual entries |
|---|---:|---:|---:|---:|---|
| diagonal (all 32 blocks, 1,219 entries) + eq 749 + ineq 44 | 1,219 | 2,012 | **1/49 = 0.02040816326530612** | 1.1e−16 | only `λ_1 = 1/49` |
| block-scalar identity (32 blocks) + eq + ineq | 32 | 825 | **1/49** | 1.1e−16 | only `λ_1 = 1/49` |
| rotated-diagonal: diagonal in S_m-split basis for the 5 VQ triv blocks, diagonal (original basis) elsewhere + eq + ineq | 1,219 | 2,012 | **1/49** | 1.1e−16 | only `λ_1 = 1/49` |

* The optimal dual is the **exact rational trivial certificate**
  `z_psd = 0`, `y_eq = 0`, `λ_{'Np<=1'} = 1/49`: `Aineq` row 1 is exactly
  `49 p` (verified: 1 nonzero at column 0, value 49), so stationarity
  `(1/49)·49 e_0 − e_0 = 0` holds exactly over Q; `λ ≥ 0`, `S_k = 0 ⪰ 0`,
  `D = b_ineq[1]·(1/49) = 1/49`. Hence `p* ≤ 1/49` exactly for the VQ model.
* No diagonal/block-scalar/rotated-diagonal dual with `D < 1/49` exists
  (LP optimum exactly 1/49). A dual certificate excluding m=11 needs
  non-diagonal PSD dual blocks and/or other inequality multipliers; the
  trivial bound is tight within these LP families.

**Symmetry / invariance tests.** The natural further decomposition under full
`S_m` of the `H0`-reduced triv blocks would split the word-space triv columns
`[identity, message0(c), average-others(c)]` into `S_m`-invariant `δ+c` and
`standard_{m−1}` `c` directions (`q_eq=(e0+√(m−1)e1)/√m`,
`s=(√(m−1)e0−e1)/√m`). Numerically this does **not** block-diagonalize any
triv block: max relative off-block norm over all 4,957 variable directions is
`0.618–0.707` for the 5 VQ triv blocks, `0.707` for the 5 K triv blocks,
`0.690–0.710` for the 5 old triv blocks (`outputs/symmetry_split.json`).
Reason: reducing to the `H0 = S_{m−1}×D4(Q0)`-isotypic basis compresses the
word space before the `S_m` action is applied; `S_m` does not preserve the
`H0`-isotypic decomposition, so the reduced blocks carry no residual `S_m`
symmetry. Consequently no `S_m`-based svec-row reduction is available for the
VQ blocks.

**Irreducibility / commutant test** (`outputs/irreducibility.json`): for each
complex block we formed 4 random Hermitian combinations of its coefficient
matrices (`M_a = Σ_j r_{aj} H_j`), diagonalized `M_1`, and counted connected
components of the graph of nonzero off-diagonals of `M_2..M_4` in that
eigenbasis. For the old and K blocks the component count equals
`1 + complex kernel_full dim` (the common kernel directions are the only
reducible part; after quotienting them the coefficient algebra is
irreducible). For the 10 VQ blocks, 9/10 give a single component with both
random seeds at tolerance 1e−8 (`VQ:A2_triv` is borderline/numerical only —
its kernel dims are 0/0 and the 1e−8 vs 1e−6 component change follows a tiny
eigenvalue gap; no robust split). Net: **no further orthogonal common block
decomposition of the VQ blocks**. The common kernels of Section 3 identify
the only non-trivial invariant zero subspaces.

**Schur complements.** `K_V` and `Σ_i K_i` share the same top-left block
`HH = L_{H²}`: `K_V = [[HH, HA],[HA*, AA]]`, `Σ_i K_i = [[m·HH, HA],[HA*, AA]]`.
At a point where `HH ≻ 0`, `K_V ⪰ 0 ⇔ AA − HA* HH^{-1} HA ≽ 0`, which is a
nonlinear matrix inequality, not a smaller linear SDP; `HH` is a matrix
variable (not an invertible constant), so no block elimination of the cone is
available. The only exact cone reduction comes from the common kernels
(Section 3).

## 5. Honest status / what this does and does not establish

| Item | Status |
|---|---|
| Model hashes (corrected sign) match manifest | verified 21/21 |
| `rank Aeq749 = 749`, nullspace 4,208; `rank Aineq = 21`; combined rank 766 | exact (2-prime modular, integer data) |
| `8T` integer and `Aeq749·8T = 0`, `Aeq793·8T = 0` exactly | exact int64 |
| `Apsd@T = Ared_rowmajor`, `T^T q = qred` | exact float equality (0.0) |
| Common kernels over 32 blocks / 4,208-dim hull: 61 real dims, 2,531 svec rows removed | numerical (eigh; residuals as above; no exact algebraic verification) |
| Diagonal / block-scalar / rotated-diagonal dual LP optimum = 1/49 | HiGHS optimal; optimum attained by exact rational trivial dual |
| `p* ≤ 1/49` for the VQ model | exact rational (`λ_{Np<=1}=1/49`, all PSD duals 0) |
| Existence of a dual `D < 1/49` (non-diagonal PSD) | **not found, not ruled out**; needs a full conic dual solve |
| Further `S_m`/commutant decomposition of VQ blocks | negative (off-block norm 0.62–0.71; irreducible after kernels) |
| `alpha*(C7⊠²) ≤ 10` certificate | **NOT obtained**; no claim |
| Corrected-sign SCS primal `p ≈ 0.0204` (lead) | consistent with saturation at 1/49; not a certificate |

## 6. Files / reproduction

Scripts (`scripts/`): `01_rank_checks.py`, `02_dual_lp.py`,
`03_facial_vq.py`, `04_symmetry_split.py`, `05_irreducibility.py`,
`06_rotated_diag_lp.py`, `07_export_summary.py`, `08_diag_vq_kernel.py`.

Outputs (`outputs/`; SHA-256 in `SHA256.json`):
- `rank_checks.json`, `MODEL_HASHES_USED.json`, `REDUCTION_SUMMARY.json`,
  `SHA256.json`
- `common_kernel_vq.json`, `common_kernel_vq.npz` (kernel bases `<label>|full`,
  `<label>|aug`), `facial_vq.log`
- `dual_lp.json`, `dual_lp_diagonal_x.npy`, `dual_lp_block_scalar_x.npy`,
  `rotated_diag_lp.json`
- `symmetry_split.json`, `irreducibility.json`,
  `vq_a1_kernel_diagnostic.json`

```bash
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w14
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_rank_checks.py       # ~20 s
$PY -B -W error scripts/02_dual_lp.py           # ~1 s
$PY -B -W error scripts/03_facial_vq.py         # ~60 s (uses corrected model)
$PY -B -W error scripts/04_symmetry_split.py    # ~20 s
$PY -B -W error scripts/05_irreducibility.py    # ~20 s
$PY -B -W error scripts/06_rotated_diag_lp.py   # ~5 s
$PY -B -W error scripts/08_diag_vq_kernel.py    # ~15 s
$PY -B -W error scripts/07_export_summary.py    # ~2 s
```
All scripts read the shared model directory read-only; writes only in this
agent directory. No git, no installs, no compiled artifacts, no `__pycache__`.
