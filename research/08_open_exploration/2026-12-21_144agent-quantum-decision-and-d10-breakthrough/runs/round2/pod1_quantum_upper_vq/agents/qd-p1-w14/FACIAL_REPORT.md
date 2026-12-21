# FACIAL_REPORT (Round 2, qd-p1-w14) — quick reference

Full details, per-block kernel table, methods and caveats:
[VQ_STRUCTURE_REPORT.md](VQ_STRUCTURE_REPORT.md). Deliverables summary in
[README.md](README.md) and [submission.json](submission.json).

Model: corrected-sign VQ-strengthened m=11 K lift
(`VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a03049087…`, manifest
`VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd9…`; 21/21 file hashes verified).

- **Ranks (exact, integer data, 2-prime modular):** `Aeq749` 749×4957 rank **749**
  / nullspace **4,208**; `Aeq793` rank 749; `Aineq44` rank **21** / nullspace
  4,936; combined `[Aeq749; Aineq44]` rank **766** / nullspace **4,191**
  (inequalities add 17 dims on null(Aeq); overlap 4).
- **Exact nullspace `T`** (4957×4208, 18,745 nnz): `8T` integer; `Aeq749·8T = 0`
  and `Aeq793·8T = 0` exactly in int64; rank 4208; `Apsd@T = Ared` and
  `T^T q = qred` (diff 0.0).
- **Facial reduction (32 blocks, 4,208-dim affine hull):** common kernels remove
  **61 real block dimensions** (1,219 → 1,158) and **2,531 svec rows**
  (33,048 → 30,517). Nonzero kernels in **17/32** blocks over the hull
  (14/32 over all variable directions). VQ blocks with kernels: only
  `VQ:A1_triv`, `VQ:A1_std` (4 realified dims each = 2 complex; clean
  eigenvalue gap 1e-9 vs 1.16e3; normalized random-nullspace residuals
  1.1e−9 / 3.5e−9). Other 8 VQ blocks have no common kernel. Kernels are
  numerical (`eigh`) and saved in `outputs/common_kernel_vq.npz`.
- **Diagonal-dual LP:** optimum **exactly 1/49** for diagonal (4,957×2,012),
  block-scalar identity (4,957×825) and rotated-diagonal S_m-split-basis
  (4,957×2,012) ansätze. Optimal dual is the exact rational trivial certificate
  `z_psd=0, y_eq=0, λ_{'Np<=1'}=1/49` (row 1 = 49 e_0). Hence `p* ≤ 1/49` and
  **no tested small ansatz yields `D < 1/49`**; any better dual needs
  non-diagonal PSD blocks (not ruled out here).
- **Symmetry:** the explicit full-`S_m` split of the triv word sector does NOT
  block-diagonalize the `H0`-reduced blocks (max relative off-block norm
  0.618–0.707 for the 5 VQ triv blocks; K control 0.707; old 0.690–0.710).
  Generic commutant test: VQ blocks irreducible after removing common-kernel
  zero subspaces. Schur complement of `K_V`/`Σ_i K_i` (common `L_{H²}` block)
  gives a nonlinear matrix inequality, not a smaller SDP.
- **Honest status:** **no `alpha*(C7⊠²) ≤ 10` certificate**; trivial bound
  `p* ≤ 1/49` exact; existence of a non-diagonal PSD dual with `D < 1/49` is
  open; corrected-sign SCS `p ≈ 0.0204` (lead) is diagnostic only.

Paths: this directory; outputs incl. `rank_checks.json`,
`common_kernel_vq.{json,npz}`, `dual_lp.json`, `rotated_diag_lp.json`,
`symmetry_split.json`, `irreducibility.json`, `vq_a1_kernel_diagnostic.json`,
`MODEL_HASHES_USED.json`, `REDUCTION_SUMMARY.json`, `SHA256.json`.
