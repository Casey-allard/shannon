# qd-p1-w14 — Round 2: structure of the VQ-strengthened m=11 model

Pod 1, Round 2 (`task-41`, tree `tree-a7e8c2de89848c9d`).
Write scope: only `runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w14/`.
Full report: [VQ_STRUCTURE_REPORT.md](VQ_STRUCTURE_REPORT.md). No `alpha*(C7⊠²) ≤ 10`
certificate was obtained.

Model used: corrected-sign export in `runs/round2/pod1_quantum_upper_vq/model/`
(`VQ_full_Apsd_rowmajor.npz` sha256 `51caee1a03049087…`, manifest
`VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd9…`); all 21 manifest hashes verified.

## Results at a glance

| item | result | status |
|---|---|---|
| `Aeq749` | 749×4957, rank **749**, nullspace **4,208**; `Aeq793` rank 749 | exact ranks (2-prime modular; integer rows) |
| `Aineq44` | rank **21**, nullspace 4,936 | exact |
| combined `[Aeq749; Aineq44]` | rank **766**, nullspace **4,191**; inequalities add 17 dims on null(Aeq) | exact |
| `T` (4957×4208, 18,745 nnz) | `8T` integer; `Aeq749·8T = Aeq793·8T = 0` exactly (int64); rank 4208; `Apsd@T = Ared` diff 0.0 | exact |
| facial reduction, 32 blocks / 4,208-dim hull | **61 real block dims removed** (1,219→1,158); svec rows **33,048→30,517** (2,531 saved); kernels in 17/32 blocks (14/32 over all vars) | numerical (eigh; residuals ≤3.8e−11 except VQ:A1 blocks abs 1.5e−5 = 1.1e−9 relative; clean eig gap) |
| VQ block kernels | only `VQ:A1_triv` and `VQ:A1_std`, 4 realified dims each (2 complex) | numerical |
| diagonal-dual LP | optimum **exactly 1/49** (4,957×2,012); optimal dual trivial: all PSD duals 0, eq mults 0, `λ_{'Np<=1'} = 1/49` | exact rational certificate `p* ≤ 1/49` |
| block-scalar identity LP | optimum **1/49** (4,957×825) | HiGHS optimal |
| rotated-diagonal (S_m-split basis on VQ triv blocks) LP | optimum **1/49** (4,957×2,012) | HiGHS optimal |
| `S_m` decomposition of VQ blocks | **does not split** the H0-reduced blocks: max relative off-block norm 0.62–0.71 | numerical (all 4,957 directions) |
| commutant / irreducibility | VQ blocks irreducible after removing common-kernel zero subspaces (9/10 single component; `VQ:A2_triv` borderline numerical) | numerical |
| any dual with `D < 1/49` | **not found** in the tested ansätze; not ruled out for non-diagonal PSD duals | open |
| `alpha*(C7⊠²) ≤ 10` | **NOT proved**; no upper certificate | open |

## Files

- `VQ_STRUCTURE_REPORT.md` — detailed report incl. per-block kernel table.
- `README.md`, `submission.json`.
- `scripts/`: `01_rank_checks.py`, `02_dual_lp.py`, `03_facial_vq.py`,
  `04_symmetry_split.py`, `05_irreducibility.py`, `06_rotated_diag_lp.py`,
  `07_export_summary.py`, `08_diag_vq_kernel.py`.
- `outputs/`: `rank_checks.json`, `MODEL_HASHES_USED.json`,
  `REDUCTION_SUMMARY.json`, `SHA256.json`, `common_kernel_vq.{json,npz}`,
  `facial_vq.log`, `dual_lp.json`, `dual_lp_diagonal_x.npy`,
  `dual_lp_block_scalar_x.npy`, `rotated_diag_lp.json`, `symmetry_split.json`,
  `irreducibility.json`, `vq_a1_kernel_diagnostic.json`.

## Reproduce

```bash
cd runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w14
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=/opt/homebrew/opt/python@3.15/bin/python3
$PY -B -W error scripts/01_rank_checks.py
$PY -B -W error scripts/02_dual_lp.py
$PY -B -W error scripts/03_facial_vq.py
$PY -B -W error scripts/04_symmetry_split.py
$PY -B -W error scripts/05_irreducibility.py
$PY -B -W error scripts/06_rotated_diag_lp.py
$PY -B -W error scripts/08_diag_vq_kernel.py
$PY -B -W error scripts/07_export_summary.py
```

## Open items / honest caveats

- No full conic solve in this seat; no dual with `D < 1/49`; the diagonal-trivial
  bound is tight in all tested LP families.
- Facial kernels are numerical eigenvectors (eig threshold 1e-8 relative); no
  exact verification in `Q(√2,√10)`.
- No exact rational primal point at m=11; SCS evidence is lead/Pod-side only.
- The VQ sign erratum was handled: analysis uses the corrected-sign model; the
  uniform sign flip does not affect affine-hull common kernels anyway.
