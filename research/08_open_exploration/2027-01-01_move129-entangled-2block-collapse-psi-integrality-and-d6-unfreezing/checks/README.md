# Independent checks — Move 129

Run locally with single-threaded hygiene and zero warnings:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/checks/check_track1_entangled_collapse_and_psi_integrality.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move129-entangled-2block-collapse-psi-integrality-and-d6-unfreezing/checks/check_track2_d6_unfreezing_and_psi_lns.py
```

- `check_track1_entangled_collapse_and_psi_integrality.py`: Verifies **Theorem 129.1** (all-block shift-max ceiling $1+\vartheta(C_p^2\setminus N[0])$, exact `TH(C_7^2)+PSD = TH'(C_7^2)+PSD = 10.5`, exact `C_7^4` entangled 2-block collapse to $\vartheta_7^4$ across 14 verification seeds) and **Theorem 129.2** (exact 3-way $\{0,1\}$-splitting variance identity & signed odd-2 cancellation deficit across 10 codes including `d6_M1120`).
- `d6_unfreeze_lns.c` & `check_track2_d6_unfreezing_and_psi_lns.py`: Compiles single-threaded C99 `uint8_t` conflict-counter LNS/SA solver into `scratch/` (deleted unconditionally in `try...finally`), runs melt + balanced searches on $C_7^{\boxtimes 6}$, independently verifies every witness in pure Python, and computes 6D FFT $\Psi_I$ / slice anatomy.
