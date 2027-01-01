# Independent checks — Move 130

Run locally with single-threaded hygiene and zero warnings (`-W error`):

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/checks/check_track1_complex_bispectrum_and_phase_retrieval.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/checks/check_track2_complex_phason_resonances.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move130-complex-bispectrum-phason-resonances-and-galois-3class-quantization/checks/check_track3_galois_3class_and_cyclotomic_norm.py
```

- `check_track1_complex_bispectrum_and_phase_retrieval.py`: Exact Sayre squaring equation, cubic bispectrum conservation law, `C_7`-specific frequency-triangle coherence, and holographic RAAR/GS phase retrieval separating real codes from continuous ghosts `q*^3` and `B_4^{all}`.
- `check_track2_complex_phason_resonances.py`: Exact `7^d == +-1 (mod M)` isolation census (`d = 4..10`), general 1D `q^d == +-1 (mod M)` (`d = 4, 6`), and 2D complex Gaussian $\mathbb{Z}[i]/(\alpha)$ / Kleinian $\mathbb{Z}[\omega]/(\alpha)$ phason tori (Mode 1 & Mode 2) with explicit conflict pruning to verified $C_7^{\boxtimes d}$ independent sets.
- `check_track3_galois_3class_and_cyclotomic_norm.py`: Exact all-$n$ Galois 3-class support infeasibility on `C_7^{1..6}` (vs `C_5^{2..4}` feasibility), missing-class Parseval share decay, exact $\mathbb{Z}[\zeta_7]$ cyclotomic norm census on `I_3..d6_M1120`, and `B_4^{all}` Galois-conjugacy violation audit.
