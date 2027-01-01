# Move 137 Independent Checks

All three scripts run strictly single-threaded locally with zero warnings under `-W error`:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move137-th-c5-4-rigid-var-c7-size-biased-potential-and-lu1sq-kleinian/checks/<script>.py
```

- `check_track1_c5_th4_symmetry_sdp_and_mgf_wtheta.py` (`156.71s`, `PASS`): Verifies exact $C_5$ shift-averaging, self-shift, and Galois $V_{ij} = \sigma(U_{ji})$ identities (`8` linear/nonlinear codes); Richardson-extrapolated 1-copy weighted-Lovász Hessians ($\theta$ and Schrijver $\theta'$) + Joint-MGF vs `+33 WTheta` LPs (`m = 2..16`); and exact $\mathbb{Z}_2^m \rtimes S_m$ symmetry-reduced $\mathrm{TH}(C_5^m)$ & $\mathrm{TH}'(C_5^m)$ SDPs with exact Galois face equations $M_5^{\otimes m} d = \mathbf{1}$ and $\tau(M_5)^{\otimes m} d = \mathbf{1}$ (`m = 2, 4`). Outputs [`../data/track1_results.json`](../data/track1_results.json).
- `check_track2_c7_size_biased_potential_and_pmix_l4_milp.py` (`10.32s`, `PASS`): Verifies exact scale-invariant size-biased potential $R_d(I) = \mathbb{E}_\nu[m_{u_1}] = e^{-d H_2^{\mathrm{fiber}}}$ and $\nu$-anatomy across $C_5, C_7, C_9$ (`12` codes), exact closed-form $R_n(p_{\mathrm{mix}})$ (`n = 1..50`), Boolean $L^4$ additive energy, and Krawtchouk Delsarte LP vs Boolean-Integer-Pair MILP (`n = 2..5`). Outputs [`../data/track2_results.json`](../data/track2_results.json).
- `check_track3_c7_lu1sq_bls_and_kleinian_base_omega.py` (`113.25s`, `PASS`): Controlled 4-way $C_7^{\boxtimes 4}$ BLS benchmark (`5` seeds $\times$ `4.0s`) + cavity-MILP polish; $C_7^{\boxtimes 6}$ `max_lu1_sq` warm (`d6_M1120`) and cold stress tests (`12.0s` each); and first-ever sweep of Kleinian $\mathbb{Z}[\frac{1+i\sqrt{7}}{2}]$ non-linear base-$\omega$ digit-register, rounding-quotient tile, and complex-Beatty codes (`d = 3..6`). Outputs [`../data/track3_results.json`](../data/track3_results.json).
