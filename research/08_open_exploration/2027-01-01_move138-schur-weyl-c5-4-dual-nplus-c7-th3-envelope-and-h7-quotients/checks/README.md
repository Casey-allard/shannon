# Move 138 Independent Checks

All three scripts run strictly single-threaded locally with zero warnings under `-W error`:

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move138-schur-weyl-c5-4-dual-nplus-c7-th3-envelope-and-h7-quotients/checks/<script>.py
```

- `check_track1_schur_weyl_c5_4_dual_and_nplus.py` (`14.68s`, `PASS`): Exact Okounkov–Vershik Schur–Weyl block-diagonalization for $G = \mathbb{Z}_2^m \rtimes S_m$ on $C_5^{\boxtimes m}$ (`m = 2`: `5` blocks `<= 6`; `m = 4`: `16` blocks `<= 20`), solves `TH`, `TH'`, and `N_+` ($2^m$-clique cuts) + Galois face, and runs an independent Lagrangian dual PSD certificate audit (`m = 4` `TH+Galois` and `TH'+Galois`). Outputs [`../data/track1_results.json`](../data/track1_results.json).
- `check_track2_schur_weyl_c7_th3_and_rd_envelope.py` (`62.94s`, `PASS`): Exact Schur–Weyl engine on $C_7^{\boxtimes 2}$ (`5` blocks `<= 12`) and $C_7^{\boxtimes 3}$ (`10` blocks `<= 30`), computes `TH`, `TH'`, 1-vertex conditioned `TH'_3`, and `N_+ + TH'_3` upper bounds plus fixed-$M$ `max R_d(X)` envelopes. Outputs [`../data/track2_results.json`](../data/track2_results.json).
- `check_track3_c7_h7_quotient_screen.py` (`83.53s`, `PASS`): Complete `C_7^5 / H_7` screen (`14` canonical orbits, `N_q = 2,401`, BLS + top-3 cavity-MILP polish) and high-support `C_7^6 / H_7` screen (all `9` full-support orbits + `(0,1,1,1,2,2)`, `N_q = 16,807`), verifying every lift conflict-free in $C_7^{\boxtimes d}$ via `apply_Lu1`. Outputs [`../data/track3_results.json`](../data/track3_results.json).
