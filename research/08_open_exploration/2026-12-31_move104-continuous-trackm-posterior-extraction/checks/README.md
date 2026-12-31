# Independent checks

Standalone verifiers for this campaign's claims. A verifier shares no code with the scripts that produced the claim, runs single-threaded with `python3 -B -W error`, imports `scripts/calibration_suite.py`, and uses exact arithmetic (`fractions.Fraction`, $\mathbb{F}_7$ / $\mathbb{Q}(c)$) or dual solvers.

| Verifier | Track / Seam | What it checks |
| :--- | :--- | :--- |
| [`check_track1_continuous_trackm.py`](check_track1_continuous_trackm.py) | Track 1 (`S1` $\leftrightarrow$ `S6`) | Exact 3-term Fourier–Gram decomposition (`C_5^4` KF `-16/625`), Part (a) fluid-collapse falsifiers (`d=2..5` seeded $\Psi_{d,k}^{\mathrm{sym}}$ vs nulls), Part (b) autocorrelation Bochner LP collapse ($R=r_{\mathrm{Lov}}^{\otimes d}$), `M94` continuous separators, `M91` Fiber-Gram off-face lift, `C_5`/`G_27`/`W32.3` calibration |
| [`check_track2_posterior_cross_axis.py`](check_track2_posterior_cross_axis.py) | Track 2 (`S1` `POSTERIOR.md`) | Exact `Fraction` + `2*atanh` interval-log thresholds (`C_7`, `C_5`, 45-triangle `G_27`), `W_z^{adj} = alpha J + beta L_{1/2}` & `W_z^{all}` bridges, KL/rate-entropy identities, `S1` $p^*$ vs $E_z(p^*)$, `C_5` `RADIUS` tree branching, `CLARABEL` `TH(C_7^2)` uniform $E_z=0$, `S_{Cart,d}` decay, matched-size nulls |
| [`check_track3_b56_quotients.py`](check_track3_b56_quotients.py) | Track 3 (`S4` `B56` & Coupled Quotients) | `B56` representation bounds, $\mathbb{F}_7^{2k}$ symplectic spread ($7^k+1$ Lagrangians, $k=1,2$), $P_{xy}=1-M_{xy}^6$ clique/weight bounds, `Q_H^1`/`Q_H^2` 1-parity bounds, `G03-REVIEW`/`BOUNDARIES`/`HELPER_COST` controls, explicit 28v 4-component $K_7$-star $S_4 \subset Q_H^4$ & tagged-pair negative controls |

Run all three checks:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move104-continuous-trackm-posterior-extraction/checks/check_track1_continuous_trackm.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move104-continuous-trackm-posterior-extraction/checks/check_track2_posterior_cross_axis.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move104-continuous-trackm-posterior-extraction/checks/check_track3_b56_quotients.py
```
