# Independent checks

Standalone verifiers for Move 105 claims. Each verifier shares no code with generator scripts, runs single-threaded with `python3 -B -W error`, imports `scripts/calibration_suite.py`, and uses exact arithmetic (`fractions.Fraction`, $\mathbb{Q}(\sqrt{5})$, $\mathbb{F}_7$ / $\mathbb{F}_{49}$) or dual solvers (`CLARABEL`, `HiGHS`, OR-Tools CP-SAT).

| Verifier | Track / Seam | What it checks |
| :--- | :--- | :--- |
| [`check_track1_multilayer_3pt.py`](check_track1_multilayer_3pt.py) | Track 1 (`M1`, `S1` $\leftrightarrow$ `S6`) | Exact multi-layer chain identities & all-clique $(2s/7)^{d_1} m_{d_2}(s)$ bound ($s \in (0,1]$), `wick` $d=4,6,8$ dense-$p_A$ table, `Bispectral 2x2 Schur`, `3pt S3-DNN` universal kill of $r_{\mathrm{Lov}}^{\otimes d}$ ($\varepsilon \le 0.30$), finite-$d$ drift (`Q_7^2`, `K_{0.70}^2`, `C_5^3`), and falsification of edge-zero (`C_5`, `H_8`, `G_27: 7.0`) / skewness / `Candidate 2` Galois-$u_2$ / $v_1$-KL |
| [`check_track2_b56_corridor.py`](check_track2_b56_corridor.py) | Track 2 (`M2`, `S4` `B56`) | $\mathbb{F}_7$ & $\mathbb{F}_{49}$ symplectic spreads, exact $s_q \le 2 \iff \chi \le q+1$, Subcube-Helly normal form, exact bilinear rank $\le 2b$ & off-diagonal sign-rank, near-minimum $b$ degree bound ($\delta(1/2)$), expander exclusion (`ER_7` `53/13`, `Paley(17/29)`, `U_H(7)`), curated witnesses (`w6_b6_s4` `chi_f=33.0`, `w7_b7_s4` `chi_f=32.0`, `Q_H^2 <a>^2`), & Calibration Quartet |
| [`check_track3_cross_unpinned.py`](check_track3_cross_unpinned.py) | Track 3 (`M3`, `S1` & `S4`) | `C_5^4`/`C_5^6` `v_1=v_2=1` & `S_{2col}`, `C_5` `RADIUS` trees, `(A2)` $C_7$ Galois norm, falsification of all 6 `agy` cubic/frame candidates (`C_7^{1..5}` vs `RND`/`MIS`, `P_6`, `G_27`), `525`-vertex $S_{\mathrm{unpin}} \subset Q_H^8$ (`0/960,800` pinned-$h$), $\mathbb{F}_{49}$ equivalence, $\mathbb{P}^m(\mathbb{F}_7)$ ratios, & `DEEPEST_HOLE` Eq. (2) $d=1..10$ |
| [`check_move105_acceptance.py`](check_move105_acceptance.py) | Acceptance Gate (`M4`) | Independent black-box verification of the full Calibration Quartet (`W32.3`, `C_5^4` KF exact `Fraction`/`Q(sqrt(5))`, `C_5` `RADIUS` at $z_5$, `G_27` rank/Track M/45-triangle `L_{1/5}`, `H_8 <= C_7`, `P_6 === H_8_bar === K_3_bar`) and `calibrate_upper_functional` helper |

Run all four checks:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/checks/check_track1_multilayer_3pt.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/checks/check_track2_b56_corridor.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/checks/check_track3_cross_unpinned.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-31_move105-multilayer-3pt-b56-unpinned/checks/check_move105_acceptance.py
```
