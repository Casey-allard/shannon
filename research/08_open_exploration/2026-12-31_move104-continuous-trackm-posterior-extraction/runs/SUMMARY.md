# Move 104 Compute Summary (Local Single-Thread Verifiers, Exact Arithmetic & `wick` Probes)

- **Baseline SHA:** `f5274628bb3ddc662f433bac0f0723ef9f8512e7` (`origin/main`)
- **Environment:** Single-threaded macOS CPU (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), dense `float64` matrices `N <= 500` (FFT/Kronecker matrix-free contractions for $N > 500$), solvers `CLARABEL`, `HiGHS`, `L-BFGS-B` softmax, Pairwise Frank–Wolfe, `SLSQP`, and exact `fractions.Fraction` / $\mathbb{F}_7$ / $\mathbb{F}_{7^k}$ arithmetic, plus remote `wick` CP-SAT probes (`32` CPUs, `CUDA_VISIBLE_DEVICES=""`). All scratch cleaned.

## 1. Milestone 1 — `check_track1_continuous_trackm.py` (`PASS`)

- **Exact 3-term Fourier–Gram decomposition & `C_5^4` KF exact `Fraction` calibration:**
  - Subsets of `c5_nonlinear_keyed_flat_4d()`: `(0,1)` `unc = 1/25, C_mix = 0`; `(0,2), (0,3), (1,2), (1,3)` `unc = 9/125, C_mix = -4/125`; `(2,3)` `unc = 41/625, C_mix = -16/625`.
  - Exact symmetrized average: `unc = 41/625`, `delta_face = 0`, `C_{4,2}^{mix,sym} = -16/625`, total `= 1/25` (`Psi_{4,2}^{sym} = 25.0`, exact KKT, `E/M^2 = 9.0`).
- **Part (a) — Fluid-collapse falsifiers (`K_s` and `(M_{d,k})_{sym}`):**
  - Product `m_1(s)^{-1}` (`s = 0.60..0.90`): `3.258065, 3.212121, 3.176471, 3.142857, 3.111111, 3.081081, 3.052632` (`< vartheta_7`).
  - `Lemma X4` (`max |q_3| = 0.55495813 = u_1`): `{0,+-3}^k` subspace roots (`HiGHS`+FW) `2.793251` (`k=1`), `2.839819` (`k=2`), `2.805115` (`k=3`).
  - Linear subspaces on `K_{0.70}`: `d3_k2 = 3.074535`, `d4_k2 = 2.645751`, `d5_k3_linIS = 2.971630`.
  - Stationary 1-step Markov chains (`L-BFGS-B` softmax): `min_rho(T_P) = 0.31132081` (`m_1 = 0.31132075`, `inv = 3.212121` at `s=0.65`), `0.31818208` (`m_1 = 0.31818182`, `inv = 3.142855` at `s=0.75`), `0.32456153` (`m_1 = 0.32456140`, `inv = 3.081080` at `s=0.85`).
  - Single-layer keyed-flat on `C_7^4` (`s=0.70`): `3.162278` (`IS10 x IS10`), `3.215621` (`p21 x p21`).
  - Seeded `Psi_{d,k}^{sym}(C_7)` (`d=2..5`, beating uniform and Dirichlet nulls at all pairs): `(2,1) = 10.286208` (`3.207212`, `KKT = 2.40e-14`), `(3,1) = 33.294550` (`3.217049`, `1.39e-7`), `(3,2) = 33.000000` (`3.207534`, `1.39e-17`), `(4,1) = 110.160771` (`3.239715`, `5.00e-5`), `(4,2) = 108.500756` (`3.227440`, `1.38e-11`), `(4,3) = 108.235629` (`3.225467`, `2.90e-10`), `(5,1) = 373.205287` (`3.268809`, `6.30e-5`), `(5,2) = 369.330729` (`3.261993`, `1.05e-5`), `(5,3) = 368.159492` (`3.259922`, `5.94e-6`).
  - `M94` separators on `C_7^{2..5}` continuous minimizers: `E/M^2` climbs `5.283 -> 55.679` (vs `9.0` on `C_5^4` KF), `all3_frac` climbs `0.0 -> 0.6218`, `v1_T_std` in `0.0699..0.1684` (`W_+` in `0.461..0.714`).
- **Part (b) — Non-conic Bochner, `M91` Fiber-Gram & `C_5`/`G_27` controls:**
  - Autocorrelation Bochner LP collapse (`R = r_Lov^{otimes d}`): exact `vt_7^{-d}` across `(2,1), (3,1), (3,2), (4,2)` (`max_err = 6.94e-18`), while `<J_7, X_Lov> = 3.317667 > 3.0 = 3 Tr(X_Lov)` proves `X_Lov not in CP_7`.
  - Explicit `C_7^2` near-uniform density (`eps = 0.2`) has `delta_face = 0.0` (`< 1e-15`) and `C_{2,1}^{mix} = -0.00027692 < 0`.
  - `M91` Fiber-Gram off-face lift (`m=1, 2`): `min ||G - X_Lov/T||_F^2 = 8.961e-5` (`m=1`, `p_L` ratio `1.0311`), `2.491e-5` (`m=2`, `p_L` ratio `1.0464`); warm-started `min <Q,G>/<J,G> = 0.321552` (`m=1`), `0.315819` (`m=2`, `p_L` ratio `1.0425`, vs `1/vt_7 = 0.301417`).
  - `C_5 (5,2)` seeded `53.235500` (`KKT = 1.44e-7 < 5^{5/2}`); `G_27 (2,1) = 42.142857 = 295/7`, `(3,1) = 315.321169`, `(3,2) = 216.000000`.

## 2. Milestone 2 — `check_track2_posterior_cross_axis.py` (`PASS`)

- **Exact `Fraction` + `2*atanh` interval-log thresholds & `G_27`:**
  - `C_7`: `rT7 = 0.00792620593`, `zT7 = 0.003195813044` (`1/zT7 = 312.909418`), `F_7(p_0 + c*0.000205) - F_7(rT7) = +3.33059e-8 > 0`.
  - `C_5`: `rT5 = 0.021271446756`, `zT5 = 0.014489170115` (`1/zT5 = 69.017065`).
  - `G_27` 45-triangle channel (`z = 1/200`): `W_z^T = alpha_{27} J + beta_{27} L_{1/5}(G_27)`, `inf E_{1/200} >= 0.03620562 > 0`, `6`-IS gives `7.154652`.
- **Exact `POSTERIOR` $\leftrightarrow$ `Track M` $\leftrightarrow$ `S1` bridge identities (`Fraction` + tensor):**
  - `C_5^2` (`z=1/69`): `E_z = 2.51994558`, `KL_unif_fwd/d = 0.18276137 = 0.09955050 + 0.08321087`, `E[W^2] = 1.21638103`.
  - `C_7^1` `I_3` (`z=1/313`): `E_z = 12.61341108`, `KL/d = 0.51228684 = 0.30448052 + 0.20780633`, `E[W^2] = 1.16298934`; non-uniform `(0.8, 0.15, 0.05)` at `z=1/100`: `br_E = 0.552847 > br_C = 0.238379 > br_HX = 0.205681 >= 0`.
  - `C_7^2` `I_10`: `E_z = 8.00750776`, `KL/d = 0.27601496 = 0.15811999 + 0.11789497`, `E[W^2] = 1.21582808`.
  - Larger witnesses (`z=1/313`, `C_5^4` KF at `1/69`): `C_5^4` KF `2.23802385` (`min_pi = 2.237919`), `I_33` `6.62868659` (`min_pi = 6.628508`), `I_108` `6.00450074`, `I_367` `5.11335723`.
  - Second-moment blowup rate: `beta_7 / vartheta_7 = 1.0316816 > 1`, `beta_5 / sqrt(5) = 1.0401652 > 1`.
- **`S1` minimizers vs `E_z(p^*)` & cross-axis obstructions:**
  - `C_5^2` (`s >= u_1`): `Delta_S1 = 0.0`, `E_{z_5}(p^*) = 2.520626`; `C_7^3` (`s=0.5650 -> 0.9900`): `Delta_S1` `0.215238 -> 0.020948`, `E_{1/313}(p^*)` `0.187204 -> 5.634382`.
  - `C_5` `RADIUS` tree branching `mu > 1` verified at `s = 0.10 (d=10), 0.05 (d=20), 0.03 (d=34), 0.025 (d=120)`; `kappa(B_{z_5}) = 3.355011` (`C_7: 4.544372`).
  - `CLARABEL` `TH(C_7^2)` uniform `E_z = -7.93e-17` (`= 0`); `S_{Cart,d}` (`d=1..6`) decays `12.613411 -> 0.064656 -> 0.026423 -> 0.004510 -> 0.001227 -> 0.000301`; matched-size `Cart`/`Unif` nulls exceed actual IS `E_{1/313}` on all `I_10..I_367`.

## 3. Milestone 3 — `check_track3_b56_quotients.py` (`PASS`) & `wick` Probes

- **Independent controls (`0` loss):** `C_5^4` KF `25`-IS, `G_27` `6`-IS, `C_7^2` `10`-IS verified.
- **`B56` symplectic spread, clique/weight bounds & `Q_H` checks:**
  - `Q_H` `539` non-confusable pairs, `54`-coord wedge verified, exact $\mathbb{F}_7^4$ symplectic spread (`50` planes covering `2401` vectors).
  - `Q_H^1` 1-parity exhaust max `|S|/alpha = 3.5` (uniquely on `<(1,2)>`, `<(1,3)>` up to shift); `Q_H^2` `<(1,2)>^2` gives `49/4 = 12.25`.
  - `G03-REVIEW` / `BOUNDARIES` / `HELPER_COST` / `EXTRACTION` controls: $\mathbb{P}(\mathbb{F}_7^{2k})$ (`k=1`: `N=8, rk=2, B^2=I`; `k=2`: `N=400, rk=4, B^2=49I+8J`), cubic-norm `343v` (`eta=0.105263, b >= 29.996`), Frankl–Rödl `Y_8` (`rk_{F_7}=8, eta=1/7, K_{16,16}`), `V^k cup U^k` (`k=2,3`), `7^a`-multiplicity (`7, 49, 343`), `C_5^2` PSD complement sum `125.0`, diamond `d=2` identity.
  - Remote `wick` CP-SAT probes (`numerical`, 32 CPUs): `Q_H^2` (`c=(1,2)`) reaches `|S| >= 101` (`101*7 = 707 < T^6`); `b=6` skew-symmetric `{0,+1,-1}^6` (`729v`) greedy admissible sets `|V| in [148,168]`, exact `OPTIMAL` `alpha in [40,49]`, `|V|/alpha in [3.306, 3.700]`.
- **Non-product coupled two-check quotients & negative control:**
  - Explicit `S_4 subset Q_H^4`: `28` vertices, `4` disjoint $K_7$-components, `4` pairwise disjoint check sets $\mathcal{B}_{D_j}$ of size `84`, `L = 7`, `J = 4`, `P = 48/49`, `alpha = 4` (tight with Theorem 3.1 $\chi_f \le L_1 L_2$).
  - Tagged-pair negative control `{0,(3,6)}^{2m} x tails`: `m=2` (`16v, 8 comps, tail_rk=2, shared_rk >= 1, alpha=8`) and `m=3` (`52v, 26 comps, tail_rk=3, shared_rk >= 2, alpha=26`).

## 4. Calibration Quartet

- `calibration_suite.run_selftest()` returned `status: PASS` in all three standalone verifiers (`vartheta(C_5)=2.2360679793`, `vartheta(C_7)=3.3176672104`, `vartheta(bar(C_7))=2.1099162676`, `vartheta(G_27)=9.0000000924`, `rank(I-G_27)=7`, `c5_4d_nonlinear_keyed_flat_size=25`, `W32.3` `[2.1099162642, 2.2360679775]`).
