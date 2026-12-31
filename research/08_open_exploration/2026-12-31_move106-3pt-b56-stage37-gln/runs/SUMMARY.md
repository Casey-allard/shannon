# Move 106 Compute Summary (Local Single-Thread Verifiers & `wick` CPU/CP-SAT/C++/SymPy/CLARABEL)

- **Baseline SHA:** `c0437acb564ddc4ce5770a012333e9004f415705` (`origin/main`)
- **Environment:**
  - **Local macOS:** Single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), dense `float64` matrices `N <= 500`, zero `ortools` or `sympy` imports in any `checks/*.py`, solvers `CLARABEL` and `HiGHS` (`linprog`/`milp`), exact `fractions.Fraction`, $\mathbb{Q}(\phi)$, $\mathbb{Q}(\rho)$, $\mathbb{F}_7$, and $\mathbb{F}_{49}$ arithmetic.
  - **Remote `wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`, `TMPDIR=/home/callard/shannon/scratch`), `CLARABEL` ($B_3 \rtimes S_3$ and $\mathrm{Stab}(z)$ symmetry reductions), zero-matmul bit-sliced OpenMP C++ (`g++ -O3 -march=native -fopenmp`, `uint64_t` bitplanes + `__builtin_popcountll` + `uint8_t`), `OR-Tools CP-SAT`, `PySAT Cadical195`, `HiGHS` LP/MILP, `SymPy 1.14.0`, and `scipy.optimize.least_squares` (LM). All remote/local `scratch/` intermediates and compiled binaries cleaned outside Git.

## 1. Milestone 1 — `check_track1_3pt_primal.py` (`PASS`) & `wick` `3pt`/`4pt Fz>>0`

- **Exact $\mathbb{Q}(\rho)$ & $\mathbb{Q}(\phi)$ algebraic verification (Theorems 1b-1 & 1b-2):**
  - Exact pure-`Fraction` field checks confirm $c = 1 - \min_u g_1(u)$, $\beta_7 = (-2 - 2\rho + 3\rho^2)/7 \approx 0.5910090485$, $\beta'_7 = \beta_7^2 \approx 0.3492916954$, $\beta_5 = (2 + \phi)/5 \approx 0.7236067977$, $\beta'_5 = \beta_5^2 \approx 0.5236067977$, $T_1 = \alpha_1^{-1}$, $T_2/q < 1$ (`0.58282647` on $C_7$, `0.65835921` on $C_5$), and $\tilde{R}_d(0)^{-1}/\vartheta_q^d \to \beta_q$ (`d=50`: `0.59100905` on $C_7$, `0.7236068` on $C_5$).
  - Exact Schur-complement decompositions $\mathrm{Schur}_0(M_d)$ and $\mathrm{Schur}_{0,z}(F_z)$ verified entrywise on $C_5^{1,2}$ and $C_7^{1,2}$; full $q^{2d} \times q^{2d}$ matrix $G_4$ PSD verified on $C_5^{1,2}$ (`-6.44e-17`, `-8.02e-17`) and $C_7^{1,2}$ (`-8.48e-17`, `-1.14e-16`) in `data/track1_3pt_primal.json`.
- **Live & `wick` `CLARABEL` SDPs (`data/track1_3pt_primal.json`):**
  - `3pt S3-DNN`: $C_5^1$ `2.236068 / 2.000000`, $C_5^2$ `5.000000`, $C_5^3$ (`wick` $B_3 \rtimes S_3$): `(3,0)=11.180340`, `(3,1)=10.962424`, `(3,2)=10.935670`, `(3,3)=10.935670`; $C_7^1$ `3.317667 / 3.000000`, $C_7^2$ (`11.006916 / 10.351224 / 10.269086`, live verified), $C_7^3$ (`wick`): `(3,0)=36.517285`, `(3,1)=35.375031`, `(3,2)=35.341158`, `(3,3)=35.341170`.
  - `4pt Fz>>0`: $C_5^1 = 2.000000$, $C_7^1 = 3.000000$ (live); $C_5^2 = 5.000002 / 5.000000$, $C_5^3$ (`wick`): `(3,1)=10.733679` (`> 10.729490`), `(3,3)=10.440433` (`> 10.000000`); $C_7^2$ (`wick`): `11.006939 / 10.286209 / 10.002489`.
- **Part (1a) Non-Realizability & Shell Audits:**
  - Fourier triple-amplitude excess on `3pt` $M^*$ (`+4.904e-3` on `Q_7^2`, `+4.054e-3` on `M_{2,1}`) vs. `S5(a)` $\tilde{M}_2$ (`<= 4.44e-16`), while $\tilde{M}_2$ violates $\sum M^2 = \sum R^3$ (`0.002035 < 0.003202`, i.e., `4.8872 < 7.6884` scaled by $49^2$), satisfies $M_{00} \ge R_0^2$, $\widehat{R} \ge 0$, and suffers `Tr(M^2)/R(0)^3` decay (`1.2823 -> 0.7750 -> 0.3885 ~ 0.74525^d`) and `eff_rank` blowup (`~ 4.4518^d`). Genuine `C_7^2 I_{10}` has `52.0%` mass on `(0,1,1)` (`C_5^4` KF `57.6%` on $(\pm 1, \ge 2)$).

## 2. Milestone 2 — `check_track2_b56_interior.py` (`PASS`) & `wick` Bit-Sliced C++/CP-SAT/HiGHS

- **Part (2a) Proof-Side Barriers Verified:**
  - Thinned $C_5^{\boxtimes m}[S]$ ($m=4,5,6$; `N=28, 65, 151 <= 500`, `HiGHS` MILP `alpha = 12, 25, 52`, edge densities `0.1455 -> 0.0784 -> 0.0445`).
  - Joint Hadamard–Subcube Rigidity $P \circ (BB^\top) = \mathrm{diag}(2^{b-w(x)}) \pmod 7$ verified on `w6_b6_s4` (`223v`: non-edge $\omega_7 \neq 0$ `13,511/14,204 = 95.1%`, `rank_{F_7}(P) = 34` vs `rank_{F_7}(J-A) = 222`, `rank_{F_7}(BB^T) = 56`) and `w7_b7_s4` (`271v`: `20,377/21,494 = 94.8%`, `rank_{F_7}(P) = 37` vs `270`, `rank_{F_7}(BB^T) = 85`).
  - Forster $\|S\|_2$ & face-rank controls: $N/\|S\|_2 \in \{3.0469, 3.3010, 2.5751, 3.3750, 1.4506\}$ across `w6_b6_s4`, `w7_b7_s4`, `C_5^2`, `G_27`, `ER_7`; single-axis faces `(+, -, 0)` keep symplectic rank `4`.
- **Part (2b) `wick` Scaling Sweep ($b \in [6, 16], s \in \{4, 6, 8\}$ over $\mathbb{F}_7, \mathbb{F}_{49}$) (`data/track2_b56_interior.json`):**
  - Exact middle-layer identities verified at `L(4,2)` (`24v, alpha=4`) and `L(6,3)` (`160v, alpha=8`).
  - Projective clique search lower bounds on `wick`: $\omega(\Gamma(\mathbb{P}(\mathbb{F}_7^4))) \ge 33$, $\mathbb{F}_7^6 \ge 56$, $\mathbb{F}_7^8 \ge 64$, $\mathbb{F}_{49}^4 \ge 373$.
  - `N > 500` $\mathbb{F}_7$ witnesses verified purely sparsely (zero dense `float64` > 500): `F7_6_b8_s6` (`628v, 78,321e, exact alpha=21, chi_f=60.0, rate=0.2427`), `F7_8_b8_s8` (`807v, alpha=24, chi_f=72.0, rate=0.2197`), `F7_6_b10_s6` (`730v, 101,555e, exact alpha=16, orthant_dual=16.0, rate=0.2388`), `F7_8_b10_s8` (`936v, 167,254e, exact alpha=16, orthant_dual=16.0, rate=0.2261`), plus `b=12,14,16` CP-SAT brackets decaying monotonically to `<= 0.1588` at `(16,8)`.
  - $\mathbb{F}_{49}$ witnesses verified sparsely: `w6_k10_f49` (`2,230v, alpha=14, chi_f=330.0, 340-clique`), `p3_8_l234_f49` (`1,680v, alpha=16, 256-clique`), `F49_4_b8_s4` (`3,200v, alpha=32`), `F49_4_b10_s4` (`3,200v, alpha=16`), and `w6_sq_f49` (`49,729v, alpha=196, chi_f=1,089.0`, `w6_b6_s4` `eigvalsh(J+Y) <= 14.000000066`). All satisfy $N^{1/b} < t = 5.216755$.

## 3. Milestone 3 — `check_track3_stage37_gln.py` (`PASS`), `wick` CP-SAT/`Cadical195`, & `constantterm/gln` Audit

- **Exact $\mathbb{F}_7$ CP-SAT / `Cadical195` (`data/track3_stage37_gln.json`):**
  - `21/21` calibration budgets on $C_5, \overline{C_7}, P_6$ (`minrk=3`): all `15/15` sub-3 budgets `INFEASIBLE` (`2.29s–43.31s`); all `6/6` rank-3 budgets `OPTIMAL` (`3.30s–15.06s`), with `6/6` plus `2/2` $C_7$ positive witnesses (`K(3,1,0)` `rect_price_UB = 6.656854`, `K(4,0,0)` `rect_price_UB = 4.0`) verified entrywise mod 7.
  - Targeted $C_7$ exact certificates: `K(3,0,0)` $GL_3(\mathbb{F}_7)$ WLOG-fixed `INFEASIBLE` (`0.0015s`); `IsSquare` `1t_2221` `UNSAT` (`0.3618s`) and `2t_2211_1111` `UNSAT` (`6.2442s`).
  - `CR_{0,2}` extension: `C5_diag_Class1_r2` `UNSAT` (`272` cuts, `1.644s`) and `C7_diag_K4_r3` `UNSAT` (`576` cuts, `45.578s`); bounded real/complex LM on `C7_diag_Class1_r3` hits `9.86e-7` / `9.52e-21` train cost while held-out validation lines stay full rank (`val_max_sigma4 = 0.5392 / 0.5801`). Full non-diagonal `CR_{0,2} <= 3` stays `[OPEN]` (`0` witnesses across `510`–`1,220` CEGAR cuts).
- **Field-independent & $\mathbb{Q}(2\cos(\pi/7))$ checks:** `27/64` Class #1 masks (`peel_orders=0`), `21/21` $C_7$ pair removals (`alpha=3`), `27/27` $D_7$ orbits of `K(2,1,0)` Subcase `(3iii)`, `613` `IsSquare < 4` cases, exact $\mathbb{Q}(y)/(y^3-y^2-2y+1)$ `Fraction` identities ($\vartheta(C_7)\vartheta(\overline{C_7})=7$, `CLARABEL` diff `<= 3.41e-9`), and single-4-cycle MPS / `IsSquare` certificate-price floor $P_\square(T) := \min_{a \in [0,1]}(r_1 r_3)^a(r_2 r_4)^{1-a} \ge \operatorname{minrk}_{\mathbb{F}}(G) \ge H_f^{\mathbb{F}}(G)$ across `C_5, C_7, C_7_comp, G_27, P_6, H_8`.
- **`constantterm/gln` static audit summary (read-only on `wick` NVMe):** `129,497` `.lean` files (`18,202,147` lines, `1,169,360` theorems, `53` shards, `0` custom axioms/`sorry` outside `Challenge.lean`, `14/16` zero-transfer pillars, not locally Lean-compiled).

## 4. Milestone 4 — Black-Box Acceptance & Calibration Quartet (`check_move106_acceptance.py`, `PASS`)

- Zero-shared-code local verification (`19s`, `exit 0`) confirmed: `calibration_suite.run_selftest()` (`PASS`), `W32.3` (`7.0000000002`), `C_5^4` KF (`-16/625`), `C_5` `RADIUS` (`kappa = 3.355011`, `E_{z_5}` decay `0.07721 -> 0.00481 -> 0.00028`), `G_27` (`vartheta = 9.0, rank_R = rank_{F_7} = 7`), `H_8` (`3.301694342465`), `P_6 = 3.0`, Track 1 `Q(phi)`/`Q(rho)` + live `CLARABEL` spot-checks, Track 2 sparse `N > 500` witnesses + duals, Track 3 `8/8` $\mathbb{F}_7$ witnesses + `Q(2*cos(pi/7))` + $H_f^{\mathbb{C}}$ floors, and read-only/clean-tree hygiene.
