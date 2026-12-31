# Move 105 Compute Summary (Local Single-Thread Verifiers, `wick` CPU/CP-SAT/C++, & `agy` Duel)

- **Baseline SHA:** `3d27182121c4b838384934e19035cb832f4fb68a` (`origin/main`)
- **Environment:**
  - **Local macOS:** Single-threaded (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), dense `float64` matrices `N <= 500`, solvers `CLARABEL`, `HiGHS`, Pairwise Frank–Wolfe, exact `fractions.Fraction`, $\mathbb{Q}(\sqrt{5})$, $\mathbb{F}_7$, and $\mathbb{F}_{49}$ arithmetic.
  - **Remote `wick`:** 32 CPUs (`CUDA_VISIBLE_DEVICES=""`), zero-matmul OpenMP bit-sliced C++ (`g++ -O3 -march=native -fopenmp`), OR-Tools CP-SAT, `CLARABEL` ($B_3 \times S_3$ symmetry reduction), and block-slice Kronecker optimizers. All remote and local `scratch/` intermediates and raw `agy` transcripts cleaned outside Git.

## 1. Milestone 1 — `check_track1_multilayer_3pt.py` (`PASS`) & `wick` Part (1a)/(1b)

- **Part (1a) `wick` Multi-Layer & Dense-$p_A$ Fluid Optimizations on $K_s^{\otimes d}$ (`data/track1_fluid_and_3pt.json`):**
  - $d=4$ (`s=0.60, 0.70, 0.80`): unconstrained `3.266108, 3.231745, 3.227021`; `2+2` free $p_A$ `3.266325, 3.199370, 3.153872`; `2+2` dense-$p_A$ (`supp>=12`, $\|p_A\|_2^2 \le 0.067 < \vartheta_7^{-2}$) `3.265251, 3.189743, 3.141088`; `2+2` uniform $p_A$ `3.224575, 3.113188, 3.033193`.
  - $d=6$ (`s=0.60, 0.70, 0.80`): `3+3` free `3.260554, 3.185888, 3.128769`; `3+3` dense40 `3.261061, 3.176498, 3.124146`; `2+2+2` sparse/dense12 `3.261443/3.220589`, `3.208997/3.029813`, `3.179452/3.090048`; `1^6` free/dense4 `3.243551/3.181818`, `3.139090/2.932535`, `3.042812/2.693004`.
  - $d=8$ (`s=0.60, 0.70, 0.80`): `4+4` dense130 ($\|p_A\|_2^2 \le 0.0055 < \vartheta_7^{-4}$) `3.234571, 3.104046, 2.994066`; `2+2+2+2` sparse/dense12/unif49 `3.253296/3.211725/3.200605`, `3.192565/3.012354/2.970870`, `3.141796/2.824788/2.764832`.
  - Exact all-clique averaging bound $(2s/7)^{d_1} m_{d_2}(s)$ verified numerically against random dense $p_A$ and shifts for $s \in (0, 1]$ (with strict fiber gap when $C < m_{d_1}(s)\vartheta_7^{d_1}$).
- **Part (1b) `3pt S3-DNN` (`CLARABEL`) & Falsification Gate:**
  - `Bispectral 2x2 Schur` verified on random distributions (`max_err <= 4.52e-12`).
  - 1D $C_7$ `CLARABEL`: $(1-\varepsilon) r_{\mathrm{Lov}} + \varepsilon (\mathbf{1}/7)$ infeasible for $\varepsilon \in [0, 0.30]$, feasible for $\varepsilon \ge 0.40$ (killing $R = r_{\mathrm{Lov}}^{\otimes d}$ for all $d \ge 1$).
  - Calibration & drift: $C_5^1 = 2.236068$, $C_5^2 = 5.000000$; $C_7^1$: `3.317667` ($L_{u_1}$), `3.183016` ($K_{0.70}$), `3.000000` ($Q_7$); $C_7^2$: `10.351225` ($(M_{2,1})_{\mathrm{sym}}$), `10.269087` (`root = 3.204542` on $Q_7^{\otimes 2}$), `10.465281` (`root = 3.235009` on $K_{0.70}^{\otimes 2}$).
  - `wick` $B_3 \times S_3$ orbit-compressed `CLARABEL` on $C_5^3$ ($N=125$): `(3,1) = 10.962418` (`> 10.729490`), `(3,2) = 10.935665` (`> 10.285532`), `(3,3) = 10.935664` (`> 10.0`).
  - Unreduced $T(z,\cdot,\cdot) \succeq 0$ fails `C_5` (`2.0`) and `H_8` (`3.0`) (`G_27: 7.0`); zero-mode skewness fails `I_33` (`-0.000597`) and near-uniform $C_7^2$ (`-8.33e-6`); `Candidate 2` Galois $u_2 > 1$ PSD collapses to $O(\varepsilon^3)$ around uniform (explicitly verified in `check_track1_multilayer_3pt.py`); $D_{\mathrm{KL}}(v_1/7^d \| \mathbf{1}/7^d)$ vanishes on `C_5^4` KF and $(1,3)$-mode $C_7^2$.

## 2. Milestone 2 — `check_track2_b56_corridor.py` (`PASS`) & `wick` C++/CP-SAT/HiGHS

- **Exact $\mathbb{F}_q$ algebraic & spectral controls:**
  - $\mathbb{F}_7$ and $\mathbb{F}_{49}$ symplectic spreads ($7^2+1 = 50$ planes on $2{,}401$ vectors; $49+1 = 50$ lines on $2{,}401$ vectors in $\mathbb{F}_{49}^2$); exact $s_{\mathbb{F}_7} \le 2 \iff \chi \le 8$; Subcube-Helly normal form, exact bilinear rank $\le 2b$ check for $m(x,y)$ (off-diagonal $\mathrm{sign\text{-}rank}(A_{\overline{G}} - A_G - I) \le 2b+1$), and near-minimum $b = \log_2 N + o(\log N)$ degree/Markov bounds ($\epsilon = 1/2 \implies b \ge 1.07292\log_2 N$; error term $+ O(\log(1+s_q^{q-1})\log b + \log b)$ for $\delta \in [0,1]$, trivial for $\delta > 1$) verified.
  - Expander controls: `ER_7` (`57v, alpha=15, exact chi_f=53/13=4.076923, lambda_2=2.6458`), `Paley(17)` (`alpha=3, chi_f=5.6667`), `Paley(29)` (`alpha=4, chi_f=7.25`), Hermitian Unital `U_H(7)` (`344v`), $Q_H^2 \langle (1,2) \rangle^2$ (`49v, alpha=4, chi_f=12.25, b <= 8, exact s = 4`).
- **Remote `wick` Bit-Sliced C++ / CP-SAT & HiGHS Witnesses (`data/track2_b56_witnesses.json`):**
  - Random skew-symmetric $M_{xy} = x^\top B y \pmod 7$ (`200` samples $\times 5$ greedy orderings): $b=6$ `|V|=155, |V|/alpha=5.7407`; $b=7$ `|V|=306, 5.3684`; $b=8$ `|V|=630, 5.5752`.
  - Nonlinear $\mathbb{P}(\mathbb{F}_7^4)$ witnesses ($s = 4$): **`w6_b6_s4`** (`b<=6, |V|=223, |E|=10,549, exact alpha=14, |V|/alpha=15.9286, exact chi_f=33.0, ln(chi_f)/(b+s)=0.3497`) and **`w7_b7_s4`** (`b<=7, |V|=271, |E|=15,091, exact alpha=14, |V|/alpha=19.3571, exact chi_f=32.0, ln(chi_f)/(b+s)=0.3151`), both cross-verified between CP-SAT and HiGHS MILP/LP + clique-MILP column generation.
  - $Q_H^3 \langle (1,2) \rangle^3$: $c=(1,2,4)$ greedy reaches `|S|=87 < t^3 = 141.97`, `alpha=7`, `|S|/alpha=12.4286`.

## 3. Milestone 3 — `check_track3_cross_unpinned.py` (`PASS`), `agy` Duel, & `wick` CP-SAT

- **Cross-Family `agy` Duel (transient `mktemp -d`, raw transcripts kept outside Git):**
  - `claude-opus-5-5-high` (`EXIT=0`) + `gemini-4-neon-high` (`EXIT=0`) generated six candidate cubic/Galois/frame invariants, all tested immediately against `C_5^4` KF, `C_5^6` MDS (`M=125`) & `RADIUS` (`M=100`), `G_27`, `H_8`, `P_6 = 3`, `W32.3`, and $C_7^{1..5}$ vs `RND`/`MIS` nulls:
    1. Tri-Conjugate Galois Potential: killed on `P_6` (`u_1` shared) & `C_5^4 RADIUS` (`86.78%` $\Phi_1 \neq 1$, `min nz |N|=1.0`).
    2. Galois-Split Haemers `minrank_F(C_7^2)=11`: killed by `cycle18` Thm A18.1 (`>= 12`) & Bukh–Cox ($H_f^{\mathbb{F}}(C_7) = 3.5$).
    3. Galois-Twisted Ruzsa Doubling & $U^3$: `d_{\tau_2}/d` reaches `0.34657` (`C_5^4 RADIUS`) & `0.8047` (deep `RADIUS`); `U3_8/mu6` `152.59` (`C_5^4 RADIUS`) vs `5.26` (`C_7^3`).
    4. Galois-Dilated 3-Pt Boolean Convolution (`I_spill`): false-fires `0.9209` on `C_5^6 RADIUS`; on $C_7^5$, `MIS` (`1.7108`) exceeds `OPT` (`1.6425`).
    5. 2-Block Lovász-Pushforward KL (`K_2`): `z=0` false-fires `0.1580` on `C_5^6` MDS; at `z=u_1`, `OPT` decays `0.02058 -> 0.000306` ($7\times$ below `MIS` `0.00221` at $d=5$).
    6. Rank-$3^d$ Quantum Frame (`D_vN^fr`): `C_7^{1..5}` `OPT` drops `0.05108 -> 0.00653`, $10\times$ below `RND` (`0.06583`) and $8\times$ below `MIS` (`0.05180`) at $d=5$.
- **Unpinned-$h$ Witness & `DEEPEST_HOLE` (`data/track3_unpinned_witness.json`):**
  - Explicit `525`-vertex $15 \times K_{35}$ witness $S_{\mathrm{unpin}} \subset Q_H^8$ constructed via `wick` CP-SAT (`8,925` internal edges, `0` cross/0-shift edges, `rank=6`, `alpha=15`, `0 / 19,608` $\mathbb{P}^5(\mathbb{F}_7)$ and `0 / 960,800` total pinned-$h$ survive).
  - Verified $Q_H^1[B_0] \cong C_7^2$ (`alpha = 10`), $\mathbb{F}_{49}$ symplectic spread (`2,401` vectors), $\mathbb{P}^m(\mathbb{F}_7)$ tightness ratios (`N_5/M_5 = 350.12 > 47.09`), and `DEEPEST_HOLE` Eq. (2) finite-$d$ bounds $d = 1..10$ (`nu < 1` at $a \le r_T$).

## 4. Acceptance & Calibration Quartet (`check_move105_acceptance.py`, `PASS`)

- Independently verified all 7 calibration checks under single-threaded `python3 -B -W error`: `calibration_suite.run_selftest()` (`PASS`), `W32.3` window `[2.1099162642, 2.2360679775]`, `C_5^4` KF exact `Fraction` / $\mathbb{Q}(\sqrt{5})$ (`unc = 41/625, delta_face = 0, C_{4,2}^{mix,sym} = -16/625, v_1 \equiv v_2 \equiv 1, S_{2col}, E/M^2 = 9`), `C_5` `RADIUS` (`r_{T,5} = 0.0212714468, z_5 = 0.0144891701, kappa = 3.355011, mu > 1` at `d=10..120`, slice-disjoint `E_{z_5}` decay `d2..d6`), `G_27` (`rank = 7`, `vartheta = 9.0`, `Track M (2,1) >= 295/7`, `45`-triangle `L_{1/5}`, `inf E_{1/200} >= 0.0362056`), `H_8 <= C_7` (`alpha = 3, alpha^2 = 10, vartheta = 3.301694342465`), and `P_6 === H_8_bar === K_3_bar` (`vartheta = 3.0`).
