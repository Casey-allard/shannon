# Move 103 Compute Summary (Local Single-Thread Verifiers & Exact Probes)

- **Baseline SHA:** `a3444cc7d7953dc0a06e4b88ef3ac6c77d73b61e` (`origin/main`)
- **Environment:** Single-threaded macOS CPU (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`), dense `float64` matrices `N <= 500` (matrix-free contractions for $N > 500$), solvers `CLARABEL`, `HiGHS`, `L-BFGS-B` softmax, Pairwise Frank–Wolfe, and `SLSQP`. All scratch cleaned.

## 1. Milestone 1 — `check_s1_hard_phases_trackm.py` (`PASS`)

- **Exact `HARD_PHASES` constants & $n=2$ bounds:** $a = 0.4713920133$, $s_* = 0.316970$, $s_{**} = 0.458300$, $s_{\mathrm{Parseval}} = 0.599630944$.
  - `HiGHS` spectrum-only LP ($n=2$): exact tracial ceiling `(1+\rho)/49 = 0.0375748244`, $s_{\max}(2) = 0.447031123$.
  - `SLSQP` full $R \ge 0, R(d)=1_{d=0}$ phase optimization ($n=2$, `< 1e-10` feas viol): $M E(h) = 1.312037$ ($s=0.00$) to `1.364001` ($s=0.44$).
  - `L-BFGS-B` exact tracial spectrum $R=R_0$ phase minimization: `1.190160` ($n=1$), `1.323873` ($n=2$), `1.620458` (`1.614272` deeper, $n=3$).
  - Flatness transfer failure: `C_5^4` KF `max|F|/|F(0)| = 1.000000`; $C_7^2$ `10`-IS `0.740581` (`0.711521` min across 10-ISs) with `11/49` vertices having $K_2\mathbf{1}_S > 1$ (`max = 1.170915`).
- **`F_n` `Lasserre-2/3` (`CLARABEL`):**
  - $C_7^1$: `RLT+DNN = 1.0` $\to$ `Lasserre-2 = 1.04177701` $\to$ `Lasserre-3 = 1.16847047` (exact $F_1 = 1.187744194$).
  - $C_5^1$: `RLT+DNN = 1.0` $\to$ `Lasserre-2 = 1.06524759` $\to$ `Lasserre-3 = 1.13049517` (exact $F_1 = 1.1304951685$).
- **`Track M` (`CLARABEL` DNN + dual-solver `L-BFGS-B` softmax / Pairwise FW + `SLSQP`):**
  - `CLARABEL` `DNN` collapse: `M21_unsym_C7 = 11.00691709`, `M21_sym_C7 = 11.00691573` ($= \vartheta(C_7)^2$).
  - $C_7$: $\Psi_{2,1} = 10.31766721$ (unsymmetric $\mathcal{C}_{2,1} = -0.029622$ on `p21`, vs `-0.029732` on an alternate degenerate `7+T` minimizer), $\Psi_{2,1}^{\mathrm{sym}} \ge 10.286208$ (averaged $\mathcal{C}_{2,1}^{\mathrm{sym}} = -0.029187$ on `p21_sym`, beating softmax local basin `10.250378`), $\Psi_{3,1} \ge 34.632953$ (`34.864136` deeper), $\Psi_{3,1}^{\mathrm{sym}} \ge 33.605757$, $\Psi_{3,2}^{\mathrm{sym}} \ge 33.254304$.
  - $u_1$-face $\mathcal{P}_d$ drop (`HiGHS` FW): $\Psi_{2,1}|_{\mathcal{P}_2} \ge 9.297403$ (`9.681285` deeper), $\Psi_{3,1}|_{\mathcal{P}_3} \ge 32.003164 < 33 = \alpha(C_7^3)$.
  - $C_5$ & $G_{27}$ calibration: $\Psi_{2,1}^{\mathrm{sym}}(C_5) = 5.0$, $\Psi_{3,1}(C_5) = 11.180340$, $\Psi_{3,1}^{\mathrm{sym}}(C_5) \ge 10.729490$, `C_5^4` KF exact KKT on $(M_{4,2})_{\mathrm{sym}}$ (`0.04` / `25.0`, `1e-15` err); matrix-free Pairwise FW $\Psi_{2,1}^{\mathrm{sym}}(G_{27}) \ge 42.142857$ (`295/7`, `KKT slack = 3.35e-10`).

## 2. Milestone 2 — `check_s1_blind_and_double.py` (`PASS`)

- **Analytic `--blind` $\|S_1\|_{2\to p} \le 1$ constants:**
  - $C_7$ ($\rho_1 = 0.8019377358$, $C = 1.2469796037$): verified $A(R) = 1.06949522 \le 1.2594494 = \frac{p}{2\rho_1}$ at $p=2.02$ (`s_0=8.808317, R=21.575882`) and $A(R) = 1.29078392 \le 1.29187087$ at $p=2.072$ ($\delta_7 = 0.03474903$).
  - $C_5$ ($\rho_1 = 0.6180339887$, $C = 1.6180339887$): verified at $p=2.10$ ($A(R)=1.29338804 \le 1.69893569$) and $p=2.220$ ($A(R)=1.79284658 \le 1.79601773$, $\delta_5 = 0.0990991$).
  - Sharp $p_*(C_5) = \varphi^2 = 2.6180339887$ ($\delta_5^* = \sqrt{5}-2$): $r\in[0,1]$ and $r\ge 7$ `proved (written, independently reviewed)`, while `computer-assisted (Lipschitz float64 grid)` on $[1,7]\times[0,2\pi/5]$ yields `max_G_upper = -0.053492 < 0`; $G_{27}$ $T_1$ has $\rho_1 = 0.4$.
- **Lean witnesses (`C_5^4` KF, `I_33`, `I_108`, `I_367`) & `DOUBLE.md`:**
  - Galois conjugate $u_2 = 2.2469796037 > 1$; exact $\|w_S - \mathbf{1}\|_{T^+}^2 = 1 - |S|/\vartheta_q^d$ (`err < 7e-16` across all 4 witnesses).
  - Shrinking `rel_var(w_S)` and `min |w_S(y)-1|`: `I_33` (`0.026204`, `0.00836072`), `I_108` (`0.025288`, `0.00836072`), `I_367` (`0.012073`, `0.00206493`); balanced-cut max clique cell stays flat (`31` vs `29.9592` on `I_367`).
  - `DOUBLE.md` single-cell hypercontractive bound base: `5.914442^d` (at $\delta_7^*$) / `6.168538^d` (at elementary $\delta_7$), strictly looser than $\vartheta_7^d$. `C_5^4` KF verified at $\mathcal{C}_{4,2} = -0.032 = -4/125$.

## 3. Milestone 3 — `check_s4_and_s3.py` (`PASS`)

- **`S4` `B131` Regime III (`INTERPOLATION.md` $\mathbb{F}_7[X]$ rank) & `LOCAL_CHECKS`:**
  - Constants: $\rho = 1.8677695069$, $a = 0.2011028402$, $r_* = 0.9725801922$, `27*(3/7)^rho = 5.547125`.
  - Exact $\mathbb{F}_7$ rank: `rk(M_1) = 4 <= 2b=4`, `rk(M_1^{\otimes 2}) = 16`, `rk(M_2) = 16 <= 2b=20` (out of $49$), `rk_{F_7}(I - G_27) = 7`; `343v` toy physical graph (`|S|=6`) `HiGHS` $\vartheta = 162.565693$.
  - `LOCAL_CHECKS` holonomy: $T_\Delta^1, T_\Delta^2, T_\Delta^3$ exact $|\mathcal{B}_D| = (6, 24, 0)$; one-sided $\{0,1\}^m\setminus\{0\}$ passes $m \le 6$ and fails at $m=7$; $\ker(1^n)$ passes $n=4$ (`9` shifts) and fails $n=5$ (`25` shifts); full cube fails at $n=3$ (`13` shifts).
- **`S3` `H_8`, `P_6`, `Chunk 6`, and Non-Conic Candidates (`CLARABEL` + exact checks):**
  - Co-homomorphisms: $P_6 \le \overline{H_8}$ `[1,1,6,6,5,5]`, $\overline{H_8} \le P_6$ `[0,4,4,2,2,0,2,0]`, $H_8 \le C_7$ `[0,4,6,3,1,5,5,2]`.
  - Exact $\vartheta(H_8) = 3.301694376305$, $\vartheta(\overline{H_8}) = 3.0000000045$, $\vartheta(P_6) = 3.0000000134$, $\alpha(H_8)=3, \alpha(H_8^2)=10, \alpha(H_8 \boxtimes \overline{H_8})=9$.
  - `beta_inverse_cone` `W_d(3.30)`: `y_min_cop = 1.8736867`, `min_eig = -0.07626676`, `cut_X_lov = -0.01766721`, yet **fails** Axiom (ii) (`-0.01328127`) and Axiom (iii) (`-0.01751209`).
  - Refuted surrogates: `S_n^{(2)}` (`C_5 = 2.57230276`, `C_7 = 3.98581997`, `C_7_bar = 2.48991024`); `Parrilo theta_1` (`C_5 = 2.0`, `C_7 = 3.0`, `H_8 = 3.0`); `FitzGerald–Horn 1.50` (`C_7` min eig `-0.00152145 < 0`, fails `W32.3`).
  - Finite-$d$ `NPA-2` scaling probes toward $\Theta_{\mathrm{tr}}$ only: $d=1$ (`C_5=2.0, C_7=3.0, C_7_bar=2.0, P_6=3.0, H_8=3.0`; `H_8` `w_free` `k=2.99` feas `+0.002494` vs `k=3.05` infeas `-0.012634`); $d=2$ `C_5^2` (`4.99` feas `+4.7e-5`, `5.02` infeas `-7.54e-4`); `C_7^2` (`10.28` feas `+6.7e-5`, `10.35` infeas `-1.55e-4`); `H_8 \boxtimes C_7` (`56v`, exact $\mathbb{Z}_2 \times D_7$ Slater-reduced all-root `w_free` SDP: `k=10.0` feas `+0.000520`, `k=10.6` infeas `-0.001140`, `k=10.95` infeas `-0.002319 < \vartheta(H_8)\vartheta(C_7)`).
- **`calibration_suite.run_selftest()`:** `PASS` in all three standalone verifiers.
