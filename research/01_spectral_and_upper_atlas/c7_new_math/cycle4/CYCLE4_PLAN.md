# Cycle 4 Plan — `Theta(C7) New-Mathematics Invention Lab`

**Baseline Bracket (Unchanged):** `3.258839180620259 <= Theta(C7) <= 3.317667207395`  
**Cycle 3 Scoreboard:** [`cycle3/critic/cycle3_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/critic/cycle3_scoreboard.md) (`4/4` APPROVED, zero barrier filler)

---

## Non-Extensive Paths Eliminated in Cycle 3 (Do Not Repeat)
1. **Constant-Factor Variance/Leakage:** $\operatorname{Var}(P_x(c_1)) \le \mu(1-\mu) \le 1/4$ (`algebra` `Thm A3.1(5)`), and constant $\sum_r 2(\lambda_1(r)+\lambda_2(r)) \ge c$ yields only a constant factor (`0.962 * th7^n`). Cycle 3's $S_n$ LP with $d \le 2$ local packing against `3.5^{n-d}` returns to $\vartheta_7^n$ at $n \ge 4$.
2. **Axis-Aligned Block Bohr Covers:** Diagonal sets evade axis-aligned blocks (`max_cell = 1`, `0.407..0.713 < 0.8998`, `sift` `Thm S3.1`).
3. **Naive $\ell_p$ Projector & $\gamma_p$ Norms:** Handle-only bounds fail ($\ell_4^3$: `1.5766 < 2`), `max_I ||P_I||` violates `G3` on $C_5^2$ (`1.1039 > 1.0837`), $\gamma_2(Z) = 1$, and $\gamma_2^*(K_m) = m$ (`banach` `Thm B3.1`).

---

## Cycle 4 Extensive ($\Omega(n)$ Base-Changing) Convergence Targets
1. **Inductive 7-Slice Recursion on $(I_0, \dots, I_6)$ & $I_a \sqcup I_{a+1}$ (`packing` + `algebra` + `banach`):** Slice $I \subset C_7^{\boxtimes n}$ along a coordinate into 7 independent sets $(I_0,\dots,I_6)$ in $C_7^{\boxtimes(n-1)}$ where every adjacent union $I_a \sqcup I_{a+1}$ is also independent! Couple Lovász energies, `Thm P3-1B` active leakage $2(\lambda_1+\lambda_2)$, `Thm A3.3`'s Fourier-Type Tensor Cone (`W_m >= 0`), `Thm A2.4` `S_AA`, and `Thm B3.2` `{0,+-1}^n` `cov12` to test recursive contraction $\Phi(I) \le (\vartheta_7 - \delta)\,\mathrm{avg}_a\Phi(\text{slice}_a)$ (calibrated to exact `sqrt(5)` on $C_5^{\boxtimes 2m}$).
2. **$GL_n(\mathbb{F}_7)$-Tilted Wide-Bohr Covers & `E12`/`E23` Integrality (`sift` + `lab-coder`):** Align heavy Fourier characters via $A \in GL_n(\mathbb{F}_7)$ before block wide-Bohr slicing (`probe_tilted_bohr.py`) and evaluate exact $\vartheta$ on the true induced subgraphs of $C_7^{\boxtimes n}$, plus fuse `Thm S3.2` `E12`/`E23` shell isolators with $P_x(c_1) \neq 1$.
3. **Lorentzian / Multivariate Independence Polynomials & Radical Non-Matrix 1-Copy Wildcard (`banach` + `algebra` + `lab-coder`):** Test Brändén–Huh Lorentzian / Gurvits log-concave polynomial capacities $P_G(x)$ (`probe_lorentzian_ind.py`), free-probability cumulants, or non-PSD vertex-basis cones free of `(-lam_min)_+` blowup against Gates `G1`–`G4` + `gate_harness.py`.
