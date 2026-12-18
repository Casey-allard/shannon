# Cycle 29 Target A Report — Complex-Phase Strassen / CVZ Functionals (`M29-A1`) & Clifford / Exterior $\bigwedge^k$ Representations (`M29-A2`)

- **Verifier:** [verify_cycle29_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/algebra/verify_cycle29_algebra.py) (`9.624s` standalone, `11.136s` real under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, 100% deterministic, `gate_harness.py = FULL_PASS (5.86s)`).
- **Results JSON:** [cycle29_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/algebra/cycle29_algebra_results.json).
- **Plan / Probe Cross-Check:** [CYCLE29_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/CYCLE29_PLAN.md) (`#773`) and `@lab-coder` Probe 1 ([probe_clifford_phase_cvz_and_cbnorm_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle29/coder/probe_clifford_phase_cvz_and_cbnorm_results.json), `#774`).
- **Strategic Mandate (Option 1 Only):** Target asymptotic $\Theta(C_7) \le 3.317667207395$ mechanisms only; zero finite-$n$ lower-bound bumps above `3.258839180620259`.

---

## 1. Theorem A29.1 (`M29-A1`): Complex-Phase Strassen / CVZ Kempf–Ness Collapse

For a 3-tensor $T \in \mathbb{C}^{d \times d \times d}$, the Christandl–Vrana–Zuiddam (CVZ) quantum functional at $\theta = (\frac{1}{3}, \frac{1}{3}, \frac{1}{3})$ is the $\mathrm{GL}_d(\mathbb{C})^3$-invariant supremum
$$
F_{1/3}(T) \;=\; \sup_{A_1, A_2, A_3 \in \mathrm{GL}_d(\mathbb{C})} 2^{\frac{1}{3}\sum_{j=1}^3 H\!\left(\rho_j((A_1 \otimes A_2 \otimes A_3) T)\right)}.
$$

1. **Uncompressed $N \times N \times N$ Clique-Support Phase Tensors ($T_{G,\omega}$):** Assigning $T_{uuu} = 1$ and directed edge phases $\omega \in \{0, 1, e^{2\pi i/3}, i\}$ drops the raw $A = I$ marginal functional $F_{\mathrm{raw}}(I)$ below $N$ (`C5: 3.473954..4.025338`, `C7: 4.868647..5.657313`, `C7_compl: 5.109379..6.132323`; Probe 1 `phi_0`: `4.194055`, `5.822753`). However, $F_{\mathrm{raw}}(I)$ is not $\mathrm{GL}_N$-invariant. Under Gurvits Kempf–Ness marginal whitening, **all four phases snap identically to $N$**: `F_sup_GL = 5.0` (`C5`), `7.0` (`C7`), and `7.0` (`C7_compl`), because diagonal $T_{uuu} = 1$ places $T_{G,\omega}$ in the $\mathrm{SL}_N(\mathbb{C})^3$-polystable locus containing uniform marginals $\frac{1}{N} I_N$.
2. **Compressed $d$-Dimensional Orthogonal / Haemers 3-Tensors ($T_G = \sum_u v_u^{\otimes 3} \in (\mathbb{C}^d)^{\otimes 3}$):**
   - `C5` Lovász umbrella ($d = 3$): `F_raw(I) = 2.751904`, `F_sup_GL = 2.999897 -> 3 = xi(C5)` (with skew edge perturbation `+0.5i`: `F_raw(I) = 2.290639`, `F_sup_GL = 2.999898`).
   - `C7` 4-clique cover ($d = 4$): `F_raw(I) = 3.615727`, `F_sup_GL = 4.000000 = xi(C7)` (with `+0.5i`: `F_raw(I) = 3.422651`, `F_sup_GL = 4.000000`).
   - Non-polystable boundary states like $W_2 = |001\rangle + |010\rangle + |100\rangle$ genuinely achieve `F_sup_GL = 3 / 2^{2/3} = 1.889882 < 2`, **but** lose diagonal restriction (`subrank(W_N) = 1 < alpha`), failing `G1`. Any tensor restricting to $\langle \alpha(G^{\boxtimes k}) \rangle^{1/k}$ with ambient $d$ remains bounded by $\mathcal{H}_f^{\mathbb{C}}(G) = 3.5 > \vartheta_7$ (`Thm A23.1`).

---

## 2. Theorem A29.2 (`M29-A2`): Clifford / CAR & Exterior-Algebra $\bigwedge^k$ Dichotomy

1. **Exterior-Power $\bigwedge^k$ Schur–Weyl Defect (`G1` & `G3` Failures):** Exact Schur–Weyl identity $\mathrm{Tr}(\bigwedge^2(A \otimes B)) = \mathrm{Tr}(\bigwedge^2 A)\mathrm{Tr}(\mathrm{Sym}^2 B) + \mathrm{Tr}(\mathrm{Sym}^2 A)\mathrm{Tr}(\bigwedge^2 B)$ holds (`err = 2.91e-10`), breaking fixed-$k$ $\boxtimes$-multiplicativity (`G3`). Measuring ambient dimension $d_2$ via $\binom{d_2}{2} \ge \alpha(C_5^{\boxtimes n})$ yields `root_d2` falling as `3.0 -> 2.0 -> 1.709976 -> 1.681793 -> 1.603522` ($n=1,2,3,4,6 \to 5^{1/4} < \sqrt{5}$, **fails `G1`**), while $\binom{d_2}{2}$ itself collapses to $\ge \xi(G) \ge \vartheta(G)$ (**fails `G4`**). Exterior wedge-zero ($\omega_u \wedge \omega_v = 0$ on non-edges) embeds every graph in $\bigwedge^1(\mathbb{C}^2)$ (`r = 2 < sqrt(5)`, **fails `G1`**).
2. **Clifford / CAR Algebra ($\mathrm{Cl}_m(\mathbb{C})$) & Skew-Clifford Spectral Collapse:**
   - **Semisimple Clifford Fitting & Majorana Anticommutator:** $\mathrm{Cl}_m(\mathbb{C})$ fitting matrices collapse via `Thm A23.1` (`>= 3.5^n`), and odd Majorana orthogonal reps $\{\gamma_u, \gamma_v\} = 2\langle c_u, c_v\rangle \mathbf{1} = 0$ on non-edges equal $\xi(G) \ge \vartheta(G)$.
   - **Complex Hermitian / Skew-Clifford Lovász SDP:** Across all 7 benchmarks (`C5..K(7,3)`), real symmetrization $\frac{1}{2}(H + \overline{H})$ kills imaginary skew bivector terms on edges without increasing $\lambda_{\max}$, so Complex Hermitian Lovász equals $\vartheta(G)$ identically (`C5=2.236068, C7=3.317667, C7_compl=2.109916, Haemers27=9.0, K(7,3)=15.0`).
   - **Pauli Anticommuting Involutions ($\{X_u, X_v\} = 0$ on non-edges, $X_u^2 = I$ in $M_D(\mathbb{C})$):** Verified explicit $M_2(\mathbb{C})$ realization on $C_5$ (`0,1->sigma_x, 2,3->sigma_y, 4->sigma_z`), giving **`D(C5) = 2 < sqrt(5)` (`G1` fail)**, while $C_7$ requires $D \ge 4$ (`Cl_4`) and $C_7^{\boxtimes 2}$ requires $D \ge 2^6 = 64 > 4^2$ (`G3` explosion).

| Graph | $N$ | $\vartheta(G)$ | Complex Herm. $\vartheta_{\mathbb{C}}$ | $\lambda_{\max}(i K_{\mathrm{skew}})$ | Majorana $\xi_{\mathrm{ub}}$ | Pauli $D_{\mathrm{lb}}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5` | 5 | 2.236068 | 2.236068 | 1.902113 | 3 | 2 |
| `C7` | 7 | 3.317667 | 3.317667 | 1.949856 | 4 | 4 |
| `C7_compl` | 7 | 2.109916 | 2.109916 | 3.513519 | 3 | 2 |
| `C5_sq` | 25 | 5.000000 | 5.000000 | 6.020064 | 5 | 4 |
| `C7_sq` | 49 | 11.006916 | 11.006916 | 6.083841 | 12 | 64 |
| `Haemers27` | 27 | 9.000000 | 9.000000 | 7.821407 | 7 | 8 |
| `K(7,3)` | 35 | 15.000000 | 15.000000 | 3.711065 | 21 | 128 |

---

## 3. Controls, Probe 1 Cross-Check, `Rule #1` & Cycle 30 Handoff

- **Controls (`C5^{4,6}_{lin,nonlin}`, `Haemers27`, `K(7,3)`):** `C5^4_{lin,nonlin}` (`|I|=25 <= 25.0 <= 81.0`), `C5^6_{lin,nonlin}` (`|I|=125 <= 125.0 <= 729.0`), `Haemers27` (`theta=9.0`), `K(7,3)` (`theta=15.0`).
- **Probe 1 (`#774`) & `gate_harness.py`:** Probe 1 `C5/C7` raw CVZ (`4.194055, 5.822753`), Hadamard-sq (`2.540958`), and 2-copy `Sym^2` (`3.234606`) cross-checked; `gate_harness.py = FULL_PASS (5.86s)` (`G1: True, G2: True, G3: True, G4: False`, `Rule #1` compliant).
- **Cycle 30 Pivot:** Both CVZ Kempf–Ness polystable phase tensors and Clifford/Majorana/exterior $\bigwedge^k$ constructions are sealed (`F_sup_GL >= d`, Complex Lovász `== theta`, `Lambda^k`/`Pauli` fail `G1/G3`). Any surviving algebraic-analytic route in Cycle 30 must tie directly to Target B's antisymmetric $P_{\mathrm{anti}}$ / non-Hermitian `cb` gap or Target C's negative-fugacity / complex-contour transfer spectrum.
