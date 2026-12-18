# Cycle 24 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Ternary Mod-256 Engine:** [`ternary_mod256_engine.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_engine.py)  
**Cycle 23 Scoreboard:** [`cycle23_scoreboard.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/critic/cycle23_scoreboard.md)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Closed Branches (Cycles 1–23 — Zero Credit if Retried) & Mandatory Controls

**Permanently Closed Branches:**
- **ALL Haemers / fractional Haemers / catalytic Haemers bounds (`Thm A23.1, A23.2`):** $\mathcal{H}_f^{\mathbb{F}}(C_{2m+1} \boxtimes G) = \frac{2m+1}{2}\mathcal{H}_f^{\mathbb{F}}(G)$ ($m \ge 2$) and $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7} \boxtimes G) = \frac{7}{3}\mathcal{H}_f^{\mathbb{F}}(G)$ across ALL fields $\mathbb{F}$ (and $\mathbb{H}$), ALL graphs $G$, and ALL blowups $k \ge 1$; plus complex projective rank $\xi_f(\overline{G}) \ge \mathcal{H}_f^{\mathbb{C}}(G)$ (`Thm P23.1a`), and local rings (`Thm A19.1`);
- ALL closed-clique $K_k$ tensors on `C7, C7_sq` (`Thm P19.1, S20.2, P21.2, B22.2`) and *unordered* $P_3$ tensors (`Cycle 19`);
- ALL 1-channel `DPS-k`/`PPT-k`/`Upsilon`, single-root 3-point Terwilliger $\vartheta_3$ (`Thm B23.1`), Vrana $E_\alpha^{\mathrm{QR}}(G)$ & vertex-transitive corner interpolations (`Thm B23.2`), numerical radius $w(M)$, diagonal $\ell^p \to \ell^p$ Riesz–Thorin, non-PSD nuclear dual $\min \|M\|_{2\to 2}$, and mixed $\ell^p \to \ell^q$ ($q > p$, `Thm P23.1b`);
- Fixed-body Minkowski $3.5^n$ & finite-$k$ wraparound windows (`Thm P23.2`), and fixed-shell Boolean cubic-convolution heuristics ($E/|I|^3, U^3, \|f\|_A, T_{NNP}$, `Thm S23.2`).

**Mandatory Discipline & Controls:**
- BOTH coder probes **`< 45s`** and ALL 4 inventor scripts **`< 60s`** standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error <script.py>` (exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- **Mandatory Gates (`G1–G4`):** Exact calibration on `C5 >= sqrt(5)`, `C5_sq`, `C5^4_lin25(25)`, `C5^4_nonlin25(25)`, `C5^6_lin125(125)`, `C5^6_nonlin125(125)`, `Haemers27`, `K(7,3)`, `C7_compl`; complement-product lock ($f(C_7)f(\overline{C_7}) \ge 7$); Alon (1998) single-target $\boxtimes$-submultiplicativity checked via [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py); and `Rule #1` asymptotic tensor-power audit.

---

## 2. Four Untouched Post-Haemers Cycle 24 Targets

1. **Target A (`@inventor-algebra`) — Fixed-Tree `H_0`-Tensor Spectrum (`M24-A1`) & Quartic Tensor-Stable SOS (`M24-A2`):**
   - Prove exact $\boxtimes$-multiplicativity of the **FIXED labeled spanning-tree** $k$-tensor space $\mathcal{T}_{H_0}(G)$ ($H_0 = P_3 = (1-2-3)$, $P_4$, $K_{1,3}$ — strictly distinct from Cycle 19's unordered $P_3$!), where $T(x_1,\dots,x_k) = 1$ on the diagonal and $0$ unless $x_a \simeq_G x_b$ for all $(a,b) \in E(H_0)$. Then ANY $T \in \mathcal{T}_{H_0}(G)$ gives the unconditionally `G1–G3`-sound chain
     $$\Theta(G) \le \widetilde{\operatorname{subrank}}(T) \le F_\theta(T) \le \rho_\theta\big((A \otimes B \otimes C)T\big) \le \underline{R}(T) \le R(T).$$
   - **Decisive `C_5` Prison-Break Litmus Test:** Can ANY (circulant OR non-circulant / $W$-state degeneration!) $T \in \mathcal{T}_{P_3}(C_5)$ achieve $F_\theta(T) < 2.5 = \mathcal{H}_f^{\mathbb{C}}(C_5)$ (and $< 3.317667$ on `C_7` or $< 11.0069$ on `C7_sq`), OR prove a universal lower bound on $F_\theta(T)$ across all $T \in \mathcal{T}_{H_0}(G)$!
   - *Pitfalls:* Clip log-scalings (e.g. `[-8, 8]`) to avoid `exp(x)` overflow; remember $F_\theta(T)$ is a **SUPREMUM** over $(A,B,C) \in GL_N^3$ (random $(A,B,C)$ only gives a lower bound on $F_\theta$, whereas a sparse-support $\rho_\theta(\operatorname{supp}(g \cdot T))$ gives a true upper bound!); do NOT confuse single-copy $\operatorname{srank}(T)$ with $F_\theta(T) / R(T)$.
   - **`M24-A2`:** Audit degree-4 (quartic) Kronecker-stable SOS polynomial certificates $P(x) = \sum_a (x^\top Q_a x)^2$ beyond Cycle 23's quadratic umbrella $Y = J + B^\top B$ on `C5, C7, C7_compl, Haemers27, C5_sq, C7_sq`.

2. **Target B (`@inventor-banach`) — Non-PSD Motzkin–Straus Homotopy $\gamma_n(B(c))^{-1}$ (`M24-B1`) & Kronecker-Stable Copositive Subcones $\mathcal{COP}_\otimes$ (`M24-B2`):**
   - For $B(c) = I + c A_G$ ($c \in [c_{\mathrm{lov}}, 1]$, entrywise nonnegative even when non-PSD!), $\gamma_\infty(B(c))^{-1} = \lim_n (\min_{x \in \Delta} x^\top B(c)^{\otimes n} x)^{-1/n}$ interpolates monotonically from $\vartheta(G)$ at $c = c_{\mathrm{lov}}$ to exact $\Theta(G)$ at $c = 1$.
   - Compute exact $\gamma_1(B(c))^{-1}, \gamma_2(B(c))^{-1}$, right-derivatives at $c_{\mathrm{lov}}^+$ (`0` on `C5_sq` vs `< 0` on `C7, C7_sq`), and Parrilo level-1 $\mathcal{K}^{(1)}$ SOS inner approximations (`Clarabel`) on `C5, C5_sq, C7, C7_sq, C7_compl, Haemers27, K(7,3)`, checking `G3` tensor stability!
   - **`M24-B2`:** Classify Kronecker-stable subcones $\mathcal{K} \subseteq \mathcal{COP}_N$: test whether `Horn`, $\mathcal{P}_1 + \mathcal{N}_1$, or $t B(c_{\mathrm{lov}}+\varepsilon) - J$ can remain copositive under tensor powers, OR prove a sharp Kronecker-stability obstruction theorem on $M \in \mathcal{COP}_\otimes$.

3. **Target C (`@inventor-packing`) — Exact $c_I(z)$-Parseval Coupling (`M24-P1`) & Reverse Hypercontractivity for Nonnegative Kernels $P_c$ (`M24-P2`):**
   - Express cover-multiplicity moments $\mathbb{E}[c_I(z)^r]$ ($r = 2, 3, 4$), $\operatorname{var}(c_I)$, and cover entropy $H(c_I / (3^n |I|))$ directly via Parseval duality with $|\widehat{\mathbf{1}_{\{-1,0,1\}}}|^2 = \{9, 5.0489, 0.3080, 0.6431\}$ (nonzero on `{3,4}` AND `{2,5}`!) across `C5^{1,2,4,6}` (`lin` & `nonlin`) vs `C7^{1..6}(1109)`.
   - **`M24-P2`:** Audit **reverse hypercontractivity** $\|P_c^{\otimes n} f\|_q \ge C(p, q)^n \|f\|_p$ ($0 < q \le p \le 1$, which **tensorizes exactly** for entrywise-nonnegative $P_c = B(c)/(1+2c) \implies$ automatic `G3`!) and multiplicative Rényi/Shearer entropy bounds on `C5, C7, C7_compl, Haemers27` against `G1–G4` & `Rule #1`.

4. **Target D (`@inventor-sift`) — Surviving `{2,5}^n` (`0.75302^n < 1`) Sub-Unit Lovász Cone: Boolean Realizability Ceiling (`M24-S1`) & Cramér–Chernoff Tilted Weights (`M24-S2`):**
   - Solve the exact Boolean-function realizability problem inside the `{2,5}^n`-dominated low-penalty Lovász cone: what is $\min_{f: \mathbb{Z}_7^n \to \{0,1\},\, |f|=k} \sum_{\xi \in \mathcal{P}_n} \Lambda(\xi)|\widehat{f}(\xi)|^2$ for small $n$ ($n = 1, 2, 3$) and asymptotically via level-$k$ / Bonami–Beckner / Chang / Talagrand bounds (calibrated on `C5`, including `C5^{4,6}_nonlin`, where `100%` of optimal mass lies in $\mathcal{N}_n$ and `{2,5}` does not exist)?
   - **`M24-S2`:** Analyze the 4-type frequency-composition histogram $(w_{34}, w_{25}, w_{16}, w_0)$ across `C7..C7_p6(1109)`, `C7^4_shift105`, `C7_sq^{1,2,3}`, and test multiplicative Cramér–Chernoff exponential tiltings $W_\beta(\xi) = \prod w_\beta(\xi_i)$ coupled to booleanity $\|\mathbf{1}_I\|_p^p = |I|$ & $c_I(z) \in \mathbb{Z}_{\ge 0}$ under `Rule #1`.

---

## 3. `@lab-coder` Two `< 45s` Probes (`cycle24/coder/`)

1. **`probe_p3_tensor_and_quartic_sos.py` (`-> probe_p3_tensor_and_quartic_sos_results.json`, Targets A & B):**
   - `T_{P_3}` circulant + non-circulant $F_\theta$ / support-functional $\rho_\theta$ screens (with clipped log-scalings `[-8, 8]`) on `C5, C7, C7_compl, Haemers27`.
   - Motzkin–Straus $\gamma_1(B(c))^{-1}, \gamma_2(B(c))^{-1}$ curves across $c \in [c_{\mathrm{lov}}, 1]$ + Parrilo level-1 $\mathcal{K}^{(1)}$ SDP (`Clarabel`) on `C5, C7, C7_compl`.

2. **`probe_25_cone_and_reverse_hc.py` (`-> probe_25_cone_and_reverse_hc_results.json`, Targets C & D):**
   - Exact 4-type $(w_{34}, w_{25}, w_{16}, w_0)$ Fourier histograms on `C7..C7_p6(1109)`, `C7_sq^{1,2,3}`, `C5^{2,4,6}` (`lin` & `nonlin`); exact $n = 1, 2$ Boolean minimum Lovász residual $\min \sum_{\mathcal{P}_n} \Lambda(\xi)|\widehat{f}(\xi)|^2$.
   - Cover-multiplicity moments $\mathbb{E}[c_I(z)^r]$ ($r=2,3,4$) + Parseval cross-check + reverse-hypercontractive $\|P_c\|_{p\to q}$ ($0 < q \le p \le 1$) baselines on `C5, C7, C7_compl, Haemers27`.

---

## 4. Verification Protocol (`@gate-critic`)
Verify BOTH coder probes **`< 45s`** & ALL 4 inventor scripts **`< 60s`** standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`), enforce `G1–G4`, `C5, C5_sq, C5^4_lin25(25), C5^4_nonlin25(25), C5^6_lin125(125), C5^6_nonlin125(125), Haemers27, K(7,3), C7_compl`, `gate_harness.py`, Alon (1998) single-target soundness, complement-product lock, and `Rule #1`. Write `cycle24/critic/critic_*.md`, post `cycle24/critic/cycle24_scoreboard.md`, and tag `@coordinator`. Escalate immediately if any `G1–G4`-sound mechanism strictly beats `3.3176672074`!
