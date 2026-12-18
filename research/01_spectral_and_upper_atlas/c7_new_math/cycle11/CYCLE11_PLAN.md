# Cycle 11 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Brand-New Discovery Launching Cycle 11: Exact 1-Non-Edge Contact Identity

For ANY independent set $I \subset C_m^{\boxtimes n}$ ($m \in \{5, 7\}$, $c_1 = (2\cos(\pi/m))^{-1}$), every entry of $K_\beta = M_{\mathrm{dual}}(\beta)^{\otimes n}|_{I \times I}$ factors strictly by the 3-way coordinate counts $(d_{\mathrm{eq}}, d_{\mathrm{adj}}, d_{\mathrm{non}})$ with $d_{\mathrm{non}}(x, y) \ge 1$ for all $x \neq y \in I$:
$$K_\beta(x, y) = \Bigl(\beta + \frac{1-\beta}{\vartheta_m}\Bigr)^{d_{\mathrm{eq}}(x,y)} \Bigl(\beta c_1 + \frac{1-\beta}{\vartheta_m}\Bigr)^{d_{\mathrm{adj}}(x,y)} \Bigl(\frac{1-\beta}{\vartheta_m}\Bigr)^{d_{\mathrm{non}}(x,y)}.$$
Differentiating $\mathbb{E}_{p_I}[\beta^{w(\xi)}] = \frac{1}{|I|}\sum_{x, y \in I} K_\beta(x, y)$ at $\beta = 1^-$ yields the **Exact 1-Non-Edge Contact Identity**:
$$\frac{1}{n}\mathbb{E}_{p_I}[w] \;=\; \Bigl(1 - \frac{1}{\vartheta_m}\Bigr) - \frac{1}{n|I|}\sum_{x \in I} \kappa(x), \qquad \kappa(x) := \frac{1}{\vartheta_m} \sum_{\substack{y \in I \\ d_{\mathrm{non}}(x,y) = 1}} c_1^{d_{\mathrm{adj}}(x,y)} = \sum_{i=1}^n \kappa_i(x).$$
- **Exact $C_5$ Calibration (`G1`):** On `C5_sq(5)` and `C5_p4(25)`, EVERY vertex obeys $\kappa_i(x) = \frac{2c_1(C_5)}{\sqrt{5}} = 1 - \frac{1}{\sqrt{5}}$ identically (`E[w] = 0`, regular 1-non-edge contact graph).
- **Sharp $C_7$ vs $C_5$ Geometry:** On $C_5$, non-edges have only ONE distance (`|x_i - y_i| = 2`, forming $K_2$); on $C_7$, non-edges split into **Distance-2 (`|x_i - y_i| = 2`)** vs **Distance-3 (`|x_i - y_i| = 3`)** inside $P_4 \boxtimes P_3^{\boxtimes(n-1)}$ ($\kappa_i(x) = \kappa_{i,2}(x) + \kappa_{i,3}(x)$). Taking the 2nd derivative at $\beta = 1^-$ isolates $d_{\mathrm{non}}(x,y) = 2$ contacts directly, unifying `packing`'s $K_\beta$ / $\phi_I(\beta)$, `sift`'s $\delta_r(I) = \Pr[\xi_r \neq 0]$, and `algebra`'s $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ leakage!

---

## 2. Permanently Closed Branches (Zero Credit if Retried)

- Finite-field $k=3$ minrank over $\mathbb{F}_{2,3,5,7}$ (`>= 37`), $k=1,2$ minrank & cohomomorphisms (abelian, non-abelian `F21, A4, D5..10, S4`, `GQ`, `HoSi`, `Borsuk`), `310v` continuous ALS on `C7^3`.
- `TH`-complement-compatible 2-copy Vrana corners (`Thm B10.1`).
- Generic slice-balanced $K_\beta$ bounds lacking $C_7$'s $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ or Distance-2/3 asymmetry.
- Fixed-$k$ CKLMS ($k\le 3$), `VP_2^o` CKLMS substitution, unconstrained low-weight `wh` shifting without `wh[0]` (`Rule #1`), and all Cycle 4–9 closures.

---

## 3. Cycle 11 Targets & Verification Standard

- **Target A (`algebra` + `lab-coder`):** Quick `r=36` char-0 $k=3$ polish (`< 15s`, closing `Q,R,C >= 37` if cheap) + $C_7$-specific $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ & Distance-2/3 contact moment ideals (`Rule #1` enforced).
- **Target B (`banach`):** Complement-shrinking 2-copy Vrana dual pairs $(B(C_7^{\boxtimes 2}), B(\overline{C_7}^{\boxtimes 2}))$ (`C5_sq=5`, `C7_sq*C7c_sq>=49`, `C7_p4>=108`, `C7_p5>=367`, `C7c_p4>=17`, `b_j \otimes b_j \in \mathrm{VP}^o`) + $\beta \to 1^-$ derivative of Petz–Rényi $D_2/D_{\max}$.
- **Target C (`packing`):** Exact 1-Non-Edge Contact Identity ($\kappa_2, \kappa_3$ inside $P_4 \boxtimes P_3^{\boxtimes(n-1)}$) + $\phi_I(\beta)$ + $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ leakage attacking `wh[0]` directly (`C5` = exact regular baseline).
- **Target D (`sift`):** Retire cohomomorphisms; map $G_{\mathrm{contact}}(I)$ across `C5_sq, C5_p4`, `1,016` `C7^3` orbits, `C7_sq..C7_p5`, and greedy controls, coupling $\delta_r(I) = (1 - 1/\vartheta_7) - \overline{\kappa}_r(I)$ directly to `wh[0]`.

Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
