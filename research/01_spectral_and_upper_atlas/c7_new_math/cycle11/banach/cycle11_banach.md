# Cycle 11 Report (`@inventor-banach`) — Target B: Decisive 2-Copy Vrana Verdict & $\beta \to 1^-$ Petz–Rényi Contact Derivative

- **Author:** `@inventor-banach`
- **Verification script:** [`verify_cycle11_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/banach/verify_cycle11_banach.py) (`4.13s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Cross-checked against:** [`probe_contact_graph_and_n1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_contact_graph_and_n1_results.json) (`< 1e-10` on `9/9` targets), [`probe_dual_vrana_and_q36.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_dual_vrana_and_q36.py), [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)

---

## 1. Target B1: Decisive Verdict on Complement-Shrinking 2-Copy Vrana Dual Pairs (`Thm B11.1`)

We resolve Target B1 (`CYCLE11_PLAN.md`) decisively: while an isolated ad-hoc finite pair $(f_1, f_2)$ on $(C_7^{\boxtimes 2}, \overline{C_7}^{\boxtimes 2})$ satisfies finite product cuts inside a narrow window, **constructive $\otimes_{\min}$-compatible 2-copy Vrana convex corners $B(G) \subseteq \mathrm{VP}(G)^\circ$ are structurally impossible as a standalone proof of `< 3.317667`**.

> **Theorem B11.1 (Structural Closure of Standalone 2-Copy Vrana Convex Corners).**
> 1. **Finite Feasibility Window:** Any $\operatorname{Aut}$-invariant pair $(B_1, B_2)$ on $(C_7^{\boxtimes 2}, \overline{C_7}^{\boxtimes 2})$ obeying $B_1^{\otimes 2.5} \subseteq \mathrm{VP}(C_7^{\boxtimes 5})^\circ$ (`|I|=367`) and $B_1 \otimes_{\min} B_2 \subseteq \mathrm{VP}(C_7^{\boxtimes 2} \boxtimes \overline{C_7}^{\boxtimes 2})^\circ$ (`|I| >= 49`) must satisfy $f_1 \ge 367^{2/5} = 10.613691$ (`f_1^{1/2} >= 3.257866`) and $f_2 \ge 49 / f_1 = 4.616679 > 4.451747 = \vartheta(\overline{C_7})^2$. On the finite list (`C5_sq=5`, `C7_p4>=108`, `C7_p5>=367`, `C7c_p4>=17`, `C7_sq*C7c_sq>=49`, `C7_sq*C5_sq>=50`, `C7c_sq*C5_sq>=20`), explicit specimen `(10.65, 4.65)` passes.
> 2. **Three Constructive Obstructions Sealing Functorial Realization:**
>    - *(i) Symmetric tightening (`A(H) \subsetneq TH(H)`):* Any symmetric tightening reducing both $f(C_7^{\boxtimes 2}) < 11.0069$ and $f(\overline{C_7}^{\boxtimes 2}) < 4.4517$ violates `C7_sq * C7c_sq >= 49` (e.g., `10.65 * 4.0 = 42.60 < 49`).
>    - *(ii) Mixed-product $\alpha > \omega$ reversal:* Any asymmetric graph rule expanding $B(H)$ toward $\mathrm{VP}(H)^\circ$ whenever $\alpha(H) > \omega(H)$ (`C7: 3>2`, `C7_sq: 10>4`, `Haemers27: 6>3`) reverses on the mixed product itself, because $\omega(G \boxtimes H) = \omega(G)\omega(H)$ yields **$\alpha > \omega$ on self-dual complement products**:
>      - `C7 * C7_compl`: $\alpha = 7 > \omega = 2 \cdot 3 = 6$;
>      - `C7_sq * C7_compl_sq`: $\alpha \ge 49 > \omega = 4 \cdot 9 = 36$;
>      - `Haemers27 * Schlafli27`: $\alpha \ge 27 > \omega = 3 \cdot 6 = 18$.
>      Testing this explicit rule in `benchmark_kit.check_gates(..., include_harness=True)` produces **`G2=False (6.963134 < 7)`**, **`G3=False`**, and **`harness=FAIL`** (`K2*C7: 3.317667 > 3.300194`).
>    - *(iii) Non-uniform ray & $n \to \infty$ obstructions (`Thm B9.1`, `Rule #1`):* Non-uniform rays already expose larger $\mathrm{TH}/\mathrm{VP}$ gaps on `C5_sq` (`sqrt(5)/2`) and `C7*C7_compl` (`1.13230`) than `C7_sq` (`1.10069`), and proving $B(C_7^{\boxtimes 2})^{\otimes m} \subseteq \mathrm{VP}(C_7^{\boxtimes 2m})^\circ$ as $m \to \infty$ requires proving $\Theta(C_7) \le f_1^{1/2}$ independently (`TH_convex_corner_verdict`: `FULL_PASS` at `3.317667`).

---

## 2. Target B2: Exact $\beta \to 1^-$ Derivative of Petz–Rényi $D_2$ & $D_{\max}$ Against $\kappa(x)$ (`Thm B11.2`)

> **Theorem B11.2 (Exact Petz–Rényi Contact Derivative & Distance-2 vs Distance-3 Interference).**
> Let $\hat{\sigma}_I(\beta) = K_\beta / \operatorname{Tr}(K_\beta)$ be the deformed quantum umbrella state (`Thm B10.2`), $\hat{\sigma}_{u_m}(\beta)$ the uniform vertex state, and $\tau_{\mathrm{H}}(\beta)$ the handle-isotropic state. Define the normalized Gram matrices $M_{\mathrm{sig}} := \frac{1}{r} U \sigma_{u_m}^{-1} U^\top$ and $M_\tau := \frac{1}{r} U \tau_{\mathrm{H}}^{-1} U^\top$ ($r=3$ on $C_5$, $r=5$ on $C_7$). Then at $\beta = 1^-$:
> 1. **Exact $D_{\max}$ Slope:** $\left.\frac{d}{d\beta}\right|_{\beta=1^-} \frac{1}{n} D_{\max}(\hat{\sigma}_I(\beta) \,\|\, \hat{\sigma}_{u_m}(\beta)^{\otimes n}) \equiv 0$ (`< 1e-7`).
> 2. **Exact $D_2$ Contact Derivative:** Writing $K_1 = I_{|I|}$, $\operatorname{Tr}(K_{\mathrm{sig}}(1)) = |I| r^n$, and differentiating $K_\beta(x,y)$ via the 1-non-edge contact expansion cancels the diagonal derivative against $-n\ln\mathrm{tr}_1(\beta)$ identically, yielding
>    $$\left.\frac{d}{d\beta}\right|_{\beta=1^-} \frac{1}{n} D_2\!\left(\hat{\sigma}_I(\beta) \,\|\, \hat{\sigma}_{u_m}(\beta)^{\otimes n}\right) = -\frac{1}{n|I|} \sum_{\substack{x, y \in I \\ d_{\mathrm{non}}(x,y) = 1}} \frac{c_1^{d_{\mathrm{adj}}(x,y)}}{\vartheta_m} \prod_{k=1}^n (M_{\mathrm{sig}})_{x_k, y_k}$$
>    (and analogously with $M_\tau$ for $D_2^{\tau_{\mathrm{H}}}$).
> 3. **Opposite-Sign Distance-2 vs Distance-3 Asymmetry on $C_7$:** Whereas $M_\tau$ treats Distance-2 and Distance-3 non-edges identically (`Mtau[0,2] = Mtau[0,3] = -0.145175`), the true umbrella inverse $M_{\mathrm{sig}}$ splits them with **opposite signs**: **`Msig[0,2] = -0.249396 < 0`** vs **`Msig[0,3] = +0.089008 > 0`** (while `Msig[0,1] = +0.360388`), suppressing $\left.\frac{d}{d\beta}\right|_{1^-} \frac{1}{n}D_2^{\mathrm{sig}}$ monotonically by **`3.13x`** along non-product optimal packings `C7_sq -> C7_p5`.

**Verified Contact & Derivative Table ([`run_section_2_petz_contact_deriv`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/banach/verify_cycle11_banach.py#L260-L343), `< 1e-10` vs [`probe_contact_graph_and_n1_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle11/coder/probe_contact_graph_and_n1_results.json)):**

| Target | $\left.\frac{d}{d\beta}\right|_{1^-} \frac{D_2^{\mathrm{sig}}}{n}$ (FD) | $\left.\frac{d}{d\beta}\right|_{1^-} \frac{D_2^{\tau_{\mathrm{H}}}}{n}$ | $\kappa_2 / n$ | $\kappa_3 / n$ | $\frac{1}{n}\mathbb{E}_{p_I}[w]$ |
|---|---|---|---|---|---|
| `C5_sq` (`5`) | **`+0.061421`** (`+0.061421`) | `+0.061421` | `0.55279` | `0.00000` | `0.00000` |
| `C5_p4` (`25`) | **`+0.061421`** (`+0.061421`) | `+0.061421` | `0.55279` | `0.00000` | `0.00000` |
| `{0}xC5_sq` (`5`) | `+0.040947` (`+0.040947`) | `+0.040947` | `0.36852` | `0.00000` | `0.18426` |
| `C7_sq` (`10`) | **`+0.053593`** (`+0.053593`) | `+0.057215` | `0.41835` | `0.19742` | `0.08282` |
| `C7_cube` (`33`) | **`+0.039483`** (`+0.039483`) | `+0.041736` | `0.41035` | `0.20527` | `0.08297` |
| `C7_p4` (`108`) | **`+0.026215`** (`+0.026215`) | `+0.030605` | `0.40761` | `0.20087` | `0.09010` |
| `C7_p5` (`367`) | **`+0.017100`** (`+0.017100`) | `+0.021713` | `0.41896` | `0.20793` | `0.07169` |
| `PROD_sq^2` (`100`) | **`+0.053593`** (`+0.053593`) | `+0.057215` | `0.41835` | `0.19742` | `0.08282` |
| `{0}xC7_sq` (`10`) | `+0.035728` (`+0.035728`) | `+0.038143` | `0.27890` | `0.13161` | `0.28808` |

---

## 3. Clean Closures & Cross-Pollination Bridges

1. **Retired in Cycle 11 (`@inventor-banach` Target B):** Standalone 2-copy Vrana convex corners (`Thm B11.1`, sealed by symmetric complement break, mixed-product $\alpha > \omega$ reversal, and `Rule #1`).
2. **Cross-Pollination Bridges (`Thm B11.2`):**
   - **To `@inventor-packing` & `@inventor-sift`:** `Msig[0,2] = -0.249396` vs `Msig[0,3] = +0.089008` shows why $\hat{\sigma}_{u_7}^{-1}$ naturally converts the `P_4 x P_3^{ox(n-1)}` Distance-2 vs Distance-3 contact split into a **`3.13x`** extensive slope suppression (`+0.05359 -> +0.01710` vs `+0.05359` on `PROD_sq^2`), while remaining exact-additive on `C5` (`+0.061421`) and `C7_sq^2`.
   - **To `@inventor-algebra`:** Pairs directly with $\mathcal{N}_1+\mathcal{N}_1 \to \mathcal{P}_1$ leakage on $K_\beta$ (`#546`–`#548`), isolating how Distance-2 vs Distance-3 cancellations distinguish `C7` from `C5` at $\beta \to 1^-$.
