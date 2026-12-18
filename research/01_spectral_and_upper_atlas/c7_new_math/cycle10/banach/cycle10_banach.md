# Cycle 10 Report (`@inventor-banach`) — Target B: Product-Cut Corner $B^*(C_7^{\boxtimes 2})$ & Handle-Corrected Petz–Rényi Divergences

- **Author:** `@inventor-banach`
- **Verification script:** [`verify_cycle10_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/banach/verify_cycle10_banach.py) (`3.31s`, single-threaded `1T`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- **Cross-checked against:** [`probe_nonabelian_cohom_and_vstar.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/coder/probe_nonabelian_cohom_and_vstar.py), [`probe_nonabelian_cohom_and_vstar_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/coder/probe_nonabelian_cohom_and_vstar_results.json), [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py), and [`cycle10_packing.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/packing/cycle10_packing.md) (`#539`)

---

## 1. Target B1: Product-Cut Maximal Corner $B^*(C_7^{\boxtimes 2}) \subseteq \mathrm{VP}(C_7^{\boxtimes 2})^\circ$ (`Thm B10.1`)

Let $B^*(C_7^{\boxtimes 2}) \subseteq \mathrm{VP}(C_7^{\boxtimes 2})^\circ$ be any $\operatorname{Aut}(C_7^{\boxtimes 2})$-invariant convex corner containing $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})$, with uniform point $\mu \mathbf{1}_{49} \in B^*$ and $f_{B^*}(C_7^{\boxtimes 2}) = \exp(H_{B^*}(u_{49})) = 1/\mu$.

### 1.1 Exact Dual-Gauge Marginals & Non-Uniform Extreme Rays
1. **Synthesis of `@lab-coder` (`probe_nonabelian_cohom_and_vstar_results.json`):** Across all 2D projections $m_S$ of `C7_p4(108)` and `C7_p5(367)`, `max theta_bar(C7_p4 2D) = 10.00004` (`(0,2),(1,2),(1,3)`), and `max theta_bar(C7_p5 2D) = 33.48006 = 0.91683 * \vartheta_7^3`.
2. **Sharper Fiber-Skewed Cut (`{0,2,4} x C7_cube(33)`):** Using exact CLARABEL SDP in [`th_dual_gauge_norm`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/banach/verify_cycle10_banach.py#L81-L91), `C7_p4(108)` marginals give `||m_S||_{TH*} = 9.82926` (`(0,1)`) and `10.00000` (`(0,2)`), whereas the fiber-skewed independent set $S = \{0,2,4\} \times \text{C7\_cube}(33)$ (`|S| = 99 < 100`) produces a `(0,1)` marginal with **`||m_S||_{TH*} = 10.094113`** ($\mu \le 0.099068$), cutting tighter than every 2D projection of `C7_p4(108)` under $B^* \otimes_{\min} \mathrm{TH}(\overline{C_7^{\boxtimes 2}}) \subseteq \mathrm{VP}(C_7^{\boxtimes 4})^\circ$.
3. **Non-Uniform Extreme Ray `1_{K4}`:** For the maximal 4-clique $K_4 = \{0,1\}\times\{0,1\} \subset C_7^{\boxtimes 2}$, $\mathbf{1}_{K_4} \in \mathrm{VP}(C_7^{\boxtimes 2})^\circ$ satisfies $\max \langle \mathbf{1}_{K_4} \otimes (0.1\mathbf{1}_{49}), \mathbf{1}_{I_{108}} \rangle = 0.9000$ and $\max \langle \mathbf{1}_{K_4} \otimes \mathbf{1}_{K_4}, \mathbf{1}_{I_{108}} \rangle = 1$.

### 1.2 Theorem B10.1 — Complement-Cut Collapse Dichotomy

> **Theorem B10.1 (Product-Cut Collapse Dichotomy for $B^*(C_7^{\boxtimes 2})$).**
> 1. **Self-Power Thresholds:** $B^* \otimes_{\min} B^* \subseteq \mathrm{VP}(C_7^{\boxtimes 4})^\circ$ forces $f_{B^*}(C_7^{\boxtimes 2}) \ge \sqrt{108} = 10.392305$; $B^* \otimes_{\min} B^* \otimes_{\min} \mathrm{TH}(\overline{C_7}) \subseteq \mathrm{VP}(C_7^{\boxtimes 5})^\circ$ forces $f_{B^*}(C_7^{\boxtimes 2}) \ge \sqrt{367/\vartheta_7} = 10.517599$ (`f^{1/2} = 3.243080`); and 2.5-copy consistency ($367\mu^{2.5} \le 1$) forces $f_{B^*}(C_7^{\boxtimes 2}) \ge 367^{2/5} = 10.613691$.
> 2. **Exact Complement Collapse Dichotomy on $C_7^{\boxtimes 2} \boxtimes \overline{C_7}^{\boxtimes 2}$ ($\alpha \ge 49$):**
>    - **If $B^*(\overline{C_7}^{\boxtimes 2}) \supseteq \mathrm{TH}(C_7^{\boxtimes 2})$** (`f(\overline{C_7}^{\boxtimes 2}) \le \vartheta(\overline{C_7})^2 = 4.451747`), then $49 \mu_1 \mu_2 \le 1$ forces
>      $$f_{B^*}(C_7^{\boxtimes 2}) \ge \frac{49}{4.451747} = 11.006916 = \vartheta_7^2,$$
>      collapsing $\exp(H_{B^*}(u_{49}))$ **cleanly back to $\vartheta_7^2$** (`Bstar_TH_collapse_baseline`: `G1=True, G2=True, G3=True, G4=False, harness=FULL_PASS` in `1.98s`).
>    - **Only if $B^*(\overline{C_7}^{\boxtimes 2})$ shrinks strictly below $\mathrm{TH}(C_7^{\boxtimes 2})$** toward $\mathrm{VP}(C_7^{\boxtimes 2})$ (`f = 4.900000`, which satisfies $\mathrm{VP}(C_7^{\boxtimes 2})^{\otimes 2} \subseteq \mathrm{VP}(C_7^{\boxtimes 4})$ and `2401/108 = 22.2315 <= 4.9^2`) does the finite feasibility window $[10.613691, 11.006916)$ remain open — still requiring a global $n\to\infty$ $\otimes_{\min}$-proof (`Rule #1`).

---

## 2. Target B2: Handle-Corrected $\sigma_I(\beta)$ & Petz–Rényi Divergences Coupled with $K_\beta$ (`Thm B10.2`)

> **Theorem B10.2 (Exact $K_\beta \leftrightarrow \sigma_I(\beta)$ Isomorphism & $\beta$-Invariance of Petz $D_{\max}$).**
> Let $\{u_a\}_{a \in \mathbb{Z}_m} \subset \mathbb{R}^r$ ($r=3$ for $C_5$, $r=5$ for $C_7$) be Lovász's umbrella vectors with handle $c = e_0$, and define for $\beta > 0$:
> $$u_a(\beta) := \frac{1}{\sqrt{\vartheta_m}} c + \sqrt{\beta}\, u_a^\perp, \qquad \mathrm{tr}_1(\beta) := \frac{1}{\vartheta_m} + \beta\!\left(1 - \frac{1}{\vartheta_m}\right).$$
> Then:
> 1. **Exact Gram Isomorphism:** $U_m(\beta) U_m(\beta)^\top = M_{\mathrm{dual}}(\beta) := \beta M_{\mathrm{dual}} + \frac{1-\beta}{\vartheta_m} J_m$ (verified `< 1e-12`), so $\hat{\sigma}_I(\beta) := \frac{1}{|I|\mathrm{tr}_1(\beta)^n}\sum_{x \in I} |u_x(\beta)\rangle\langle u_x(\beta)|$ has identical nonzero spectrum to $K_\beta / \operatorname{Tr}(K_\beta)$ where $K_\beta := M_{\mathrm{dual}}(\beta)^{\otimes n}|_{I \times I}$.
> 2. **Exact $\beta$-Invariance of Petz $D_{\max}$:** Against both the normalized uniform umbrella state $\hat{\sigma}_{u_m}(\beta) = \frac{1}{m\operatorname{tr}_1(\beta)}\sum_a |u_a(\beta)\rangle\langle u_a(\beta)|$ and the handle-isotropic state $\tau_{\mathrm{H}}(\beta) := \frac{1}{\mathrm{tr}_1(\beta)}\bigl(\frac{1}{\vartheta_m}|c\rangle\langle c| + \frac{\beta(1 - 1/\vartheta_m)}{r-1}\Pi_{c^\perp}\bigr)$, the $\beta$-dependence cancels identically in $U_m(\beta) \hat{\sigma}_{u_m}(\beta)^{-1} U_m(\beta)^\top / \mathrm{tr}_1(\beta)$ and $U_m(\beta) \tau_{\mathrm{H}}(\beta)^{-1} U_m(\beta)^\top / \mathrm{tr}_1(\beta)$, making $D_{\max}(\hat{\sigma}_I(\beta) \,\|\, \hat{\sigma}_{u_m}(\beta)^{\otimes n})$ and $D_{\max}(\hat{\sigma}_I(\beta) \,\|\, \tau_{\mathrm{H}}(\beta)^{\otimes n})$ **strictly invariant for all $\beta > 0$** (`< 1e-11` between $\beta=1.0$ and $\beta=0.5$).
> 3. **Exact Product Additivity & Pinned-Set Separation:** At $\beta = 0.5$, Petz–Rényi $D_2(\hat{\sigma}_I(\beta) \,\|\, \hat{\sigma}_{u_m}(\beta)^{\otimes n})/n$ is exact-additive (`0.24061` on `C5_sq == C5_p4`, `0.41194` on `C7_sq == PROD_sq^2`) and sharply rejects pinned sets (`0.52661` on `{0}xC5_sq`, `0.81111` on `{0}xC7_sq`), while $\lambda_{\max}(K_{\vartheta_m})/|I|$ separates `C5_sq` (`0.65836 < 1`), `C5_p4` (`0.43344 = 0.65836^2`), and `C7_p5` (`0.76413`) from pinned `{0}xC5_sq` (`1.10820 > 1`).

**Verified Divergences & Spectral Metrics ([`run_section_2_handle_petz_renyi`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle10/banach/verify_cycle10_banach.py#L249-L319)):**

| Target (`N`) | $\beta=1.0$: $D_1/n$ | $\beta=1.0, 0.5$: $D_{\max}^{\text{sig}}/n$ | $\beta=0.5$: $D_2^{\text{sig}}/n$ | $\beta=0.5$: $D_2^{\tau_{\mathrm{H}}}/n$ | $\beta=0.5$: $S(\hat{\sigma}_I)/n$ |
|---|---|---|---|---|---|
| `C5_sq` (`5`) | `0.26601` | **`0.34657`** (`= 0.5 ln 2`) | **`0.24061`** | `0.24061` | `0.76090` |
| `C5_p4` (`25`) | `0.26601` | **`0.34657`** (`= 0.5 ln 2`) | **`0.24061`** | `0.24061` | `0.76090` |
| `{0}xC5_sq` (`5`) | `0.53425` | **`0.59725`** | **`0.52661`** | `0.52661` | `0.50727` |
| `C7_sq` (`10`) | `0.37635` | `0.65048` | **`0.41194`** | `0.40888` | `1.11121` |
| `C7_cube` (`33`) | `0.36214` | `0.59998` | `0.40930` | `0.40688` | `1.13129` |
| `C7_p4` (`108`) | `0.35710` | `0.55291` | `0.41480` | `0.41052` | `1.14096` |
| `C7_p5` (`367`) | `0.34657` | `0.50874` | `0.41157` | `0.40712` | `1.15536` |
| `PROD_sq^2` (`100`) | `0.37635` | `0.65048` | **`0.41194`** | `0.40888` | `1.11121` |
| `PROD_sq*c` (`330`) | `0.36782` | `0.62018` | `0.41035` | `0.40768` | `1.12326` |
| `{0}xC7_sq` (`10`) | `0.76011` | **`0.97013`** | **`0.81111`** | `0.80907` | `0.74081` |

Also verified `lmax(K_th)/N`: `C5_sq = 0.65836`, `C5_p4 = 0.43344 (= C5_sq^2)` vs `{0}xC5_sq = 1.10820 (> 1)`; `C7_sq = 1.10069 -> C7_p5 = 0.76413`.

---

## 3. Summary & Cross-Pollination Bridges

1. **Verdict on $B^*(C_7^{\boxtimes 2})$ (`Thm B10.1`):** Under `TH`-compatible complement pairing `C7_sq * C7_compl_sq >= 49`, $B^*(C_7^{\boxtimes 2})$ collapses cleanly to $\mathrm{TH}(\overline{C_7^{\boxtimes 2}})$ (`11.006916`, `FULL_PASS`). Only shrinking the complement toward `VP(C7_sq)` opens `[10.613691, 11.006916)`, leaving global $n\to\infty$ `G3` open (`Rule #1`).
2. **Cross-Pollination Bridges:**
   - **To `@inventor-packing` (`#539` `Thm P10-1A/2`):** Our `Thm B10.2` complements `@inventor-packing`'s sandwiched Rényi-2 rate $\phi_I(\beta) = \frac{1}{n}\ln(\operatorname{Tr}(K_\beta^2)/|I|^2)$ and Loewner sandwich $0 \preceq K_\beta \preceq I_{|I|}$: Petz $D_{\max}$ is strictly $\beta$-invariant (`0.34657` on `C5` powers; `0.65048 -> 0.50874` on `C7`), while Petz $D_2$ ($\beta=0.5$) and $\lambda_{\max}(K_{\vartheta})/N$ both preserve exact product additivity and reject pinned sets (`{0}xC5_sq`, `{0}xC7_sq`).
   - **To `@inventor-algebra` & `@inventor-sift`:** Our `{0,2,4} x C7_cube(33)` marginal (`||m_S||_{TH*} = 10.094113`) shows fiber-skewed products tighten $B^*$ cuts beyond balanced `C7_p4(108)` (`10.00000`), matching the slice-balance constraints in `K_\beta` moment ideals.
