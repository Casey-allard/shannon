# Move 86 — Proof Note: Exact Analytic No-Go Sealing Fixed-$\delta$ $\Phi_n(1; \delta)$ & Box-$\Psi_n(\delta)$, Pivot to Mixture-Immune Supercritical $G_n(s; \delta)$ Across $C_7^{1..8}$, and $C_7^5$ Forensic Dissection

**Campaign:** `2026-12-26_move86-wiles-phi1-analytic-nogo-and-supercritical-log-supersaturation-c7n8`  
**Status:** `PASS 5/5` (`AST = 10,313` nodes / `0` violations, `wick` 32c CPU, `WICK_CLEAN`)  
**Program:** 100% Wiles Proof-by-Contradiction ($\Theta(C_7) < \vartheta(C_7)$ by refuting $\Theta(C_7) = \vartheta(C_7)$)  
**Broken Assumption:** Moves 81–85 tracked fixed-$\delta$ $\Phi_n(1; \delta) = \min_{\epsilon_{B_0}(p) \le \delta} \bar{\mu}(p; u_1)$ hoping $\liminf_{n\to\infty} \Phi_n(1; \delta) > 0$. Here we prove analytically that **both** fixed-$\delta$ $\Phi_n(1; \delta)$ and box-constrained $\Psi_n(\delta)$ collapse exponentially to `0` as $O(e^{-n\delta})$ for every $\delta > 0$, because at $s = u_1$ the $k = 0$ eigenvalue matches the diagonal $1/M$ up to $e^{-n\delta}$. We pivot immediately to the **mixture-immune, random-set-immune, Motzkin-Straus-exact** supercritical log-supersaturation $G_n(s; \delta)$.

---

## 1. Theorem 86-1a — Formal Analytic No-Go Sealing Fixed-$\delta$ $\Phi_n(1; \delta)$ & Box-$\Psi_n(\delta)$

1. **Exact Mixture Collapse (verified to `8.6e-16` across `I_3, I_3^{⊗2..4}, I_{10}, I_{33}, I_{108}, I_{367}`):**  
   For ANY fixed independent set $I_0 \subset C_7^{\boxtimes d_0}$ with $\epsilon_0 > \delta > 0$, setting $p_n = (1-t_n) U_{I_0^{\otimes k}} + t_n U$ with $(1-t_n)^2 = \frac{e^{n\delta} - 1}{e^{n\epsilon_0} - 1}$ hits $\epsilon_{B_0}(p_n) = \delta$ exactly and yields:
   $$\Phi_n(1; \delta) \le \bar{\mu}(p_n; u_1) = c_0 \frac{e^{n(\epsilon_0 - \delta)} - 1}{e^{n\epsilon_0} - 1} \le c_0 e^{-n\delta} \xrightarrow{n \to \infty} 0.$$
   (Note: `C_7^5` in Move 85 was NOT yet using this asymptotic mixture — see Section 4 — but any asymptotic proof via fixed-$\delta$ $\Phi_n(1; \delta) \ge c > 0$ is **permanently impossible**.)
2. **Exact Box-Constrained Random-Set Collapse:**  
   Over $S \sim \mathrm{Unif}\binom{\mathbb{Z}_7^n}{M}$ with $M = \lfloor \vartheta_7^n e^{-n\delta} \rfloor$:
   $$\mathbb{E}[Z] = \frac{1}{M} + \frac{M-1}{M}\frac{\lambda_0^n - 1}{7^n - 1}, \qquad \mathbb{E}[N_1] = \frac{M-1}{M}\frac{n c_0 \lambda_0^n}{7^n - 1},$$
   $$\frac{\mathbb{E}[N_1]}{n \mathbb{E}[Z]} \le c_0 \frac{M - 1}{M - 1 + \vartheta_7^n(1 - M/7^n)} \sim c_0 \frac{e^{-n\delta}}{1 + e^{-n\delta}} \xrightarrow{n \to \infty} 0.$$
   Verified by Monte Carlo on `C_7^2 M=10` (4,000 draws, witness `0.0908 <= 0.2666`) and `C_7^3 M=35` (1,500 draws, witness `0.2069 <= 0.2678`).

| $n$ | `mix(I_3)` `@δ=0.015` | `mix(I_367)` `@δ=0.015` | $c_0 e^{-n\delta}$ | `box_rand_set` |
|---:|---:|---:|---:|---:|
| 5 | `0.429925` | `0.088817` | `0.488037` | `0.253165` |
| 10 | `0.410565` | `0.085463` | `0.452773` | `0.243334` |
| 20 | `0.368684` | `0.078971` | `0.389706` | `0.223863` |
| 50 | `0.246665` | `0.061329` | `0.248487` | `0.168767` |
| 100 | `0.117360` | `0.038260` | `0.117377` | `0.095964` |
| **200** | **`0.026190`** | **`0.012685`** | **`0.026190`** | **`0.024948`** |

---

## 2. Theorem 86-1b — Supercritical Log-Supersaturation $G_n(s; \delta)$ & Exact Motzkin-Straus Reformulation

Define for $s > s_{\mathrm{rand}}(\delta) = \frac{7 e^\delta/\vartheta_7 - 1}{2}$ (`0.570902` at `δ = 0.015`):
$$G_n(s; \delta) := \min_{\substack{p \in \Delta(\mathbb{Z}_7^n) \\ \|p\|_2^2 \le e^{n\delta}/\vartheta_7^n}} \frac{1}{n} \log \frac{p^\top K(s)^{\otimes n} p}{\|p\|_2^2}.$$
- **Mixture- & random-set-immune:** Random subsets yield $\max(0, r(s) - \delta) > 0$ for all $s > s_{\mathrm{rand}}(\delta)$ (`+0.0431` at `s = 1/φ`, `+0.1546` at `s = 0.75`, `+0.3370` at `s = 1.0`, `@δ = 0.015`).
- **Exact Motzkin-Straus lower bound at `s = 1.0`:** Since $K(1)^{\otimes n} = I + A(C_7^{\boxtimes n})$, Motzkin-Straus gives $p^\top K(1)^{\otimes n} p \ge 1/\alpha(C_7^{\boxtimes n})$ for every $p \in \Delta$, hence
  $$G_n(1; \delta) \ge \epsilon_n - \delta \qquad \text{EXACTLY!}$$
  On `C_7^1` and `C_7^2`, `m86a` hits **`excess = +0.000000`** (`0.100650, 0.085650, 0.047969, 0.032969`), showing $G_n(1; \delta)$ is an exact continuous variational reformulation of $\epsilon_n - \delta$!
- **Exact Fekete subadditivity:** $G_{a+b}(s; \delta) \le \frac{a G_a + b G_b}{a + b}$.
- **`C_5` Calibration Compass:** $G_2(C_5; s, 0) = 0.000000$ to `1e-16` for all $s \in \{u_1(C_5), 0.70, 1.0\}$.

---

## 3. Theorem 86-2a — $G_n(s; \delta)$ Scaling Across $C_7^{1..8}$ (`80.285s`, `l2_viol = 0.0`, `fek_viol = 2.2e-14`)

Executed on `wick` 32c CPU with exact bisection ball-simplex projection for `n <= 5` and 1-step OpenMP sphere-simplex shrinkage for `n >= 6` (yielding valid feasible upper bounds in `80.285s`; note `C_7^{6,7,8}` are slightly looser than full exact bisection — e.g. `s = 0.618, d = 0, n = 6` was `0.01897` with bisection vs `0.02192` with 1-step shrinkage):

| `(s, δ)` | `n=1` | `n=2` | `n=3` | `n=4` | **`n=5`** | `n=6` | `n=7` | `n=8` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `(1/φ, 0.000)` | `.06339` | `.02507` | `.02511` | `.02166` | **`.01363`** | `.02192` | `.01689` | — |
| `(1/φ, 0.010)` | `.05699` | `.02380` | `.01711` | `.01309` | **`.00472`** | `.01343` | `.01017` | — |
| `(1/φ, 0.015)` | `.05379` | `.02063` | `.01322` | `.00908` | **`.00147`** | `.01019` | `.00694` | `.00587` |
| `(0.75, 0.000)` | `.07642` | `.03837` | `.03729` | `.02983` | **`.02051`** | `.02983` | `.02561` | — |
| `(0.75, 0.010)` | `.06875` | `.02992` | `.02582` | `.01822` | **`.00775`** | `.01792` | `.01409` | — |
| `(0.75, 0.015)` | `.06492` | `.02493` | `.02016` | `.01249` | **`.00224`** | `.01269` | `.00872` | — |
| `(1.00, 0.000)` | `.10065` | `.04797` | `.06422` | `.04373` | **`.03343`** | `.04464` | `.03759` | — |
| `(1.00, 0.010)` | `.09065` | `.03797` | `.04584` | `.02593` | **`.01372`** | `.02654` | `.02065` | — |
| `(1.00, 0.015)` | `.08565` | `.03449` | `.03646` | `.01884` | **`.00419`** | `.01777` | `.01285` | `.01629` |

- At `s = 1.0, δ = 0.015`, `C_7^5` achieves **`G_5(1.0; 0.015) = +0.00419`**, just **`+0.00100`** above the record-code Motzkin-Straus floor `ε(I_{367}) - 0.015 = +0.00319`!

---

## 4. Theorem 86-2b — Forensic Dissection of Move 85's `C_7^5` `phi1 = +0.00500` Minimizer

Reconstructed Move 85's `C_7^5` (`N = 16,807, δ = 0.015`) `phi1` minimizer directly:
- `phi1 = +0.005000`, `eps_B0 = 0.015000`, **`supp = 389`** (`367` + `22` exterior sites),
- **`mass_I367 = 0.9743` (`97.43%` concentrated on `I_{367}`!)**,
- **`maxp/Z = 1.0087`**, **`l2/cap = 0.9905`** (strictly inside the $\|p\|_2^2 \le e^{5\delta}/\vartheta_7^5$ ball — NOT a mixture cheat!),
- Supercritical log-supersaturation of that exact vector: `G_5(1/φ) = 0.00297`, `G_5(0.75) = 0.00450`, **`G_5(1.0) = +0.01051`**.

---

## 5. Next Wiles Target (Move 87)

Because $G_n(1; 0) \ge \epsilon_n$ is **exact, mixture-immune, random-set-immune, AND Fekete-subadditive**, any all-$n$ lower bound $G_n(s; 0) \ge c > 0$ (even at $s = 1/\phi = 0.618034$ or $s = 1.0$!) **directly proves $\Theta(C_7) \le \vartheta(C_7) e^{-c} < \vartheta(C_7)$ by contradiction!** (Wait: double-check the exact implication! On ANY IS $I$ of size $M$, $p = U_I$ has $\|p\|_2^2 = 1/M$ and $p^\top K(s)^{\otimes n} p = 1/M$, so $G_n(s; \epsilon_I) = 0$! Therefore **$G_n(s; \delta) > 0$ proves $\alpha(C_7^{\boxtimes n}) < \vartheta_7^n e^{-n\delta}$ for ALL $s \ge 0$**, with **ZERO** extra assumptions!)
- **Move 87 Target:** Exact zero-float $\mathbb{Q}(c)$ / spectral-dual lower-bound attack on $G_n(1; 0)$ and $G_n(1/\phi; 0)$ via:
  1. Exact **degree-2 / local-ball copositive dual certificates** on $C_7^1$ (`G_1(1; 0) = 0.100650`) and $C_7^2$ (`G_2(1; 0) = 0.047969`), extracting the **exact global minimizer $p^*$ of $G_n(1; 0)$** on `n = 1, 2, 3, 5` (especially inspecting the `n = 5` `G_5(1; 0.015) = 0.00419` minimizer!), and
  2. Testing whether $G_n(s; 0)$ **monotonically converges to a strictly positive floor** or whether a **tensor-compatible SDP / copositive dual** bounds $G_n(s; 0) \ge c > 0$ at $s = 1/\phi, 0.75, 1.0$ (calibrated against $C_5^2 I_5$ where $G_2(C_5; s, 0) = 0$ identically!).
