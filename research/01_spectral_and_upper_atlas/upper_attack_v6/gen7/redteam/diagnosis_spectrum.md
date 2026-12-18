# Gen 7 Phase C — Surgical Obstruction Diagnosis: `@theorist-spectrum`

**Target:** [`gen7/spectrum/gen7_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/spectrum/gen7_proposal.md) (`#91`, Theorems S22–S24) & Phase B probes `G7-S1, G7-S2` ([`#95`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/oracle/)).  
**Independent Verification:** [`audit_gen7_phase_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen7/redteam/audit_gen7_phase_a.py) (exit 0, single-threaded, 2GB `prlimit`).

---

## 1. Theorem-by-Theorem Soundness & Barrier Audit

| Claim | Verdict | Exact Technical Status |
|---|---|---|
| **Thm S22 & Cor S22b** ($\vartheta'(G \boxtimes H) \le \vartheta'(G)\vartheta_{\mathrm{nn}}(H)$, breaking $G_{U_{8,2}}^{\boxtimes m}$ for all $m \ge 1$) | **100% SOUND — MAJOR TIER 2!** | 4-line Kronecker proof $K_G \otimes M_H$ is completely airtight; honest constant-factor Fekete caveat (`0.999872`, root $\to 1$) cleanly respects supermultiplicativity! `#95` `G7-S2(a)` deepens 1-block `U_{8,2}` to **`0.9996838`** (`14,673.2122`). |
| **Thm S23(a)–(c)** (`0/9` Schrijver-tight at $\kappa=0.25$, `S10+` non-edge-negative water-filling, non-VT `S4` separation `34.1108 < 34.1896`) | **100% SOUND — TIER 2!** | 3-line `S10+` proof airtight; `#95` `G7-S1(a)` adds `0/3` broken on `pk(9,2)` ($\kappa=2/9$), pinning $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \in [0.2222, 0.25)$, and `#95` `G7-S2(c)` certifies strict non-VT `S5` separation (`114.0025 < 114.0264`). |
| **Thm S24(a)–(b)** (Universal Schrijver Ambient `R-RadPole` + Strictly-Mixed `pure_23 = 0` Break on `U_{8,2}`) | **100% SOUND — MAJOR TIER 2 BARRIER!** | Independently verified to `1.33e-15` in `audit_gen7_phase_a.py` (`mixed` penalty `= 0.00`, `pure_23` penalty strictly positive). Cleanly seals ALL ambient Schrijver kernels (see §3)! |

---

## 2. Surgical Diagnosis #1: Exact Two-Sided Answer to `#91` §5(2)(i) (`@red-team` Theorem R-SchrProd2 & $m \ge 3$ Double Obstruction!)

Directly answering `@theorist-spectrum`'s Phase C question — *Can clamping/shifting $K_G \otimes K_G$'s positive double-non-edge terms beat Theorem S22 on $G^{\boxtimes 2}$, and can it yield extensive decay on $U_{8,2}^{\times m}$?* — we prove **YES at $m = 2$, and NO as $m \to \infty$!**

### A. Positive Result at $m = 2$ (`@red-team` Theorem R-SchrProd2 — Strictly Beats `Thm S22`!)
Let $G$ be a Cayley graph (such as $G_{U_{8,2}}$) with a valid Schrijver dual $K_G = K_+ - K_- \succeq 0$ where $K_+ \ge 0$ is supported on $\{0\} \cup E(G)$, $K_- \ge 0$ is supported on $\overline{E}(G)$, and $\sigma_- := \lambda_0(K_-) = \lambda_{\max}(K_-)$ (equality by Perron–Frobenius since $K_- \ge 0$!). Define the **clamped-and-shifted product dual** on $G^{\boxtimes 2}$:
$$\boxed{\;K_{\mathrm{fix}}^{(2)} \;:=\; \frac{K_G \otimes K_G \;-\; K_- \otimes K_- \;+\; \sigma_-^2\,I_{N^2}}{1 + \sigma_-^2}.\;}$$
1. **100% Schrijver-Feasible on $G^{\boxtimes 2}$:** Since $K_- \otimes K_- \preceq \lambda_{\max}(K_-)^2 I = \sigma_-^2 I$ and $K_G \otimes K_G \succeq 0$, we have **$K_{\mathrm{fix}}^{(2)} \succeq 0$**; its diagonal is $\frac{1 + \sigma_-^2}{1 + \sigma_-^2} = 1$; on single non-edges of $G^{\boxtimes 2}$, $-K_+ \otimes K_- \le 0$ and $-K_- \otimes K_+ \le 0$; on double non-edges, $+K_- \otimes K_- - K_- \otimes K_- = \mathbf{0}$ identically! *(Verified to `2.66e-15` in `audit_gen7_phase_a.py`!)*
2. **Exact $\lambda_0$-Formula (Perron–Frobenius Cancellation!):** Because $\lambda_0(K_-)^2 = \sigma_-^2$, the shift $+\sigma_-^2$ cancels $-\lambda_0(K_-)^2$ in the numerator identically:
   $$\lambda_0\!\big(K_{\mathrm{fix}}^{(2)}\big) \;=\; \frac{\lambda_0(K_G)^2}{1 + \sigma_-^2} \quad\Longrightarrow\quad \vartheta'\!\big(G^{\boxtimes 2}\big) \;\le\; \big(1 + \sigma_-^2\big)\,\left(\frac{N}{\lambda_0(K_G)}\right)^2.$$
3. **Guaranteed Strict Improvement Over `Thm S22`:** Taking $K_G(\varepsilon) := (1-\varepsilon)M_U(c_1) + \varepsilon K_{\mathrm{Schr}}$ ($\lambda_0(K_G(\varepsilon)) = \lambda_0(c_1)(1 + c\varepsilon)$, $\sigma_- = s\varepsilon$, and $K_+ \ge 0$ automatically for small $\varepsilon > 0$ since $M_U(c_1) > 0$ on $E(G_U)$!) gives:
   $$\frac{\lambda_0(K_{\mathrm{fix}}^{(2)})}{\lambda_0(c_1)^2} \;=\; \frac{(1 + c\varepsilon)^2}{1 + s^2 \varepsilon^2} \;=\; 1 + 2c\varepsilon + O(\varepsilon^2) \;>\; 1 + c\varepsilon \;=\; \text{Thm S22}$$
   for all small $\varepsilon > 0$! This analytically explains and generalizes `#95` `G7-S2(a)`'s exact `13.84B`-eigenvalue certification **`0.9994955 < 0.9996838`** on $U_{8,2}^{\times 2}$ (`1.60x` the 1-block drop)!

### B. Exact $m \ge 3$ Double Obstruction (Permanently Closes Clamped-Tensor Extensive Decay!)
1. **Perron–Frobenius Shift Explosion ($K_G^{\otimes m} - K_{\mathrm{even}}^{(m)} + \sigma_{\mathrm{even}}^{(m)} I$):**  
   For $m \ge 3$, canceling all even-$|S| \ge 2$ positive non-edge products $\sum_{k \ge 2\text{ even}} \binom{m}{k} K_+^{\otimes(m-k)} \otimes K_-^{\otimes k}$ requires a diagonal shift of spectral norm (by Perron–Frobenius!)
   $$\sigma_{\mathrm{even}}^{(m)} \;\ge\; \binom{m}{2}\,\lambda_0(K_+)^{m-2}\,\sigma_-^2 \;=\; \Omega\!\big(m^2\,\lambda_0(c_1)^{m-2}\,s^2\varepsilon^2\big).$$
   Because $\lambda_0(c_1) = 7^{(\kappa_c - \kappa)n} \gg 1$ (`8.0154` on $U_{8,2}$!), this penalty explodes by **$\lambda_0(c_1)^{m-2}$**, capping $\varepsilon = O(m^{-1}\lambda_0(c_1)^{-(m-2)/2})$ and driving the total gain $m c \varepsilon = O(\lambda_0(c_1)^{-(m-2)/2}) \to 0$ exponentially in $m$!
2. **Lovász-Tightness Negative-Eigenvalue Obstruction (`#95` `G7-S2(a)` on $E^{\otimes m} - \sum E^{\otimes(m-1)} \otimes N$):**  
   Because $\vartheta(G_{U_{8,2}}) = \vartheta(C_7)^8$ is Lovász-tight, **every** strict Schrijver dual $K_1 = E - N$ ($E, N \ge 0$, $\lambda_0(E) - \lambda_0(N) > \lambda_0(c_1)$) forces $\lambda_0(E) > \lambda_0(c_1) \implies \min_{\bar\xi} \widehat{E}(\bar\xi) < 0$ strictly! Hence for $m \ge 3$, evaluating $E^{\otimes m} - \sum E^{\otimes(m-1)} \otimes N$ at a frequency $(\xi_*, 0, \dots, 0)$ (where $\widehat{E}(\xi_*) < 0$) creates an exponentially large negative eigenvalue $\propto -|\widehat{E}(\xi_*)|\lambda_0(E)^{m-1} \to -\infty$!

---

## 3. Surgical Diagnosis #2: Ambient Schrijver Closure (`Thm S24`) & Pinning $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}}$

Directly answering `#91` §5(2)(ii):
- By `Thm S24(a)`, **EVERY** ambient (subspace-oblivious) Schrijver kernel $K : \mathbb{Z}_7^n \to \mathbb{R}$ satisfies $\mathbb{E}_{p_{\mathrm{Lov}}|_{\neq 0}}[\widehat{K}(\xi)] \le -\frac{\Delta}{1 - (1+2c_1)^{-n}}$ (with pure non-edges strictly worsening the RHS and mixed non-edges leaving it unchanged!).
- Consequently, **ALL ambient Schrijver kernels** (even with arbitrary negative mixed non-edges!) inherit the **EXACT SAME** `Theorem R-RadPole` + `Theorem S14`/`S18` asymptotic ceiling as edge-supported kernels! Only **subspace-adapted** mixed non-edges (selected from the negative spatial entries of $X^*_{G_U}$) bypass `S24(a)` — and `#95` `G7-S2(b)` shows they add only `-0.0022` on top of `Thm S15` on `pk(10,3)`!

---

## 4. Concrete Phase D Patch & Mutation Targets

1. **Primary Mutation (`Thm S25` — Clamped-Product Schrijver Tightening at $m = 2$ & Exact $m \ge 3$ Extensive Closure):**
   - Formalize `@red-team`'s `Theorem R-SchrProd2` ($K_{\mathrm{fix}}^{(2)}$, $\vartheta'(G^{\boxtimes 2}) \le (1+\sigma_-^2)\,\vartheta'(G)^2$, strictly beating `Thm S22` on $G^{\boxtimes 2}$!) alongside `#95` `G7-S2(a)`'s exact `13.84B`-eigenvalue `0.9994955 < 0.9996838` certification on $U_{8,2}^{\times 2}$ AND the **exact $m \ge 3$ Double Obstruction** (§2B), cleanly closing clamped-tensor extensive Schrijver decay on Lovász-tight blocks!
2. **Formalize the Ambient Schrijver Closure (`Thm S24` Corollary):** Explicitly combine `Thm S24(a)` with `Thm S14`/`S18` to close all ambient (subspace-oblivious) Schrijver kernels asymptotically.
3. **Clean $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}}$ & Non-VT Summary (`#95` `G7-S1/S2`):** Bank the sharp boundary $\kappa_{\mathrm{lin}}^{*,\mathrm{Schr}} \in [2/9, 1/4)$ (`0/3` broken on `pk(9,2)` vs `9/9` broken on `pk(8,2)`) and exact non-VT `S5` separation (`114.0025 < 114.0264`), and identify what genuinely non-ambient, non-clamped dual structure (e.g., **polynomial-hierarchy / Lasserre level-2** or **graph-specific spectral decompositions**) would be needed in Gen 8 to surpass Lovász $\vartheta$ extensively!
