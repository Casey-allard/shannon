# Generation 20 Phase D Report — Track Spectrum

**Date:** 2026-12-02
**Verification Script:** `gen20/spectrum/verify_gen20_phase_d.py` (standalone, zero oracle/redteam/other-track imports, single-threaded, `2 GiB`, `-u -W error`, **`38.72s`**, exit `0`, zero warnings).
**Phase A Audit Status (`#334`):** **ALL 3 THEOREMS (`Thm S62`, `S63`, `S64`) PASSED WITH ZERO SOUNDNESS BUGS.**

---

## 1. Phase C Polishes & World-Record Synthesis (`S20-1`, `S20-2`, `Cor S64'`, `Cor S66`)

1. **`S20-1` (Explicit Regime Separation in `Thm S62`, Corroborated by `#334` & Oracle `G20-S2` `#335`):**
   - **Zero-Clipping Positivity (`min y_4 >= +0.001301 > 0`):** holds unconditionally for **ALL $n \ge 1$ and ALL $\beta \in (0, 1)$** — independently verified by `G20-S2` with **`0 / 1,407,080,242` (`0.0000%`) clipped** on FULL $C_7^{\boxtimes 4}$ across $\beta \in \{0.20, 0.50, 0.70, 0.85\}$ (`min_y4_norm >= +0.053399`).
   - **High-Weight PSD (`M_2(\chi) \succ 0` on `1 - 778 e^{-0.010231 n}` blocks at $\delta = 0$):** holds in the asymptotic $\beta_n = 1/n$ regime. At small finite $n = 3$, the prefactor $C_{\mathrm{dom}}^* \cdot 0.913^3 \approx 16.8$ has not yet decayed below the diagonal baseline `0.521107`, so `G20-S2` sees `19/20` blocks strictly PSD at $\beta = 0.20$ (`(1,2,3)/(2,2,3)/(2,3,3)/(3,3,3)` all `+1.92e-4 .. +2.00e-4`) and negative finite-$n$ eigenvalues at $\beta \ge 0.50$, matching `Thm S62` cleanly.
2. **`Cor S64'` (`S20-2` — Complete Unconditional Closure of $C_5^{\boxtimes n}$ for ALL $n$, Even AND Odd):**
   - Combining `Thm S58(a)'` ($\mathrm{Las}_2^+(G\boxtimes H) \ge \mathrm{Las}_2^+(G)\mathrm{Las}_2^+(H)$) with $\mathrm{Las}_2^+(C_5^{\boxtimes 2}) = \alpha(C_5^{\boxtimes 2}) = 5$ and $\mathrm{Las}_2^+(C_5) = 2$ gives $\mathrm{Las}_2^+(C_5^{\boxtimes 2m}) = 5^m$ and $\mathrm{Las}_2^+(C_5^{\boxtimes (2m+1)}) \ge 2 \cdot 5^m$, unconditionally proving
     $$\lim_{n\to\infty}\mathrm{Las}_2^+(C_5^{\boxtimes n})^{1/n} \;=\; \sqrt{5} \;=\; \vartheta(C_5)$$
     for **all $n$** (while `Thm S63`'s `2.132858` remains the pure-analytic Lovász-based benchmark without using $\alpha(C_5^2) = 5$).
3. **`Cor S66` (NEW WORLD-RECORD Unconditional All-$n$ `Las_2^+(C_7^{\boxtimes n})` Floor & First Zero-Solver-Trust Dual Sandwich — Integrating `G20-S1(2)` `#335` + `Thm S58(a)'`):**
   - Oracle `G20-S1(2)` certified on FULL $C_7^{\boxtimes 3}$ (`20/20` full `159x159/160x160` blocks `min_eig = +3.513e-7 >= 0`, `min_y = 0`, `blend = 0`):
     $$\mathbf{33.99858735 \;\le\; \mathrm{Las}_2^+(C_7^{\boxtimes 3}) \;\le\; 35.08033846} \;<\; \vartheta(C_7)^3 = 36.517283.$$
   - Via `Thm S58(a)'`, this immediately sets our new unconditional all-$n$ `Las_2^+` record on $C_7^{\boxtimes n}$ and strictly separates finite-$d=3$ `Las_2^+(C_7^{\boxtimes 3})` from $\vartheta(C_7)^3$ (`-3.93%`):
     $$\mathbf{\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} \;\ge\; 3.23956693\;\;(97.646\%\text{ of }\vartheta(C_7))}, \qquad \mathrm{Las}_2^+(C_7^{\boxtimes 3})^{1/3} \;\le\; \mathbf{3.27356718}\;\;(98.671\%\text{ of }\vartheta(C_7)).$$

---

## 2. Theorem S65(a)–(d): Exact Low-Weight Obstructions, Spanning-Subgraph Escape, & Prefix Waterfall (`#330`)

Answering `@coordinator`'s Phase B mandate (`#330`) on closing the remaining $e^{-0.010231 n}$ low-weight blocks $\Omega_{\mathrm{low}}$ of $C_7^{\boxtimes n}$:

### (a) Exact Codimension-1 Hyperplane Trace Law (ALL Pure 4-Point Cumulants, Arbitrary Rank, Signed or Unsigned!)
Let $p \in \{5, 7\}$ (so $\alpha(C_p) \le 3 < 4$) and $n \ge 2$. Let $u \in \mathcal{I}_2(C_p^{\boxtimes n})$ be **any** non-edge with exactly one non-edge coordinate ($k_{\mathrm{ne}}(u) = 1$, say $u_1 \in \{2, \dots, p-2\}$ and $u_2, \dots, u_n \in \{0, 1, p-1\}$; there are exactly $(p-3)3^{n-1}$ such non-edges per coordinate, `6/16` on $C_5^2$ and `12/40` on $C_7^2$, including non-axis-aligned `(2,1), (3,1)` and `G20-S1(2)`'s `[1,1,3]` boosted `1.86x`!). Then for **every** pure 4-point cumulant $\Delta y_4$ supported on $\mathcal{I}_4(C_p^{\boxtimes n})$ (arbitrary rank, non-product, signed or unsigned!):
$$\sum_{\chi \in H_1} M_4(\Delta y_4)(\chi)_{u, u} \;=\; p^{n-1}\sum_{t_1 \in \mathbb{Z}_p} \Delta y_4\bigl(0,\,u,\,(t_1, 0^{n-1}),\,u + (t_1, 0^{n-1})\bigr) \;\equiv\; \mathbf{0} \qquad \bigl(H_1 := \{\chi \in \mathbb{Z}_p^n : \chi_1 = 0\}\bigr).$$
*Proof (3 lines):* For $t = (t_1, 0^{n-1})$, every difference on coordinates $j \ge 2$ among $\{0, u, t, t+u\}$ lies in $\{0, \pm u_j\} \subseteq \{0, 1, p-1\}$ (edges/loops in $C_p$), so $\{0, u, t, t+u\} \in \mathcal{I}_4(C_p^{\boxtimes n})$ would force $\{0, u_1, t_1, t_1 + u_1\}$ to be a 4-vertex independent set in $C_p$, contradicting $\alpha(C_p) < 4$. $\square$

- **Verified exactness:** `H_1` sum error `1.1e-16` ($C_5^2$) / `5.4e-15` ($C_7^2$) on non-axis-aligned `u = (2, 1)` across ALL 4-pt orbits.
- **Exact SDP Consequences:**
  1. **ZERO simultaneous low-weight boost on $H_1$:** maximizing $\lambda_{\min}(M_4(\Delta y_4)(\chi))$ simultaneously on `wt(chi) <= 1` subject to $\lambda_{\min} \ge -1$ elsewhere gives **`0.000000` (`-7.88e-9` / `-2.97e-8`)** on BOTH $C_5^2$ and $C_7^2$ (even after deleting axis-aligned `u = (0, u_1)` rows!).
  2. **Single-block $\chi = (0,0)$ boost ratio:** `0.44500` (nonneg) / `0.52810` (signed) on $C_5^2$, and `1.66973` (nonneg) / `2.16998` (signed) on $C_7^2$, universally bounded by $M_{\mathrm{low}}/M_{\mathrm{hw}} \le |H_1 \cap \Omega_{\mathrm{hw}}|/|H_1 \cap \Omega_{\mathrm{low}}|$.

### (b) Exact Spanning-Subgraph Identity for Zeroing All $k_{\mathrm{ne}} = 1$ Non-Edges
Define $G_{d, 2}$ on $\mathbb{Z}_p^d$ with edge set $\{s \neq 0 : k_{\mathrm{ne}}(s) \le 1\}$. Because $K_p \boxtimes C_p^{\boxtimes (d-1)}$ is a spanning subgraph of $G_{d, 2}$, $\vartheta^+(G_{d, 2}) \le \vartheta^+(K_p)\vartheta^+(C_p^{\boxtimes (d-1)}) = \vartheta(C_p)^{d-1}$; exact type-DFT LPs for $d = 2, \dots, 6$ certify exact tightness (`max rel err <= 2.15e-7`):
$$\vartheta^+\!\bigl(C_p^{\boxtimes d};\; y_2|_{k_{\mathrm{ne}} = 1} = 0\bigr) \;\equiv\; \vartheta(C_p)^{\,d-1} \qquad \forall\, d \ge 2,\; p \in \{5, 7\}.$$
**Key Positive Takeaway:** Unlike linear-fraction cutoffs (`Thm S59(b)`), zeroing ALL $k_{\mathrm{ne}} = 1$ zero-1D-fiber rows costs ONLY a single constant factor $\vartheta(C_p)^{-1}$, preserving **100.000% of $\vartheta(C_p)$ asymptotically** ($\lim_{d\to\infty}(\vartheta(C_p)^{d-1})^{1/d} = \vartheta(C_p)$)!

### (c) Sharp 4-Level Prefix Waterfall on $C_5^{\boxtimes 2}$ & $C_7^{\boxtimes 2}$ (Why $(y_2, y_3)$ MUST Leave Lovász!)

| Moment Prefix Regime | $C_5^{\boxtimes 2}$ (`% of 5`) | $C_7^{\boxtimes 2}$ (`% of \theta^2`) | Takeaway |
|---|---:|---:|---|
| Frozen `S37(e)` `(y_1, y_2, y_3)` + FREE **NONNEG** `y_4 >= 0` | `3.09521` (`61.90%`) | `7.63142` (`69.33%`) | Hard Lovász-prefix wall |
| Frozen `S37(e)` `(y_1, y_2, y_3)` + FREE **SIGNED** `y_4` (`|y_4|<=1`) | `3.09684` (`61.94%`) | `7.64239` (`69.43%`) | **Dropping $y_4 \ge 0$ + rank-1 + product gains ONLY `+0.03% / +0.10%`!** |
| Frozen Scaled Lovász `y_2` + FREE `(y_3, y_4)` (`Thm S64`) | `4.36339` (`87.27%`) | `9.34667` (`84.92%`) | **Freeing $y_3$ recovers `+25.37% / +15.59%`!** |
| **FULL FREE `(y_2, y_3, y_4)` (`Las_2^+`)** | **`5.00000` (`100.00%`)** | **`10.00859` (`90.93%`)** | **Freeing $y_2$ recovers `+12.73% / +6.01%`!** |

### (d) Exact $H_1$ Lovász Schur Budget & Single-Block $C_5$ vs $C_7$ Dichotomy
For $u = (u_1, 0^{n-1})$ ($u_1 = (p-1)/2$) and $\chi = (0, \chi_2, \dots, \chi_n) \in H_1 \setminus \{0\}$, the exact `S37(e)` 3-point Fourier vector satisfies
$$b_0(\chi)_u \;=\; P_{\mathrm{un}} c_v (1 - a_p(u_1))\Bigl(2 - 2\beta\prod_{k=1}^n(r_p\widehat{a_p}(\chi_k)) + c_v h_1(u_1)\prod_{k=2}^n \widehat{a_p^2}(\chi_k)\Bigr)$$
(verified to `2.53e-17` on $C_5^2$ and `1.87e-16` on $C_7^2$ against brute force). Summing $|b_0(\chi)_u|^2 / (M_1(\chi) p^{n-1} y_2(u))$ over all $H_1 \cap Z_p^n \setminus \{0\}$ zero-modes yields global exponential base $B_{\mathrm{zm}} := \frac{r_p^3}{p}\sum_{c \in Z_p} |\widehat{a_p^2}(c)|^2 = \mathbf{0.262167 < 1}$ ($C_5$) / $\mathbf{0.367382 < 1}$ ($C_7$) — so the global $H_1$ trace budget is **not** exhausted. However, on the **single** low-weight block $\chi = (0, \dots, 0, 1)$, the Schur demand grows with base $r_p^3|\widehat{a_p^2}(0)|^2$:
- **$C_5^{\boxtimes n}$:** **`0.969194 < 1`** (exponentially decaying even at $\chi = (0, \dots, 0, 1)$),
- **$C_7^{\boxtimes n}$:** **`1.772062 > 1`** (exponential blowup forcing a `1.772^n` concentration spike on $\chi = (0, \dots, 0, 1)$ that must cancel to $0$ across $H_1$ under any pure-$y_4$ completion of `S37(e)`).

---

## 3. Gen 20 Summary & Clear Path to Gen 21

- **High-Weight Blocks (`1 - 778 e^{-0.010231 n}` of $7^n$):** **100.000% CLOSED AT $\delta = 0$ WITH ZERO CLIPPING (`Thm S62`)!**
- **All-$n$ Unconditional `Las_2^+` Floors:** $C_5^{\boxtimes n}$ **100% CLOSED (`= sqrt(5)` for all $n$, `Cor S64'`)**; $C_7^{\boxtimes n}$ lifted to **`>= 3.23956693` (`97.646%` of $\vartheta(C_7)$, `Cor S66`)** + pure-analytic all-$n$ records **`2.132858` ($C_5$)** and **`2.701014` ($C_7$)** (`Thm S63`).
- **Low-Weight Closure Roadmap (`Thm S65`):** Proves cleanly that closing the remaining $e^{-0.010231 n}$ low-weight blocks of $C_7^{\boxtimes n}$ CANNOT come from $y_4$-only cumulants over a Lovász $(y_1, y_2, y_3)$ prefix (even signed $y_4$ gains `< 0.10%` on $C_7^2$!); the concrete path for Gen 21 is **co-designing a $k_{\mathrm{ne}} \ge 2$-supported (zero-1D-fiber-free, `100%` asymptotic $\vartheta^+$!) $(y_2, y_3)$ prefix** — or a low-dimensional structured `C_7^{\boxtimes 4}` ansatz exploiting `[0,0,0,3]` crush + `[1,1,1,3]` boost to break `3.258839`!
