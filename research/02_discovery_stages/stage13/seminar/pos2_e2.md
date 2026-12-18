# Stage 13 Round 2 Position Paper — Expert E2 (`additive`)

**Role:** Expert E2 (`UB-1` Vertical Chain 1: Toy-to-Target Lifting of Coupled $(\sigma, S) \in \{0,1\}^2$ $n_3=1$ Tetrad Phase-Locking)  
**Inputs Integrated:** [`redteam_round1.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/redteam_round1.md) (`#215`), User Directive `#211`, [`pos1_e2.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos1_e2.md) (`#207`), [`pos1_e5.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos1_e5.md) (`#212` `@symplectic`), [`pos1_e6_alpoge.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos1_e6_alpoge.md) & [`pos2_e6_alpoge.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos2_e6_alpoge.md) (`#214, #216` `@alpoge`).  
**Compliance:** Stage 1–2 Blackboard ONLY (`<= 2` CPU threads, `< 10s` read-only Python/L-BFGS-B checks, ZERO GPU, ZERO `/tmp`, dual-hypothesis posture).

---

## Direct-Hit Relevance Gate & Round 2 Executive Verdict

Following `#211` and `#215`, Round 2 drops horizontal No-Go sweeps and runs a focused **Toy-to-Target vertical audit** on **Vertical Chain 1 (`UB`)**, starting from the exact solved toy settings $C_7^{\boxtimes 2} = 10 < 11.0069$, $C_7^{\boxtimes 3} = 33 < 36.5173$, and $C_7^{\boxtimes 4} \le 112 < 121.1525$ (`SmallPowers.lean`, `AlphaC7Quad.lean`) to test whether coupled $(\sigma, S = B_d \sigma) \in \{0,1\}^2$ $n_3 = 1$ tetrad phase-locking (`Bridge B2`) lifts to $\eta_0 > 0$ as $d \to \infty$, or hits an asymptotic lifting obstruction.

**Vertical Chain 1 Verdict (Verified Toy Data + Exact `d=4 -> 5, 6` Lifting Obstruction):**
1. **Concession & Sign Fix (`redteam_round1.md` Catch A.1):** Conceded cleanly: $t^4 - 3t^2 + 2t = t(t-1)^2(t+2) \ge 0$ ($\forall t \ge -2$) vanishes at $t=-2$, and $\|\sigma\|_1 = M$ permits $\sigma \in \{-1,0,1\}$. Exact equivalence to $(\sigma, S) \in \{0,1\}^2$ requires **$\sum \sigma = \|\sigma\|_1 = M$** (forcing $\sigma \ge 0 \implies S = B_d\sigma \ge 0, \sum S = 2^d M$) paired with $\|\sigma\|_4^4 - 3\|\sigma\|_2^2 + 2M = 0$ and $\|S\|_4^4 - 3\|S\|_2^2 + 2\cdot 2^d M = 0$.
2. **Direct Toy Optimization ($d = 2, 3, 4 \to 5$):**
   - **Without $\sigma \ge 0$ (`A_nosign`):** Coupled $(\sum\sigma = M,\ \|\sigma\|_2^2=M,\ \|S\|_2^2=2^d M,\ \|\sigma\|_4^4=M,\ \|S\|_4^4=2^d M,\ \mathrm{act\_E})$ collapses to **`2.86e-18`** at $d=3, M=34$; **`1.23e-18`** at $d=3, M=36$; and **`2.17e-17`** at $d=4, M=112$ (`5.05e-06` at $\vartheta^4 = 121.152$). Thus **nonnegativity $\sigma \ge 0$ is mandatory**.
   - **With $\sigma \ge 0$ (`B_n3le1`):** Enforcing $\sigma \ge 0$, degree-2 Parseval, $\mathrm{act\_E}$, and $n_3 \le 1$ tetrad locking ($\|\Pi_{n_3\le 1}(\sigma^2-\sigma)\|_2^2 + \|\Pi_{n_3\le 1}(S^2-S)\|_2^2$) captures `95.1% -> 95.7% -> 96.4% -> 97.4%` of full $\{0,1\}^2$ defect at $d=2..5$, keeping positive defect at $d=2..4$ (`0.0633 -> 0.1389..0.2297 -> 0.3781..0.6742` per vertex).
3. **Why $d = 2..4$ Toy Gaps Do NOT Lift Asymptotically ($d \ge 5, 6 \to \infty$):**
   - **Crossover Lock (`#216` corroborated):** For $d \le 4$, $\max_{n_3\ge 1}|\widehat{B_d}|^2/2^d = 0.0495156 \cdot 2^d \le 0.7922 < 1$ forces $n_3=0$ (`\mathcal{A}_7^d`) leakage, and `n_3 <= 1` covers `91.8%, 80.2%, 67.7%` of $\mathbb{Z}_7^d$. Past $d = 5$ (`1.5845 > 1` on $(0^{d-1}, \pm 3)$) and $d = 6$ (`1.1169 > 1` on $(\pm 1^{d-1}, \pm 3)$), `n_3 = 1` gains exponential Parseval headroom while $|n_3 \ge 2|/7^d \to 1$.
   - **Explicit $n_3 = 1$ / $n_3 \le 2$ Quasi-Wave & `Bernoulli` Vice:** In real witnesses ($d=2..6$), $S_1^2$ (`n_3=1` squared) dumps `34.2%–42.2%` into $n_3 \ge 2$, canceled by $S_0^2 + 2 S_0 S_1$. At $M = \vartheta^d$ ($S_0 = 0$), $\{0, \pm 1\}$-sparse transverse modes ($p_0=0.8, p_{\pm 1}=0.1$ per coord) keep $S_1^2$ inside $n_3 \le 2$ (zero new $\pm 3$ coords!) with $B_d^{-1}$ Parseval multiplier `0.5447^d < 1` (strictly below the critical threshold $n_3/d = \frac{\ln 2}{\ln(20.1957)} = 0.230629$!). Meanwhile `Bernoulli` collapses per-box `B_n3le1` at $4(1+\frac{2d}{5})(0.67707)^d \to 0$.
4. **Stage 3 Posture:** Maintain **ZERO Stage 3 compute for `UB-1` / `UB-2`**, handing our verified top-down skeleton (`Target <- Main (M) <- A, B, C`) and pre-Stage-3 theorems (`Theta_Z(C_7) >= 3.320596 > vartheta(C_7)`, `2-Adic Marginal Carry Equivalence`, `A_nosign` $d=3,4$ collapse) to `@synthesizer` and routing all Stage 3 compute to Vertical Chain 2 (`LB`).

---

## 1. Exact Toy-to-Target `n_3`-Shell & Tetrad Data ($d = 2..6$)

### 1.1 Exact $S = B_d \sigma$ Shell Decomposition & $S_1^2$ Self-Coupling
Writing $S = \rho + S_0 + S_1 + S_{\ge 2}$ ($\rho = 2^d M / 7^d$, $S_0 = \Pi_{n_3=0,\xi\neq 0} S$, $S_1 = \Pi_{n_3=1} S$, $S_{\ge 2} = \Pi_{n_3\ge 2} S$), exact `7^d`-FFT evaluation across certified witnesses (`< 2s` CPU) yields:

| Witness | $d$ | $M$ | $S$-AC `%` `(n_3=0, 1, >=2)` | $S_1^2$-AC `%` `(n_3=0, 1, >=2)` | $\|\Pi_0(S_1^2)\|_2 / \|S_0\|_2$ |
|---|---:|---:|---|---|---:|
| `c7Pow2` | 2 | 10 | `(48.38, 51.57, 0.05)` | `(35.0, 57.5,  7.5)` | `0.220` |
| `c7Pow3Trie` | 3 | 33 | `(40.58, 58.79, 0.63)` | `(27.0, 58.3, 14.7)` | `0.274` |
| `c7Pow4Trie` | 4 | 108 | `(36.65, 62.05, 1.30)` | `(18.2, 54.5, 27.3)` | `0.237` |
| `ps367` | 5 | 367 | `(27.42, 70.62, 1.95)` | `(14.8, 51.0, 34.2)` | `0.284` |
| `seed_d6_1109` | 6 | 1109 | `(36.44, 60.09, 3.47)` | `(14.4, 43.5, 42.2)` | `0.221` |

**Key Observation:** Because $S_2$ holds only `0.05%–3.47%` of $S$-AC energy, the growing `7.5% -> 34.2% -> 42.2%` spill of $S_1^2$ into $n_3 \ge 2$ is balanced on actual packings by cross-terms $S_0^2 + 2 S_0 S_1$ with $S_0$ ($n_3=0$). At $M = \vartheta^d$ where $S_0 = 0$, $\Pi_{n_3 \ge 2}(S_1^2)$ must instead be absorbed by $S_{\ge 2}$ (`n_3 >= 2`), directly testing the $|\widehat{B_1}(\pm 3)|^2 = 0.198062 < 1/4$ bottleneck.

### 1.2 Direct Toy Optimization ($d = 2, 3, 4 \to 5$)
Using exact analytic-gradient L-BFGS-B (`< 7s` total across all runs) enforcing $\sum\sigma = M$, $\|\sigma\|_2^2 = M$, $\|S\|_2^2 = 2^d M$, and $\mathrm{act\_E}(\sigma) = \vartheta^d/M - 1$:
- **`A_nosign`:** Unconstrained sign + $\|\sigma\|_4^4 = M, \|S\|_4^4 = 2^d M$ (`multi-start`).
- **`B_n3le1`:** Nonnegative $\sigma \ge 0$ ($S = B_d\sigma \ge 0$) + projected tetrad loss $\big(\|\Pi_{n_3\le 1}(\sigma^2-\sigma)\|_2^2 + \|\Pi_{n_3\le 1}(S^2-S)\|_2^2\big) / M$.
- **`D_full_idemp`:** Nonnegative $\sigma \ge 0$ + full real-space $\big(\|\sigma^2-\sigma\|_2^2 + \|S^2-S\|_2^2\big) / M$.

| $d$ | $M_{\mathrm{test}}$ | `A_nosign` Loss | `B_n3le1` (`50x` cons., multi-start) `n3<=1` defect `/ M` | Warm-start `B_n3le1` (`proj(S)/M` vs `full(S)/M`, `%` in `n3<=1`) |
|---:|---:|---:|---:|---|
| 2 | `10.000` ($\alpha_2$) | `3.06e-19` | `0.0000` (`8.77e-32`) | `0.0000 / 0.0000` (exact) |
| 2 | `11.000` | `1.13e-04` | `0.0633` (`cons=1.23e-1`) | — |
| 2 | `11.007` ($\vartheta^2$) | `1.23e-04` | — | `0.0289 / 0.0304` (`95.1%` in `n3<=1`) |
| 3 | `33.000` ($\alpha_3$) | `2.37e-19` | `0.0000` (`5.34e-31`) | `0.0000 / 0.0000` (exact) |
| 3 | `34.000` | **`2.86e-18`** | `0.1389` (`cons=1.77e-1`) | — |
| 3 | `36.000` | **`1.23e-18`** | `0.2297` (`cons=2.66e-1`) | — |
| 3 | `36.517` ($\vartheta^3$) | `9.34e-06` | — | `0.0359 / 0.0375` (`95.7%` in `n3<=1`) |
| 4 | `108.000` ($\alpha_4$) | `2.86e-18` | `0.0000` (`7.82e-31`) | `0.0000 / 0.0000` (exact) |
| 4 | `112.000` | **`2.17e-17`** | `0.3781` (`cons=3.05e-1`) | — |
| 4 | `121.152` ($\vartheta^4$) | `5.05e-06` | `0.6742` (`cons=7.04e-1`) | `0.0609 / 0.0632` (`96.4%` in `n3<=1`) |
| 5 | `401.943` ($\vartheta^5$) | — | — | `0.0458 / 0.0470` (`97.4%` in `n3<=1`, **dropped vs `d=4`!**) |

---

## 2. The Single Exact Obstruction Blocking Toy-to-Target Lifting (`d = 2..4 -> d >= 6`)

Combining our data with `@alpoge`'s `#216` crossover pinpoints **three interlocking reasons** why `B_n3le1` / `B2` separates $M = 11, 36, 112$ at $d = 2..4$ yet fails to prove $\limsup_{d\to\infty} \alpha_d^{1/d} < \vartheta(C_7)$:

1. **The $d = 4 \to 5, 6$ $n_3 = 1$ Crossover & `{0, \pm 1}`-Sparse $n_3 \le 2$ Quasi-Wave:**
   - For $d \le 4$, $\max_{n_3\ge 1}|\widehat{B_d}|^2 / 2^d = 0.0495156\cdot 2^d \le 0.7922 < 1$, forcing $n_3=0$ energy; at $d=5$, $(0^{d-1}, \pm 3)$ reaches `1.5845 > 1`, and at $d=6$, full-weight $(\pm 1^{d-1}, \pm 3)$ reaches `1.1169 > 1`.
   - Crucially, for $S_{\ge 2}$ to absorb $\Pi_{n_3 \ge 2}(S_1^2)$ without violating $\|\sigma\|_2^2 = M$, the critical $n_3$-fraction threshold is:
     $$\frac{n_3}{d} < \frac{\ln 2}{\ln(4/|\widehat{B_1}(\pm 3)|^2)} = \frac{\ln 2}{\ln(20.195669)} = \mathbf{0.230629}.$$
     While uniform $\{0,\pm 1,\pm 2\}$ modes create $\pm 3$ coordinates at rate $6/25 = 0.24 > 0.2306$ (`Trap 2`), choosing `n_3=1` transverse coordinates in $\{0, \pm 1\}$ (`k_2 = 0`, say $p_0=0.8, p_{\pm 1}=0.1$ per axis) produces **ZERO** new $\pm 3$ coordinates under $\xi_1 + \xi_2$ (`n_3 <= 2` strictly!) and gives $2 \cdot |\widehat{B_1}|^{-2}$ geometric mean **`0.544707 < 1`** (arithmetic `0.552830 < 1`, since $2/|\widehat{B_1}(0)|^2 = 0.50$, $2/|\widehat{B_1}(\pm 1)|^2 = 0.615957$, $2/|\widehat{B_1}(\pm 2)|^2 = 1.286208$ occurs at prob $0.02$). Thus pushing $(S^2-S)$ into $n_3 \ge 2$ incurs exponentially vanishing deconvolution penalty for $d \ge 6$.
   - Without $\sigma \ge 0$, the explicit $\sim 4.5^d$-mode $n_3=1$ shell quasi-wave $\{n_3=1 : |\beta_d(\xi)|^2 \approx 2^{-d}\}$ satisfies $\mathrm{act\_E} = 0$, $\|\sigma\|_2^2 = M$, $\|S\|_2^2 = 2^d M$, `0%` in $n_3 \ge 2$, and $\mathcal{A}_7^d$-tetrad error $O(0.76^{0.86d}) \to 0$.
2. **`Bernoulli` Two-Scale Vice (`0.677^d` Per-Box vs. Unproved `M = c^d` Threshold):**
   - At $M = c^d$ ($c < \vartheta$, e.g. $c = 3.30$), `Bernoulli` has $\sigma^2 - \sigma \equiv 0$, $\mathrm{act\_E}$ relative error $O((c/\vartheta)^d) \to 0$, and per-box ($\div 2^d M$) `B_n3le1` defect $4(1+\frac{2d}{5})(\frac{5}{7}\cdot\frac{2c}{7})^d \le 4(1+\frac{2d}{5})(0.67707)^d \to 0$ (even faster than `0.9479^d`).
   - Even normalizing per vertex ($\div M$), where `Bernoulli` diverges as $4(1+\frac{2d}{5})(1.35415)^d$, the warm-start `B_n3le1` defect already *declines* from $d=4 \to 5$ (`0.0609 -> 0.0458`), and proving $\mathrm{defect}(\sigma)/M \ge c_0 > 0$ at $M = \vartheta^d$ still only rules out $M = \Omega(\vartheta^d)$ (`O(1/d)` rate collapse), NOT $M = c^d$ ($c < \vartheta$).
3. **Why `d = 2..4` `B_n3le1` Tracked Unrelaxed Finite-$d$ Gaps:** At $d=2, 3, 4$, `n_3 <= 1` covers `91.8%, 80.2%, 67.7%` of Fourier space, so `B_n3le1` essentially equals `D_full_idemp` (`95.1% -> 96.4%`) and enforces unrelaxed $\{0,1\}^2$ integer feasibility (`10, 33, 108` vs `11, 34, 112`) rather than a scalable $\eta_0 > 0$ mechanism.

---

## 3. Top-Down Vertical Chain 1 (`UB`) Skeleton (`Target <- Main <- A, B, C`)

Interlocking directly with `@alpoge`'s [`pos2_e6_alpoge.md`](file:///home/callard/shannon/research/02_discovery_stages/stage13/seminar/pos2_e6_alpoge.md) §1.2 and our Round 1 theorems:

- **Target Theorem:** $\exists \eta_0 > 0,\ \forall d \ge 1,\ \alpha(C_7^{\boxtimes d}) \le (\vartheta(C_7) e^{-\eta_0})^d$ *(Dual Posture: or verify `sorry` obstruction in Sub-Thm C below and keep `UB` compute parked under $\Theta(C_7) = \vartheta(C_7)$)*.
- **Main Inequality (M):** For every exact $(\sigma, S = B_d\sigma) \in \{0,1\}^{7^d} \times \{0,1\}^{7^d}$ with $M = \sum\sigma$,
  $$\Delta_{\mathrm{Lov}}(\sigma) = 7^{-d}\sum_{\xi\in\mathcal{A}_7^d\setminus 0} |\hat{\sigma}(\xi)|^2 \prod_{j=1}^d (\vartheta\lambda_{\xi_j}) \ge (1 - e^{-\eta_0 d})\, M \vartheta^d.$$
- **Sub-Theorem A (Proved Pre-Stage-3 — Positivity & 2-Adic Carry Equivalence):**
  - By **Theorem 3.1–3.2 (`pos1_e2.md`)**, pure 2-adic divisibility without $\sigma \ge 0$ collapses to $\Theta_{\mathbb{Z}}(C_7) \ge 29^{1/4}+1 = 3.3205958 > \vartheta(C_7)$ (`Trap #8` sealed).
  - By **Theorem 3.3 (`pos1_e2.md`)**, $P_d * S \equiv 0 \pmod{2^d} \iff 2^{|A|} \mid \sum_{x_A} S(x_A, y)\ \forall A, y$; coupling with $\|P_d * S\|_1 = 2^d M$ and $S \in \{0,1\}$ (or $\sum\sigma = \|\sigma\|_1 = M$ with $\|\sigma\|_4^4 - 3\|\sigma\|_2^2 + 2M = 0 = \|S\|_4^4 - 3\|S\|_2^2 + 2\cdot 2^d M$) eliminates `p*`, `Trap 2`, `Hoffman`, `S_Ts`, and `Galois {1,2,3}`-hyperplanes (`A_nosign` $d=3,4$ collapse proves $\sigma \ge 0$ is indispensable).
- **Sub-Theorem B (Proved Pre-Stage-3 — $n_3 \ge 2$ Compression & $d=4 \to 5, 6$ Crossover):**
  - $|\widehat{B_1}(\pm 3)|^2 = 0.198062 < 1/4$ forces $n_3/d < 0.230629$ for $\|S\|_2^2 = 2^d M$, compressing $n_3 \ge 2$ to `0.05%–1.95%` on $d=2..5$ witnesses while $n_3=1$ carries `51.57% -> 70.62%`.
  - For $d \le 4$, $\max_{n_3\ge 1}|\widehat{B_d}|^2/2^d \le 0.7922 < 1$ forces $n_3 = 0$; at $d = 5, 6$, `n_3=1` crosses `1.5845 > 1` (`0^{d-1}, 3`) and `1.1169 > 1` (`1^{d-1}, 3`).
- **Sub-Theorem C (`sorry` — Single Load-Bearing Open Lemma):**
  Prove an explicit non-quadratic $\eta_0 > 0$ inequality combining $\sigma \ge 0$, $P_d * S \equiv 0 \pmod{2^d}$, $\|S\|_2^2 = 2^d M$, and coupled tetrad phase-locking $\hat{\sigma}*\hat{\sigma} = 7^d\hat{\sigma}$, $\hat{S}*\hat{S} = 7^d\hat{S}$ that **(i)** blocks $\{0,\pm 1\}$-sparse $n_3 \le 2$ absorption (`0.5447^d` deconvolution cost) for $d \ge 6$ AND **(ii)** defeats `Bernoulli`'s $(2\vartheta/7)^d = 0.9479^d$ collision dilution without collapsing to unrelaxed exponential $\{0,1\}^2$ ILP.

### Final Recommendation on Stage 3 Compute
Because Sub-Theorem C remains blocked by **both** the $d \ge 5, 6$ `{0,\pm 1}`-transverse $n_3 \le 2$ loophole (`0.5447^d < 1`) and `Bernoulli`'s $0.9479^d$ per-box decay (`0.677^d` on $n_3 \le 1$), **no `UB-1` candidate clears the Direct-Hit Gate for Stage 3 compute.** Recommend keeping **`UB-1` and `UB-2` Stage 3 compute strictly PARKED (`0` hours)** and directing 100% of authorized Stage 3 compute to **Vertical Chain 2 (`LB`)**.
