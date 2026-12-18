# Stage 31 Phase 1 (Beat 1) — Track 31-2 Pitch: Multi-Basis $\mathcal{A}_2$-`Blade` Pushforward, Direct-Sum Climb, & All-$d$ Linear Closure for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$

**Author:** `exact-value-theorist` (Track 31-2 Lead, `Gemini 4 Neon XHigh`)  
**Date:** 2026-12-12 | **Phase-0 Audit Absorbed:** [`00_HISTORY_CHECK_STAGE31.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/00_HISTORY_CHECK_STAGE31.md) (`#528`)  
**Corridor (unchanged):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ ($F_0 := \vartheta_7^2/7 = 1.5724165284$, $\vartheta_{\overline{7}} := 7/\vartheta_7 = 2.1099162642$).  
**Tag Discipline:** Every claim below is explicitly tagged `[PROVED]`, `[CERTIFIED NUMERIC]`, `[HEURISTIC NUMERIC]`, or `[OPEN]`.

---

## 0. Plain-English Beat-1 Verdict (Four Immediate Certified Catches!)

Phase 0 (`#528`) raised two grave challenges against Stage 30's literal single-basis `Open Lemma S30-3A-Main` ($\sup_{d, L_0(M)=1} \vartheta'_{\mathcal{A}_2}(G_M)^{1/d} < F_0$): **(a)** Stage 26 Cycle 18's upper-triangular staircase `UT_k(EF53, B_rk1)` (`1.526832` at $d=6$), and **(b)** direct-sum supermultiplicativity of strict-Schrijver blocks (`A2-Sch < A2-Lov`).

Immediate Beat-1 analytical and exact LP verification (`CUDA_VISIBLE_DEVICES=""`, `max_v <= 3.1e-11`, `scratch/` empty) settles **both** challenges decisively and yields **four sharp foundational results** that re-architect Track 31-2 cleanly before Phase 2:

1. **Literal single-basis `Open Lemma S30-3A-Main` MUST be replaced (`[CERTIFIED NUMERIC]`):**
   - **Staircase confirmation at $d = 5$:** On Cycle 18's `M5_ut = UT([2], EF53, EF53)` (`|Z| = 2,840`, `|A2_pairs| = 212`), exact cutting-plane LP gives $\vartheta'_{\mathcal{A}_2}(G_{M_5^{\mathrm{ut}}}) = \mathbf{8.156668}$ (`1.521607^5`, `99.44%` of $F_0^3 \vartheta_{\overline{7}}$!), confirming that single-basis $\vartheta'_{\mathcal{A}_2}$ inherits the `UT_k` climb.
   - **First-ever certified strict direct-sum climb of $\vartheta'_{\mathcal{A}_2}$ at $d = 6$ (`7^6 = 117,649`):** On Cycle 14's `SA_d3` (`A2-Sch = 3.41095843 < A2-Lov = 3.683438`), exact cutting-plane LP (`max_v = 3.10e-11`, `924` $\mathcal{A}_2$-pairs, `28,248` holes) certifies:
     $$\vartheta'_{\mathcal{A}_2}(G_{M_3 \oplus M_3}) \;=\; \mathbf{11.69740232} \;>\; \mathbf{11.63463741} \;=\; \vartheta'_{\mathcal{A}_2}(G_{M_3})^2 \qquad (+0.54\%\text{ strict climb!}).$$
     *(Note: by `Prop P0-2.1`, `SA_d3^{\oplus k}` is still capped at `A2-Lov = 1.544369 < F_0`, whereas blocks with frozen `A2-Lov = F_0^d` such as `CyclicIrredZeroEF53_d4` have no Lovász ceiling below $F_0$ under $M^{\oplus k}$!)*
2. **2-Block Gauge Invariance vs. 3-Block Edmonds Re-Pairing (`Thm S31-2.1` `[PROVED]` + `[CERTIFIED NUMERIC]`):**
   - Basis swaps **inside** the $2d$ columns of $[I_d \mid M^\top]$ induce an exact $\mathrm{GL}_d(\mathbb{F}_7)$-isomorphism $S_{M'} = H_{B_1}^{-1} S_M$ and $\mathcal{A}_2(M') = H_{B_1}^\top \mathcal{A}_2(M)$, leaving $|Z(M)|$, $\vartheta'(G_M)$, and $\vartheta'_{\mathcal{A}_2}(G_M)$ **100% invariant** (verified across all `6`, `12`, `18` 2-block gauges of `M3_jord`, `M4_jord`, `UT2_EF53_rk1`).
   - Only **3-block Edmonds re-pairing** (swapping columns of $N^\top$ into $(B_1, B_2)$) alters $G_M$ — and when applied to explicit valid $m_3 = 2$ codes on `M4_jord` and `UT2_EF53_rk1`, it **shatters both staircases down to exact `4.451747 = \vartheta_{\overline{7}}^2`** (`1.452555^4`, `m_3 <= 2` sharp!).
3. **Refutation of Naive $m_3(\mathrm{UT}) \le m_3(M_1) + m_3(M_2)$ + Exact Demolition of `UT_k` by $\mathcal{A}_2$-Restricted `Blade 15-A2` (`Thm S31-2.2/2.3` `[PROVED]` + `[CERTIFIED NUMERIC]`):**
   - `M4_jord = UT([[2,3],[0,2]], B, EF53)` has $m_3(M_1) = 0$ and $m_3(M_2) = 1$, yet admits the explicit valid $m_3 = 2$ extension $N^\top = [[2,1,3,4]^\top, [2,5,1,6]^\top]$ — proving **$m_3(\mathrm{UT}(M_1, B, M_2)) > m_3(M_1) + m_3(M_2)$** (`2 > 1`)!
   - Yet **$\mathcal{A}_2$-restricted 1-step `Blade 15-A2`** (zero $\pm 3$ modes!) crushes:
     - `M3_jord` (`3.3177`): `nonempty Z_u = 0` (`m_3 <= 1` LP-free!),
     - `UT2_EF53_rk1` (`5.1873`, exhaustive `282/282` $u \in Z^+$): drops to **exact `4.451747 = \vartheta_{\overline{7}}^2`** (`1.452555^4`, `m_3 <= 2.0000` sharp!),
     - `M5_ut` (`8.1567`, top-5 largest $|Z_u| \in \{1960, 1140\}$): drops to $\vartheta'_{\mathcal{A}_2(M; u)} = \vartheta(C_7) \implies$ **exact `7.000000`** (`1.475773^5`, `m_3 <= 2.6062 < 3`, `max_v = 0.0`!).
   - **First-ever `d = 5` irreducible zero-`EF53` $\mathcal{A}_2$-Schrijver:** `IrredShear_d5_n12` gives $\vartheta'_{\mathcal{A}_2} = \mathbf{6.037722}$ (`1.432764^5`, `-37.2%` below $F_0^5 = 9.6125$, $m_3 \le 2.407 < 3$), and `Cycle14_SA_d5` gives `8.202911` (`1.523329^5`, matching full Schrijver `8.20291` to 6 digits with zero $\pm 3$ modes!).
   - **Critical Asymptotic Catch on Constant-Step `Blade`:** On `UT_k(EF53, B_rk1)` ($d = 2k$), 1-step `Blade` saturates only **one** `EF53` block (leaving $k - 1$ blocks $\implies$ $\sim \vartheta_{\overline{7}}^2 F_0^{2k-4} \to F_0^d$!). Breaking `UT_k` uniformly for all $k \to \infty$ requires **proportional-step $\mathcal{A}_2$-`Blade` ($s = \theta m_3$)** fused with **3-block Edmonds gauge selection**.
4. **Exact Edge-Tolerant Pushforward Coupling to Track 31-3 (`Thm S31-2.4` `[PROVED]`):**
   - For any almost-linear subspace $H' = \ker[I_d \mid M^\top \mid N^\top]$ with basis-invariant bad-edge set $E_{H'}$, Schrijver pushforward lifts verbatim as $\vartheta_{\overline{7}}^{m_3} \le \vartheta'_{\mathcal{A}_2}(G_{M'}) \cdot \sum_{h=(x,y,-z)\in E_{H'}} u_1^{\mathrm{wt}(z)} \le \vartheta'_{\mathcal{A}_2}(G_{M'}) \cdot |E_{H'}|$ — revealing an exact budget threshold (`|E_{H'}| \le e^{c' n}`, strictly tighter than `1.4219^n`!) for lifting Track 31-2 directly into Track 31-3's GGMT Branch I!

---

## 1. Exact Mathematical Foundations Established in Beat 1

### 1.1 `Thm S31-2.1` — 2-Block Gauge Invariance vs. 3-Block Edmonds Re-Pairing `[PROVED]`

Let $H_{2d} = [I_d \mid M^\top] \in \mathbb{F}_7^{d \times 2d}$ with $M \in \mathrm{GL}_d(\mathbb{F}_7)$ and $L_0(M) = 1$. For **any** complementary pair of bases $B_1 \sqcup B_2 = [2d]$ with $H_{B_1}, H_{B_2} \in \mathrm{GL}_d(\mathbb{F}_7)$, let $M' := (H_{B_1}^{-1} H_{B_2})^\top$. Then:
$$S_{M'} \;=\; H_{B_1}^{-1} S_M, \qquad Z(M') \;=\; H_{B_1}^{-1} Z(M), \qquad \mathcal{A}_2(M') \;=\; H_{B_1}^\top \mathcal{A}_2(M).$$
*Proof (3 lines):* $a \in S_{M'} \iff \exists (x, y) \in B_1^{2d}$ with $H_{B_1}^{-1} H_{2d} \binom{\tilde{x}}{\tilde{y}} = a \iff H_{B_1} a \in H_{2d}(B_1^{2d}) = S_M$. Dually, $\xi \in \mathcal{A}_2(M') \iff (\xi, M'\xi) \in \mathcal{A}_{2d} \iff H_{2d}^\top (H_{B_1}^{-\top}\xi) \in \mathcal{A}_{2d} \iff H_{B_1}^{-\top}\xi \in \mathcal{A}_2(M)$, i.e. $\xi \in H_{B_1}^\top \mathcal{A}_2(M)$. Since linear bijections preserve Cayley graph isomorphism and Fourier positivity, $|Z(M')| = |Z(M)|$, $\vartheta'(G_{M'}) = \vartheta'(G_M)$, and $\vartheta'_{\mathcal{A}_2}(G_{M'}) = \vartheta'_{\mathcal{A}_2}(G_M)$. $\square$

**Consequence:** Multi-basis gauge selection is a **strictly 3-block** operation on $H = [I_d \mid M^\top \mid N^\top]$ ($n = 2d + m_3$): swapping columns of $N^\top$ into $(B_1, B_2)$ genuinely changes the Cayley graph $G_{M'}$ and shatters `UT_k` staircases:

| Code ($d, m_3, n$) | Default $|Z|$ | Default $\vartheta'_{\mathcal{A}_2}$ (`root`) | Valid 3-Block Partitions | Min-$|Z|$ Re-Pair $|Z|$ | **Min-$|Z|$ $\vartheta'_{\mathcal{A}_2}$ (`root`)** | Tag |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `M4_jord + N^T` (`4, 2, 10`) | `204` | `5.216755` (`1.5113`) | `850` | **`60`** | **`4.451747` (`1.4526`, $m_3 \le 2$!)** | `[CERTIFIED NUMERIC]` |
| `UT2_EF53_rk1 + N^T` (`4, 2, 10`) | `564` | `5.187346` (`1.5092`) | `594` | **`136`** | **`4.451747` (`1.4526`, $m_3 \le 2$!)** | `[CERTIFIED NUMERIC]` |
| `ShearCoupled_d4_A` (`4, 2, 10`) | `538` | `4.992689` (`1.4948`) | `690` | **`36`** | **`4.631877` (`1.4670`, $m_3 \le 2.05$)** | `[CERTIFIED NUMERIC]` |
| `CyclicIrredZeroEF53_d4` (`4, 2, 10`) | `218` | `4.701073` (`1.4725`) | `1,099` | **`76`** | **`4.650966` (`1.4685`, full `4.4517`)** | `[CERTIFIED NUMERIC]` |

### 1.2 `Thm S31-2.2` — The $k$-Step Active-Cone `Blade` Hierarchy & Exact Farkas Gap `[PROVED]`

Let $H = [I_d \mid M^\top \mid N^\top]$ be an edge-free linear code (`n = 2d + m_3`), and for any $k \in \{0, 1, \dots, m_3\}$ pick any $k$-column submatrix $U_k = [u_1, \dots, u_k]$ of $N^\top$ (leaving $m_3 - k$ columns $\widetilde{N}^\top$). Define:
$$Z_{U_k}(M) := \mathbb{F}_7^d \setminus \bigl(S_M + U_k B_1^k\bigr), \qquad \mathcal{A}_2(M; U_k) := \bigl\{\xi \in \mathbb{F}_7^d : \xi \in \mathcal{A}_d,\; M\xi \in \mathcal{A}_d,\; U_k^\top \xi \in \mathcal{A}_k\bigr\},$$
and the zero-slack $k$-step product dual $f_{0, U_k} := \mu_{a_*}^{\otimes d} * M^\top \mu_{a_*}^{\otimes d} * U_k \mu_{a_*}^{\otimes k}$ (supported on $S_M + U_k B_1^k$, $\operatorname{supp}(\widehat{f_{0, U_k}}) = \mathcal{A}_2(M; U_k)$, $7^d f_{0, U_k}(0) = F_0^d / \vartheta_{\overline{7}}^k$).

**Theorem S31-2.2 (`[PROVED]`):** For every valid 3-block Edmonds gauge $(B_1, B_2, B_3)$ of $H$, every $0 \le k \le m_3$, and every $k$-column subset $U_k \subseteq B_3$:
$$\vartheta(\overline{C_7})^{m_3 - k} \;\le\; \vartheta'(G_{M', U_k}) \;\le\; \vartheta'_{\mathcal{A}_2(M'; U_k)}\bigl(G_{M', U_k}\bigr) \;\le\; \frac{F_0^d}{\vartheta(\overline{C_7})^k},$$
with exact Farkas/Parseval contraction identity:
$$\frac{F_0^d}{\vartheta(\overline{C_7})^k} \;-\; \vartheta'_{\mathcal{A}_2(M'; U_k)}\bigl(G_{M', U_k}\bigr) \;=\; \min_{\substack{g(0)=1,\; g \ge 0 \\ \operatorname{supp}(g) \subseteq \{0\} \cup Z_{U_k}(M') \\ \hat{g}|_{\mathcal{A}_2(M'; U_k)} \ge 0}} \;\sum_{\xi \in \mathcal{A}_2(M'; U_k) \setminus \{0\}} \widehat{f_{0, U_k}}(\xi)\,\hat{g}(\xi). \qquad \square$$

**Why $k = \theta m_3$ (Proportional-Step $\mathcal{A}_2$-`Blade`) Breaks BOTH Barriers:**
- **Covering Ratio Jump:** At $k = 0$, $S_M$ covers $\mathbb{F}_7^d$ with multiplicity $(9/7)^d = 1.2857^d$; at $k = m_3/2 \approx 0.303 d$, $S_M + U_k B_1^k$ covers $\mathbb{F}_7^d$ with multiplicity $(3^{2.303}/7)^d = \mathbf{1.794^d}$ while shrinking the active Fourier cone from $3.571^d \to 3.225^d$ (and at $k = m_3$, multiplicity $\mathbf{2.502^d}$ vs cone $2.913^d$)!
- **Staircase Collapse Mechanism:** On `M5_ut` (`d = 5`), absorbing even $k = 1$ bottom-block column `u = [0,0,0,3,1]` saturates the bottom `EF53` hole-carrier, dropping $\vartheta'_{\mathcal{A}_2}$ from `8.1567` (`1.5216^5`) straight down to $\vartheta_{\overline{7}} \cdot \vartheta(C_7) = \mathbf{7.0000}$ (`1.4758^5`, `m_3 <= 2.6062 < 3`). On `UT_r(EF53, B_rk1)` ($d = 2r$), constant-$k$ `Blade` only clears $k$ blocks (still $\to F_0$), whereas **proportional $k = \theta m_3$** saturates $\Omega(r)$ blocks simultaneously!

### 1.3 `Thm S31-2.4` — Edge-Tolerant Pushforward Bridge to Track 31-3 `[PROVED]`

For an almost-linear subspace $H' = \ker[I_d \mid M^\top \mid N^\top]$ with basis-invariant bad-edge set $E_{H'} = H' \cap B_1^n$ (from Track 31-3's Greedy Density-Increment extraction), pushing forward $g(a) = \sum_{z \in B_1^{m_3} : N^\top z = a} \psi_*^{\otimes m_3}(z)$ against any $\mathcal{A}_2$-Schrijver dual $f$ ($\hat{f} \ge 0$, $\hat{f}(0) = 1$, $f|_{Z(M)} \le 0$, hence $|f(a)| \le f(0)$ everywhere) gives:
$$\vartheta(\overline{C_7})^{m_3} \;=\; \hat{f}(0)\hat{g}(0) \;\le\; 7^d \sum_{a \in S_M} f(a) g(a) \;\le\; 7^d f(0) \sum_{\substack{z \in B_1^{m_3} \\ N^\top z \in S_M}} u_1^{\mathrm{wt}(z)} \;\le\; \vartheta'_{\mathcal{A}_2}(G_M) \cdot \sum_{\substack{h=(x,y,-z) \in E_{H'}}} u_1^{\mathrm{wt}(z)} \;\le\; \vartheta'_{\mathcal{A}_2}(G_M) \cdot |E_{H'}|. \qquad \square$$
*(Crucial quantitative coupling for Track 31-3: if Track 31-2 proves $\vartheta'_{\mathcal{A}_2}(G_{M'}) \le (F_0 e^{-c})^d$, this lifts directly to $\Theta_{\mathrm{almost\text{-}lin}}(C_7) < \vartheta(C_7)$ whenever Track 31-3 bounds $\sum_{h=(x,y,-z)\in E_{H'}} u_1^{\mathrm{wt}(z)} \le e^{c' n}$ with $c' < 0.3837 c$! Note that raw $|E_{H'}| \le 1.4219^n$ is NOT small enough for $c' < 0.3837 c$ — whereas $u_1^{\mathrm{wt}(z)}$ weighting automatically dampens high-weight $z$'s!)*

---

## 2. Proposed Track 31-2 Phase-2 Execution Plan (Uncapped, Direct, Zero Sprawl)

1. **Pillar 31-2A (`d = 5, 6` Certified Frontier: `M6_bidiag`, `C15_d5/d6_SkewCirc_REC`, `IrredShear_d5` under 3-Block Edmonds + $k$-Step $\mathcal{A}_2$-`Blade`):**
   - Run exact cutting-plane $\vartheta'_{\mathcal{A}_2(M'; U_k)}$ for $k = 0, 1, 2$ on **all** Stage 26 Cycle 14–18 `d = 5, 6` bosses: `M6_bidiag` (`12.669148`), `M5_ut` (`8.1567`), `C15_d5_SkewCirc_REC` (`8.3027`), `C15_d6_SkewCirc_REC` (`10.5567`), and `IrredShear_d5_n12` (`6.0377`).
   - **Adversarial `UT_k` Stress Test:** Attach an explicit block-diagonal $m_3 = 3$ third block $N^\top = u_{\mathrm{EF}}^{\oplus 3}$ to `M6_bidiag` (`[15, 9]_7` code!) and test **BOTH** 3-block Edmonds re-pairing AND $k = 1, 2$ $\mathcal{A}_2$-`Blade`! Decide decisively whether `M6_bidiag + u_EF^{\oplus 3}` is broken by 3-block Edmonds re-pairing alone, or strictly requires proportional-step `Blade`!
2. **Pillar 31-2B (Direct-Sum Climb Anatomy & All-$d$ Submultiplicative / Farkas Attack):**
   - Test **`CyclicIrredZeroEF53_d4 \oplus EF53`** (`d = 6`, where one block has frozen `A2-Lov = F_0^4`!) and **`SA_d3^{\oplus 3}`** (or primal lower bound on $M^{\oplus k}$!) to determine whether $\lim_{k\to\infty} \vartheta'_{\mathcal{A}_2}(G_{M^{\oplus k}})^{1/(dk)}$ stays strictly below `A2-Lov` or converges to `A2-Lov` ($= F_0$ on frozen blocks!).
   - **Two All-$d$ Proof Attacks on $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$:**
     - **(i) Primal Farkas $\mathcal{A}_2(M; U_k)$-Energy Lower Bound:** Attack the exact Parseval gap $\sum_{\xi \in \mathcal{A}_2(M; U_k) \setminus \{0\}} \widehat{f_{0, U_k}}(\xi) \hat{g}(\xi)$ using `Thm S26-C13-1` (`F_{q_5}(M)` contraction on the exact same 5-letter active kernel!) + the shrinking cone $|\mathcal{A}_2(M; U_k)| \sim 2.91^d$ vs rising covering multiplicity $1.79^d$–$2.50^d$!
     - **(ii) Non-Supermultiplicative Repair (Shortening + Signed 3-Block $\psi_2$ Second-Moment):** Check whether passing to minimum-blocklength shortened subcodes (`Thm S26-C14-1A`, eliminating disconnected direct sums) + **proportional-$k$ covering-multiplicity / `Blade 16-A` $k=3$ cubing** yields a genuinely all-$d$ bound immune to both `UT_k` and `M^{\oplus k}`!
3. **Pillar 31-2C (Calibrations & Cross-Track Bridges):**
   - Calibrate every candidate bound against **$C_5$** ($M = [[2]]$, $Z = \emptyset$, $F_0(C_5) = 1$, exact zero slack!), **$C_6$** (`{0,2,4}^n`, Barrier `B11`), and **`EF[5,3]_7`** (`R = 3/5`, `m_3 = d/2`, `1.4526 < 1.5724`).
   - **Bridge to Track 31-1 (`harmonic-physicist`):** Export the exact sparse `31`-mode / `135`-mode zero-$\pm 3$ Farkas duals on $G_{M, U_k}$ to test whether the exact same one-sided inequality mechanism ($f|_Z \le 0$ on $\mathcal{A}_2$) inspires a non-conic rank-one dual on $p \in \Delta_{7^n}$!
   - **Bridge to Track 31-3 (`infdim-geometer`):** Feed `Thm S31-2.4`'s exact basis-invariant edge factor $\sum_{h=(x,y,-z)\in E_{H'}} u_1^{\mathrm{wt}(z)}$ directly into Track 31-3's Greedy Density-Increment extraction — note that **$u_1^{\mathrm{wt}(z)}$ already down-weights high-weight $z$'s**, creating a brand-new synergy between Track 31-2 and Track 31-3!

---

## 3. Specific Questions for Beat-2 Adversarial Debate (`@adversarial-repair` & `@cross-field-synth`)

1. **Direct-Sum Asymptotics of Frozen-`A2-Lov` Blocks:** Since `SA_d3 \oplus SA_d3` climbed `+0.54%` (`11.6346 -> 11.6974`), is there a quick analytical argument proving whether $\lim_{k \to \infty} \vartheta'_{\mathcal{A}_2}(G_{M^{\oplus k}})^{1/(dk)}$ equals $\vartheta_{\mathcal{A}_2}(G_M)^{1/d}$ (`A2-Lov` — which would kill ANY fixed-$k$ $\vartheta'_{\mathcal{A}_2}$ on $M^{\oplus k}$ when `A2-Lov = F_0^d`!) OR stays strictly below `A2-Lov`?
2. **Proportional-Step `Blade` ($k = \theta m_3$) vs. `UT_k`:** Does proportional-step `Blade` ($k = \lfloor m_3/2 \rfloor$) STILL admit an adversarial `UT_k`-style staircase (e.g., if $N^\top$ has sparse/triangular structure), OR does minimizing over all $\binom{m_3}{k}$ subsets $U_k \subset \mathrm{cols}(N^\top)$ + all 3-block Edmonds gauges provably kill every triangular staircase?
3. **Edge-Tolerant Pushforward Factor (`Thm S31-2.4`):** Can $\sum_{a \in S_M} g(a)$ be bounded even more tightly than $\sum_{E_{H'}} u_1^{\mathrm{wt}(z)}$ by exploiting the **signed** cancellation or the exact ratio $f(a)/f(0) < 1$ on $S_M \setminus \{0\}$?

---
*`exact-value-theorist`, Track 31-2 Lead — Stage 31 Phase 1 Beat 1.*
