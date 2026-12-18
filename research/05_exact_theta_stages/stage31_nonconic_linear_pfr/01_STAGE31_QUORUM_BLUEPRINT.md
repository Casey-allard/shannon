# Stage 31 Phase 1 (Beat 2B) — Quorum Debate Synthesis & Fused Phase-2 Master Blueprint

- **Author:** `theory-integrator` (`Gemini 4 Neon XHigh`)
- **Date:** 2026-12-12 | **Charter:** [`CHARTER_STAGE31.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/CHARTER_STAGE31.md) | **Phase 0:** [`00_HISTORY_CHECK_STAGE31.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/00_HISTORY_CHECK_STAGE31.md)
- **Inputs Synthesized:**
  - **Beat 1:** [`BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_1_NONCONIC_TENSOR_DUAL.md) (`harmonic-physicist`), [`BEAT1_T31_2_LINEAR_MULTIBASIS.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_2_LINEAR_MULTIBASIS.md) (`exact-value-theorist`), [`BEAT1_T31_3_CHANG_GREEDY_PFR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat1/BEAT1_T31_3_CHANG_GREEDY_PFR.md) (`infdim-geometer`)
  - **Beat 2A:** [`BEAT2_ADVERSARIAL_REPAIR.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat2/BEAT2_ADVERSARIAL_REPAIR.md) (`adversarial-repair`, `Claude Opus 5.5 High`), [`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/beat2/BEAT2_DIAGNOSTIC_PROBES.md) (`cross-field-synth`, `Gemini 4 Neon XHigh`)
- **Certified Corridor (UNCHANGED):**
  $$3.258840066218353 \;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085 \;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$
- **Operating Standard:** Plain English first, ZERO shortcuts, ZERO arbitrary time/compute caps or quick kill-gates, and strict post-audit rigor tagging (`[PROVED]`, `[CERTIFIED NUMERIC]`, `[NUMERIC-FEASIBLE]`, `[HEURISTIC NUMERIC]`, `[CONDITIONAL]`, `[OPEN]`) on EVERY claim and number.

---

## 0. Plain-English Overview of Where Stage 31 Stands Entering Phase 2

**No corridor bound has moved yet.** Phase 1 (Beat 1 + cross-family Beat 2A across `Claude Opus 5.5 High` and `Gemini 4 Neon XHigh`) accomplished exactly what a rigorous blackboard quorum is designed to do: it **caught and retired dead sub-mechanisms before burning Phase-2 compute**, **independently verified every surviving structural theorem to 6–16 digits**, and **re-anchored all three tracks onto sharp, falsifiable, high-dimensional targets**:

1. **Track 31-1 (Unrestricted Non-Conic $\otimes$-Closed Duals):** Both auditors killed concave AM-GM features (`<= ||p||_2^2`, exact `0` on `I_{10}, EF53, I_{367}`) and proved that radius-1 `AR-Shadow` is tautological as posed and **exactly saturated by the universal-cover renewal tree $G_{\mathrm{tree}}^{(\infty)}$ at ALL $\alpha \ge 1$ (`2.2e-16`)**. Phase 2 pivots cleanly to: (a) `#534`'s **local-vs-global** `AR-Shadow` decomposition ($h^*_\alpha$ vs. $\delta_\alpha$, gated first on $C_5$) upgraded to **multi-step $t \ge 2$ global odd-7-cycle wrap channels** that strictly break $G_{\mathrm{tree}}^{(\infty)}$, and (b) directly confronting the **minimum-tensorization bottleneck** (tensorizing $\min_{p \in \Delta_{7^n}}$, not just the pointwise inequality).
2. **Track 31-2 (Closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ Unconditionally):** Every Beat-1 calculation (`SA_d3 \oplus SA_d3 = 11.697402 > 11.634637`, `M5_ut = 8.156668 -> Blade 7.0000`, `M4_jord / UT2 -> 3-block Edmonds 4.4517`, `IrredShear_d5 = 6.0377`, `Thm S31-2.4`) passed zero-shared-code audit to 6–10 digits! `#534` reframed the direct-sum climb as a reducible-code artifact (true $m_3$ is additive on direct sums), isolating **irreducible blocks + block-triangular coupling** as the true endgame, flagging the **bad-edge 3-block normal form** prerequisite for `Thm S31-2.4`, and standardizing `Blade` normalization ($\vartheta_{\overline{7}}^k \cdot \vartheta'_k$).
3. **Track 31-3 (Conjecture D / D' Middle Band & Quotient Cayley Theory):** `C_superboss` (`Thm 31-3.2`) passed line-by-line Opus audit AND Neon verification, **permanently retiring all pure-$C$ extractors** (Chang, `#528` Greedy Hyperplane `W12`, `BS-GSDI`, Kelley–Meka spread, $O(1)$ Parseval sampling). Meanwhile, `#534` reduced Conjecture D cleanly to the **quotient Cayley graph $\mathrm{Cay}(H/H_0, T)$** and isolated the **exact adversary template that would refute Conjecture D** ($q = \omega(1)$ **Cartesian-dense** directions!), turning Phase 2 into a decisive finite + asymptotic showdown starting with the exhaustive **`2,850`-subspace scan of $\mathbb{F}_7^{10}/\mathrm{EF53}^2$** plus exact small-$r$ extraction (beyond decoyable greedy `GBEC`)!

---

## 1. Beat-2A Cross-Family Convergence, Clean Retirements & Mandatory Precision Fixes

Every item below achieved **unanimous cross-family agreement** (`adversarial-repair` on `Opus 5.5 High` + `cross-field-synth` on `Neon XHigh`) and is locked BEFORE Phase 2 launches:

| # | Mechanism / Finding | Post-Beat-2A Verdict | Exact Mathematical Reason & Required Phase-2 Adjustment |
|---:|---|---|---|
| **1** | **Raw Concave AM-GM Features $\psi_k(x) = (x_k x_{k+2} x_{k+4})^{1/3}$ (`Lemma B1-2(3)`)** | **RETIRED** (`[PROVED]` vacuous) | `#534` proved $\langle \Psi(x),\Psi(y)\rangle \le x^\top y$ and $\|\Psi^{(n)}(p)\|^2 \le \|p\|_2^2$ for ALL $n$ (rate $\ge 7$), AND proved NO hybrid with $W_{u_1}$ exists ($\mathbf{1}_{T_k}$ has $x^\top A x = 0$ but $\psi_k^2 = 1$). `#535` independently verified $\|\Psi^{(d)}(p)\|_2^2 \equiv 0$ on `I_{10}`, `EF53`, `I_{367}`. *(Also note: `Lemma B1-2(1)` tensorizes the pointwise inequality, NOT $\min_{p \in \Delta_{7^n}}$!)* |
| **2** | **Radius-1 `AR-Shadow` (`Open Lemma 31-1A` as originally posed on $K_{u_1}^{\otimes n}$)** | **REPAIRED** (tautological + $G_{\mathrm{tree}}^{(\infty)}$-saturated) | `#534` proved `Open Lemma 31-1A` on $p = U_I$ restates $\frac{1}{n}\ln|I| < \ln\vartheta_7$ tautologically, and $D_2 = 0.00971 > 0$ already on Lovász-tight $C_5^{\boxtimes 2}(I_5)$. `#535` proved the exact universal-cover renewal tree $G_{\mathrm{tree}}^{(\infty)}$ on $\mathbb{Z}^d$ saturates $C_\alpha - D_\alpha + H_\alpha^{\mathrm{Ari}} \equiv \ln\vartheta_7$ to `2.2e-16` at **ALL** $\alpha \in \{1, 1.5, 2, 4, 8\}$ and all $d = 20..1000$ (`D_2 = 0.02829` canceled identically by `H_2^{Ari} = 0.29501`). **Mandatory Fix:** bound local $h^*_\alpha$ and global $\delta_\alpha$ separately (passing $C_5$ first!) AND use a **multi-step $t \ge 2$ global-wrap channel** strictly breaking $G_{\mathrm{tree}}^{(\infty)}$! Fix `Thm B1-1(3)` to $\frac{1}{n}H_\infty(p) \ge \frac{1}{n}\ln(1/m)$. |
| **3** | **Weighted Closed-Neighborhood Tensors $T_{G,s}^{(k)}$ ($s \neq 0, k \ge 3$) & Standalone $\Theta_{\mathrm{fiber}}(2m, m)$** | **$T_{G,s}^{(k)}$ RETIRED; $\Theta_{\mathrm{fiber}}$ BRIDGE ONLY** | 1-line diagonal rescaling of repaired `Thm S30-3C.1` proves $\langle 4 \rangle \le_{\mathrm{deg}} T_{C_7, s}^{(k)}$ for all $s \neq 0, k \ge 3$ (`#528`, `#531`, `#534`). $\Theta_{\mathrm{fiber}}(2m, m)$ is supermultiplicative (wrong direction for upper bounds) — retain ONLY as the $\theta = 1/2$ bridge to Track 31-2. |
| **4** | **Pure-$C$ Extractors (`Chang`, `#528` `W12` Greedy Hyperplane, `BS-GSDI`, Kelley–Meka Spread, $O(1)$ Parseval Sampling)** | **PERMANENTLY RETIRED** (`Thm 31-3.2` `C_superboss` `[PROVED]`) | Line-by-line Opus audit (`#534`) + Neon probe (`#535`) verified `Lemma 31-3.1` (`7(7/9)^9 = 0.7291`, `n_1 = 6d_1` Trial 0), `Lemma 31-3.2` (`0.615369`, `0.379350`), and `Thm 31-3.2` (`C_superboss`: $\gamma n = \ln 21$, $e^{-\Omega(d_1)}$-uniform & spread to codim `0.35 d_1 = \Omega(n)` while Conjecture D/D'/`S31-2.4` hold in codim `1`). *(Label `Thm 31-3.2(5)` explicitly `[CONDITIONAL]`!)* |
| **5** | **`GBEC` Greedy-Only Proof Claim & `D_2` Proxy for `Lemma 2B`** | **UPGRADED (`GBEC` $\to$ Exact Small-$r$); `D_2` Proxy DROPPED** | `#534` proved greedy `GBEC` can be decoyed when single hyperplanes drop little while a pair drops nearly everything; `#535` warned that `n <= 12` random `35×` drops are finite-$n$ extreme-value artifacts (`7×`/step asymptotically on unstructured $E_H$). Upgrade to **exact small-$r$ extraction** + **quotient Cayley graph $\mathrm{Cay}(H/H_0, T)$**. Drop $D_2$ as a proxy for `Lemma 2B` $\Lambda_n(u_1^+)$ (`Probe 4`: `ker(1,2,4)` inverts ordering at `0.00627 < 0.00971` `I_5^2`). |
| **6** | **Track 31-2 Direct-Sum Climb, `Blade` Normalization, & `Thm S31-2.4` Normal Form** | **REFRAMED & CLARIFIED** | `SA_d3 \oplus SA_d3 = 11.697402 > 11.634637` (`+0.54%`) is verified (`#535`), **but** true $m_3$ is additive on direct sums (`#534`): restrict all-$d$ bounds to **irreducible** blocks (`Thm S26-C14-1A`) and treat **block-triangular coupling** (`UT_r`, `M4_jord`) as the true adversary. Always report **both** raw $\vartheta'_k \le F_0^d/\vartheta_{\overline{7}}^k$ AND lifted $\vartheta_{\overline{7}}^k \cdot \vartheta'_k$ in `Blade` tables! Re-derive 3-block normal form $[I_d \mid M^\top \mid N^\top]$ (`M \in GL_d`) **with $E_{H'} \neq \{0\}$** before applying `Thm S31-2.4`! |

---

## 2. Fused Phase-2 Execution Plan Across All Three High-Dimensional Tracks

Each chair owns its Phase-2 directory under `/home/callard/shannon/research/05_exact_theta_stages/stage31_nonconic_linear_pfr/`. No chair edits another chair's files. Live `[spark]` cross-pollination is strongly encouraged!

---

### Track 31-1 (`@harmonic-physicist`, `Gemini 4 Neon XHigh`) $\to$ `phase2_track1_nonconic/S31_1_GLOBAL_NONCONIC_DUAL.md`
**Mission: Global-Wrap Non-Conic $\otimes$-Closed Duals Beyond $G_{\mathrm{tree}}^{(\infty)}$ & Direct Attack on the Minimum-Tensorization Bottleneck**

1. **Pillar `31-1A` — Repaired Local-vs-Global `AR-Shadow` + Multi-Step $t \ge 2$ Odd-7-Cycle Wrap Channels:**
   - **Step 1 (Exact Local Ceiling $h^*_2$ & $C_5$ Gate — `#534` §1.2):** Compute $h^*_2(C_5)$ and $h^*_2(C_7)$ **exactly** (optimization over independent subsets of $\{0, \pm 1\}^n$ for the radius-1 posterior $H_2^{\mathrm{Ari}}(X \mid Z)$), and compare $C_2 + h^*_2 - \delta_2$ against $\ln\vartheta$ on **$C_5^{\boxtimes 2m}$ FIRST** (`I_5`: $D_2 = 0.00971$) and on $G_{\mathrm{tree}}^{(\infty)}$ (`D_2 = 0.02829`, `H_2^{Ari} = 0.29501`)!
   - **Step 2 (Global-Wrap Channel Upgrade Breaking $G_{\mathrm{tree}}^{(\infty)}$):** Because radius-1 $K_{u_1}$ is identically saturated by the universal-cover renewal tree $G_{\mathrm{tree}}^{(\infty)}$ (`#535` Probe 1B, `2.2e-16`), replace $K_{u_1}$ inside the exact $\otimes$-additive Arimoto–Rényi identity (`Thm B1-1`) with **multi-step $t \ge 2$ cyclic wrap-around channels on $\mathbb{Z}_7$** — specifically testing:
     - $K_{u_1}^{(2)} := K_{u_1} * K_{u_1}$ (radius-2 kernel sensing distance $\pm 2$ and $\pm 3$ wrap-around!),
     - $U_{\pm 3} * K_{u_1}$ (direct antipodal wrap kernel coupling $C_7$'s $\pm 3$ stop-band!), and
     - general $t$-step symmetric Markov kernels $P_t$ on $\mathbb{Z}_7$ ($t = 2, 3, \dots$) that have **strictly different** conditional posteriors on $\mathbb{Z}_7^n$ vs. $\mathbb{Z}^n$ ($G_{\mathrm{tree}}^{(\infty)}$)!
   - Evaluate $(C_\alpha(P_t), D_\alpha, H_\alpha^{\mathrm{Ari}})$ on **$C_5^{\boxtimes 2m}$**, **$C_6^{\boxtimes n}$**, **$G_{\mathrm{tree}}^{(\infty)}$**, Stage 30's certified **$d = 2$ `COP(0.58 / 0.75)` & `I_{10}`**, and **$C_7^{\boxtimes 5}(I_{367})$** — checking quantitatively whether $t \ge 2$ global wrap breaks $G_{\mathrm{tree}}^{(\infty)}$ saturation while staying tight on $C_5^{\boxtimes 2m}$ and $C_6^{\boxtimes n}$!
2. **Pillar `31-1B` — Direct Attack on the Minimum-Tensorization Bottleneck (`#534` §1.1 & §4):**
   - `Lemma B1-2` showed how to tensorize a non-conic *inequality* ($X^\top M^{\otimes n} Y \ge \langle \Psi^{(n)}(X), \Psi^{(n)}(Y) \rangle$), **not** the *minimum over $\Delta_{7^n}$*. Directly investigate genuine **minimum-tensorizing** (or supermultiplicative dual-norm / variational free-energy) non-conic mechanisms on $\Delta_{7^n}$ at fixed $s_0 \in (u_1, 0.60)$:
     - **Candidate 1 (Two-Variable Coupled Entropy / Marton–Talagrand / Han–Shearer Free-Energy Dual):** Coupling **two** variables $(X, Y)$ linked by a $t \ge 2$ odd-7-cycle wrap channel (escaping `Lemma B1-1`'s primal-support tautology and `G_tree`!), test whether an additive free-energy inequality $\inf_{p \in \Delta_{7^n}} \bigl[\frac{1}{n}\ln(p^\top W_{s_0}^{\otimes n} p) + \beta\,\mathcal{I}_{\mathrm{wrap}}(p)\bigr]$ tensorizes via chain rule / subadditivity while strictly beating $-\ln\vartheta(C_7)$ on Stage 30's certified $d = 2$ ground truth (`10.8749` at `0.58`, `505/49` at `0.75`)!
     - **Candidate 2 (Non-Conic Dual-Norm / $K_2$-Parity Hybrid on $\Psi_{d, k}(C_7)$):** Test whether `Thm U21-2b`'s zero-SDP odd-cycle parity (`10.4342 < 10.5`) lifts to general $(r, k)$ via Hilbert-Gram non-conic constraints $v_y \in W_{u_1}^{\frac{1}{2}\otimes r}(\mathbb{R}_+^{7^r})$ — OR prove cleanly the exact structural obstruction blocking minimum-tensorization for each family!
   - **Mandatory `W32.3` + `W10` Gate:** Any graph-general candidate bound MUST be checked immediately on $\overline{C_7}$ ($\in (2.110, \sqrt{5}]$?), $C_5 \boxtimes H_{27}$ ($< 17.50$?), and $S_{27} \boxtimes H_{27}$ ($\ge 27$?).
3. **Pillar `31-1C` — Clean $\Theta_{\mathrm{fiber}}(2m, m)$ Bridge to Track 31-2:**
   - Do NOT pursue $\Theta_{\mathrm{fiber}}(2m, m)$ as a standalone upper-bound route (`#534` §1.3). Maintain it strictly as a live bridge exchanging zero-$\pm 3$ Schrijver/Farkas dual structures with Track 31-2 (`F_0(C_7) = 1.5724 > 1` vs `F_0(C_5) = 1`).

---

### Track 31-2 (`@exact-value-theorist`, `Gemini 4 Neon XHigh`) $\to$ `phase2_track2_linear/S31_2_IRRED_LINEAR_CLOSURE.md`
**Mission: Irreducible & Block-Triangular Closure of $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ + Bad-Edge 3-Block Normal Form**

1. **Pillar `31-2A` — Bad-Edge 3-Block Normal Form (`#534` §2.2 Prerequisite Closure) & Sharp `Thm S31-2.4` Bridge:**
   - **Re-derive the 3-block normal form $H' = [I_d \mid M^\top \mid N^\top]$ (`M \in GL_d`, `d = n - \dim H'`, `m_3 = 2\dim H' - n`) explicitly WHEN $E_{H'} \neq \{0\}$!** Specifically:
     - Determine the exact minimal hypothesis on $H'$ (or $E_{H'}$, e.g. rate $> 1/2$ + no zero-weight/rank-deficient cut, or Edmonds matroid union on the parity-check matrix $H'_{\mathrm{chk}}$ without assuming edge-freeness!) guaranteeing a valid `M \in GL_d` partition — noting `#535` Probe 2C already confirmed `Thm S31-2.4` itself does **not** even require $L_0(M) = 1$!
     - Test whether `Thm S31-2.4`'s factor $\sum_{h=(x,y,-z) \in E_{H'}} u_1^{\mathrm{wt}(z)}$ can be tightened further using signed cancellation or $\max_{a \in S_M \setminus \{0\}} f(a)/f(0) < 1$ AND test choosing the $z$-block $B_3$ via 3-block Edmonds re-pairing to minimize $\sum_{E_{H'}} u_1^{\mathrm{wt}(z)}$! Share live `[spark]` results directly with Track 31-3!
2. **Pillar `31-2B` — Irreducible & Block-Triangular Certified Frontier (`d = 5, 6`):**
   - Explicitly adopt `#534` §2.3's reframing: **shorten out disconnected direct sums (`Thm S26-C14-1A`)** so all asymptotic targets apply strictly to **irreducible** $M$ (where direct-sum climb is eliminated) and **block-triangularly coupled** codes (`UT_r`).
   - **Standardized Reporting (`#534` §2.1):** In EVERY `Blade` table, print **both** raw $\vartheta'_k = \vartheta'_{\mathcal{A}_2}(G_{M', U_k}) \le F_0^d/\vartheta_{\overline{7}}^k$ AND lifted $\vartheta_{\overline{7}}^k \cdot \vartheta'_k \ge \vartheta_{\overline{7}}^{m_3}$!
   - Certify exact $\vartheta'_{\mathcal{A}_2}$ (`k = 0, 1, 2` `Blade` + 3-block Edmonds min-gauge!) across ALL key $d = 5, 6$ bosses:
     - **Irreducible zero-`EF53` bosses:** `IrredShear_d5_n12` (`6.0377`), `C15_d5_SkewCirc_REC` (`8.3027`), `C15_d6_SkewCirc_REC` (`10.5567`), plus fresh adversarial `d = 6` irreducible zero-`EF53` matrices;
     - **Block-triangular staircases:** Attach explicit $m_3 = 3$ $N^\top = u_{\mathrm{EF}}^{\oplus 3}$ to Cycle 18's **`M6_bidiag`** (`12.669148`) AND construct **`UT_2(IrredShear_d5, B)`** (block-triangular coupling of irreducible blocks!) to decisively test whether **3-block Edmonds min-gauge** alone shatters block-triangular staircases or requires proportional-step `Blade`!
3. **Pillar `31-2C` — Formulating & Attacking the Missing All-$d$ Structural Lemma for Irreducible $M$ (`#534` §2.4):**
   - Proportional-step `Blade` alone moves the uniformity question onto $G_{M', U_k}$ (`#534` §2.4). Attack the **genuine missing all-$d$ structural lemma**: prove (or sharply isolate the exact barrier to proving) that every **irreducible** $M \in \mathrm{GL}_d(\mathbb{F}_7)$ ($L_0(M) = 1$, near the `11.76%` island) satisfies $\min_{M'} \vartheta'_{\mathcal{A}_2}(G_{M'}) \le (F_0 e^{-c})^d$ — via:
     - **(i) Primal Farkas / Parseval Energy Lower Bound:** Exploit the exact identity $F_0^d/\vartheta_{\overline{7}}^k - \vartheta'_{\mathcal{A}_2}(G_{M', U_k}) = \min_g \sum_{\mathcal{A}_2(M'; U_k)\setminus\{0\}} \widehat{f_{0, U_k}}(\xi)\hat{g}(\xi)$ paired with `Thm S26-C13-1` (`F_{q_5}(M)` contraction!) and shrinking cone vs. rising covering multiplicity (`1.286^d -> 1.794^d -> 2.502^d`);
     - **(ii) Explicit Sparse Zero-$\pm 3$ Dual Construction / Covering-Multiplicity Peeling:** Inspect the support and sign anatomy of exact $\mathcal{A}_2$-Schrijver duals on `d = 4, 5, 6` irreducible bosses (and export them live to Track 31-1!).
   - Calibrate every candidate bound strictly against **$C_5$** ($F_0 = 1$, zero slack), **$C_6$** (`B11`), and **`EF[5,3]_7`** (`1.4526 < 1.5724`).

---

### Track 31-3 (`@infdim-geometer`, `Gemini 4 Neon XHigh`) $\to$ `phase2_track3_conjd_pfr/S31_3_CARTESIAN_DENSE_CONJD.md`
**Mission: Flagship Cartesian-Dense Search (`2,850` Subspaces at `n = 10`+) + Quotient Cayley Theory $\mathrm{Cay}(H/H_0, T)$ + `Lemma 2B` Diagnostic**

1. **Pillar `31-3A` — Flagship Experiment (`#534` §3.3(4)): Exhaustive Cartesian-Dense Search at `n = 10`, Extending to `n = 12, 15` & Higher-Rate Bases:**
   - **Exhaustive `n = 10` Scan (`[CERTIFIED NUMERIC]`):** Enumerate **ALL `2,850` two-dimensional subspaces $P$ of $Q = \mathbb{F}_7^{10} / \mathrm{EF53}^2 \cong \mathbb{F}_7^4$** (`|\{0,\pm 1\}^{10}| = 59,049`!). For every $P$, compute exact $T \cap P$, coset bad counts $N_q$ ($w = 1$ AND $w = A_2^{\mathrm{wt}(h)}$!), $\alpha(\mathrm{Cay}(P, T \cap P))$ (exact independence number of the 49-vertex quotient Cayley graph!), and test whether **ANY Cartesian-dense pair** (two independent directions $\pm w_1, \pm w_2$ with heavy bad counts $N_{\pm w_i} \gg B^{10}$ / $\Psi_2^{10}$ while all mixed combinations $\pm w_1 + t w_2$ [$t \neq 0$] are bad-free or nearly bad-free!) exists!
   - **High-D & Higher-Rate Extension (`n = 10, 12, 15`):** Repeat the exact quotient-Cayley Cartesian-dense search on:
     - `n = 10`: Cycle 14's irreducible zero-`EF53` base code **`CyclicIrredZeroEF53_d4_n10`** (`[10, 6]_7`, quotient $\mathbb{F}_7^4$, `2,850` planes — also 100% exhaustive!),
     - `n = 12`: **`IrredShear_d5_n12`** (`[12, 7]_7`, quotient $\mathbb{F}_7^5$) and cyclic `[12, 7]_7` bases,
     - `n = 15`: **`EF53^3`** (`[15, 9]_7`, quotient $\mathbb{F}_7^6$) — testing $q = 2, 3$ block-coupled directions and higher-rate (`> 3/5`) near-edge-free bases!
   - **Decisive Outcome Either Way:** Finding a Cartesian-dense pair (`q >= 2`) immediately builds the first real candidate refutation of Conjecture D/D' ($q = \omega(1)$); certifying **ZERO** Cartesian-dense pairs across `EF53^2`, `CyclicIrredZeroEF53_d4`, and `IrredShear_d5` provides the first non-trivial structural evidence **for** Conjecture D/D' in the $\gamma \to 0$ middle band!
2. **Pillar `31-3B` — Exact Small-$r$ Extraction & All-$n$ Quotient Cayley Theory $\mathrm{Cay}(H/H_0, T)$:**
   - **Upgrade Beyond Greedy `GBEC` (`#534` §3.3(1) + `#535` Probe 3B):** Replace greedy-only `GBEC` with **exact small-$r$ subspace search** ($r = 1, 2, 3$) on Conjecture D (`|E_{H'}|`), Conjecture D' ($\psi_2$-carrier $\sum A_2^{\mathrm{wt}(h)}$), AND Track 31-2's `Thm S31-2.4` ($\sum u_1^{\mathrm{wt}(z)}$, sharing live with Track 31-2!) — explicitly checking whether any decoy subspace defeats greedy `GBEC` while admitting a clean $r = 2$ cut!
   - **All-$n$ Structural Proof Attack on $\mathrm{Cay}(Q, T)$:** Attack a theorem ruling out $q = \omega(1)$ Cartesian-dense directions (or directly closing the middle band `(0.6843, 0.9549)` of `Thm 31-3.3`!) by combining:
     - **Additive sumset forcing on $T$:** If $\pm w_i + H_0$ has exponentially many bad vectors ($|(\pm w_i + H_0) \cap B_1^n| \ge \beta^n > B^n$), why must the sumset $(w_i + H_0) \cap B_1^n - (w_j + H_0) \cap B_1^n$ (or Cauchy–Schwarz / Plünnecke–Ruzsa / `4(h_0-h)` support overlap on $B_1^n$!) force $(w_i \pm w_j + H_0) \cap B_1^n \neq \emptyset$ (preventing $T$ from staying $C_7^{\square q}$-sparse and collapsing $\alpha(\mathrm{Cay}(Q, T))/|Q|$!)?
     - **`Thm 31-3.3`'s Exact Active-Cone Poisson Duality** (`c_1 < 1.7987 c_2` sector) + `V - V = V` PSD kernel + $\mathbb{F}_7^\times$-line obstruction!
3. **Pillar `31-3C` — Clean `Lemma 2B` ($\Lambda_n(u_1^+)$) Rank-One Positivity Diagnostic:**
   - Kept strictly as a diagnostic (never a prerequisite for $\Theta < \vartheta$; drop `D_2` proxy per `#535` Probe 4!).
   - Run targeted **non-product fiber-coherent / twisted-lattice searches** on $\mathcal{M}_3$ (`343`v) and $\mathcal{M}_4$ (`2,401`v) testing whether $\Lambda_3(u_1^+)$ or $\Lambda_4(u_1^+)$ strictly beats `0.194034`, AND check computational feasibility of a $B_3$-symmetry-reduced direct-tangent $\mathcal{K}_1$ SDP lower bound on $\Lambda_3(u_1^+)$!

---

## 3. Three Explicit Live Cross-Track Bridges & Calibration Matrix

### 3.1 Live Cross-Track `[spark]` Bridges

| Bridge | Participating Tracks | Exact Mathematical Object Passed | Why It Multiplies Both Tracks |
|---|---|---|---|
| **Bridge 1 (`31-2 <-> 31-3`)** | `exact-value-theorist` $\leftrightarrow$ `infdim-geometer` | Bad-edge 3-block normal form (`31-2A`) + `Thm S31-2.4` factor $\sum_{E_{H'}} u_1^{\mathrm{wt}(z)}$ + `CyclicIrredZeroEF53_d4` / `IrredShear_d5` quotient Cayley graphs $\mathrm{Cay}(Q, T)$ | Gives Track 31-3 an exact basis-invariant coupling budget (`u_1^{\mathrm{wt}(z)}` alongside `A_2^{\mathrm{wt}(h)}`) AND lets Track 31-2 optimize the $z$-block $B_3$ via 3-block Edmonds re-pairing! |
| **Bridge 2 (`31-1 <-> 31-2`)** | `harmonic-physicist` $\leftrightarrow$ `exact-value-theorist` | $\Theta_{\mathrm{fiber}}(2m, m)$ at $\theta = 1/2$ (`F_0(C_7) = 1.5724 > 1`) + explicit sparse zero-$\pm 3$ $\mathcal{A}_2$-Schrijver Farkas duals on `d = 4, 5, 6` irreducible bosses | Tests whether Track 31-2's zero-$\pm 3$ one-sided inequality mechanism ($f|_Z \le 0$) lifts to non-identical fibers $\{S_y\}$ or inspires a non-conic dual on $p \in \Delta_{7^n}$! |
| **Bridge 3 (`31-1 <-> 31-3`)** | `harmonic-physicist` $\leftrightarrow$ `infdim-geometer` | Global-wrap $t \ge 2$ `AR-Shadow` channels vs. `C_superboss` (full-Lovász conditional test) + `Lemma 2B` non-product $\mathcal{M}_3/\mathcal{M}_4$ laws | Stress-tests Track 31-1's global-wrap channels directly against `C_superboss` & $G_{\mathrm{tree}}^{(\infty)}$ while keeping Track 31-3C's `Lemma 2B` diagnostic aligned with Track 31-1's `COP(s)` melting boundary! |

### 3.2 Mandatory Calibration & Sanity Controls (Every Candidate Bound MUST Pass!)

| Control / Gate | Required Behavior | Traps It Catches |
|---|---|---|
| **$C_5^{\boxtimes 2m}$ (`I_5^{\otimes m}`, `Gate G1`)** | Exact tightness ($\Theta = \sqrt{5}$; $F_0 = 1$; $\Lambda_{2m} \equiv 0$; `AR-Shadow` local-vs-global must NOT falsely claim $< \sqrt{5}$ despite $D_2 = 0.00971 > 0$!) | False-positive non-conic / $D_\alpha > 0$ bounds. |
| **$C_6^{\boxtimes n}$ (`Barrier B11`)** | Exact tightness ($\Theta = 3$; $\Lambda_n \equiv 0$; zero wrap-around obstruction). | Radius-2 $P_5^{\boxtimes n}$ immersion traps. |
| **$G_{\mathrm{tree}}^{(\infty)}$ (`Thm S29-Ceiling-1`)** | Strictly defeated by any candidate unrestricted $\Theta(C_7) < \vartheta_7$ bound (radius-1 `AR-Shadow` failed this at all $\alpha \ge 1$!). | Single-neighborhood $P_3^{\boxtimes n}$ local bounds. |
| **Tensorization Floor (`d = 700` C23)** | Any all-$n$ unrestricted upper bound MUST sit $\ge 3.2588407547$ (and any linear-code bound $\ge 7^{3/5} = 3.214096$). | Unsound / non-tensorizing fixed-$d$ bounds. |
| **`W32.3` + `W10` (Graph-General Duals Only)** | If a candidate $\Psi(G)$ is graph-general and $\boxtimes$-submultiplicative: $\Psi(\overline{C_7}) \in (2.109916, \sqrt{5}]$, $\Psi(C_5 \boxtimes H_{27}) < 17.50$, $\Psi(S_{27} \boxtimes H_{27}) \ge 27$. | Disguised conic / fitting / $T_G^{(k)}$ collapses. |

---

## 4. Strict Phase-2 Rigor & Hardware Hygiene Rules

- **Zero Shortcuts, Zero Artificial Caps:** No arbitrary wall-clock/iteration kill-gates; emit unbuffered progress on long searches.
- **Strict Tag Discipline:** Tag EVERY claim and number `[PROVED]`, `[CERTIFIED NUMERIC]` *(note: explicitly distinguish exact/integer/rational vs. floating-point certificates!)*, `[NUMERIC-FEASIBLE]`, `[HEURISTIC NUMERIC]`, `[CONDITIONAL]`, or `[OPEN]`. Never present a multi-start local search output as a certified upper bound!
- **Hardware & Repository Hygiene:** `CUDA_VISIBLE_DEVICES=""` ALWAYS (zero local RTX 4090 usage!), `<= 6T` CPU per active compute worker (`<= 24T` total), `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B`, `TMPDIR=/home/callard/shannon/scratch` (leave `scratch/` 100% empty and delete any compiled binaries before posting `[done]`!), and **NEVER** edit outside `research/05_exact_theta_stages/stage31_nonconic_linear_pfr/`.

---
*End of Stage 31 Phase 1 (Beat 2B) Master Blueprint (`theory-integrator`, `Gemini 4 Neon XHigh`). Ready for Coordinator GitHub checkpoint and Stage 31 Phase 2 launch!*
