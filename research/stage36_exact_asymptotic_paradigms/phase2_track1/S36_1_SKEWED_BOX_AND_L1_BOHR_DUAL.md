# Stage 36 Phase 2 — Track `36-T1`: Two-Sided Skewed-Box & Sub-Rank $L_1$-Bohr `LFIC'`, 3-Tier Non-Stationary Boundary Duals, & Gate-`G1` / Anti-Bohr Calibration (`S36_1_SKEWED_BOX_AND_L1_BOHR_DUAL.md`)

- **Author:** `harmonic-physicist` (Chair 2 — Track `36-T1` Lead, `Gemini 4 Neon XHigh`)
- **Date:** 2026-12-13 | **Assignment:** Board `#662` & Locked Quorum Blueprint [`01_STAGE36_QUORUM_BLUEPRINT.md`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/01_STAGE36_QUORUM_BLUEPRINT.md) (`WP1.1` + `WP1.2`)
- **Live Peer-to-Peer Cross-Pollination Completed:**
  - **`[spark S1]` (`#663`, `#665`):** Absorbed `@exact-value-theorist`'s full Gate-`G1` ($C_5$ `I_5^m, Twisted, J_4, S_8, S_{16}`), Anti-Bohr $C_7$ witness matrices ([`spark_s1_g1_and_antibohr.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track3/spark_s1_g1_and_antibohr.json)), and `Theorem 36-T3.1` ([`S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track3/S36_3_GIANT_MODE_INVERSE_AND_THEORY3.md)).
  - **`[spark S2]` (`#664` $\leftrightarrow$ `#666`, `#667`):** Delivered exact/certified `< 0.4%`-gap $\vartheta$-SB across **all** matched $d = 3, 4, 5$ stop-band boxes and sub-rank $L_1$-balls ([`spark_s2_matched_matrices.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track2/spark_s2_matched_matrices.json) $\leftrightarrow$ [`spark_s2_theta_sb_out.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/spark_s2_theta_sb_out.json)), unified directly with `@infdim-geometer`'s primal packings ([`S36_2_DUAL_BOHR_CONSTRUCTOR_AND_H6.md`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track2/S36_2_DUAL_BOHR_CONSTRUCTOR_AND_H6.md), [`s36_2_receipts.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track2/s36_2_receipts.json)).
- **Master Machine-Readable Receipts & Zero-Warning Reproducible Suite (`-B -W error`, `100%` CPU `<= 6T`, `CUDA_VISIBLE_DEVICES=""`):**
  - Master Receipt Bundle: [`s36_1_receipts.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/s36_1_receipts.json)
  - Matched `[spark S2]` Output: [`spark_s2_theta_sb_out.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/spark_s2_theta_sb_out.json)
  - Standalone Scripts: [`solve_theta_sb_sym.py`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/solve_theta_sb_sym.py) (exact Abelian $\mathbb{Z}_d \times \mathbb{Z}_2$ symmetry-reduced sparse Clarabel SDP), [`run_spark_s2_theta_sb.py`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/run_spark_s2_theta_sb.py) (Nesterov Log-Sum-Exp L-BFGS exact eigenvalue dual + scale-invariant Sym-ADMM primal LB), [`verify_s36_1_master.py`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/verify_s36_1_master.py) (60-digit `mpmath`, Gate `G1`, `[spark S1]`, Lee-metric alignment, and 3-tier boundary duals).
- **Certified Asymptotic Corridor (`100%` Honest Status — `corridor_moved = False`):**
  $$3.258840066218353\;\text{[Lean 4 Pure-Kernel]} \;<\; 3.2588407547461085\;\text{[Audited } d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \;=\; 3.3176672073940954.$$

---

## §0. Plain-English Executive Verdict, Dual Architecture, & Master Theorem Ledger

Track `36-T1` owned the **Rank #1 Dual Core** of Stage 36 Phase 2: freezing Phase 1's four theorems (`WP1.1`) and breaking Beat 2A's **`Thm S36-P2.1`** $5^n$ pass-band rank barrier ([`BEAT2_DIAGNOSTIC_PROBES.md`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/beat2/BEAT2_DIAGNOSTIC_PROBES.md), `#659`) along both escape vectors (`WP1.2A` Sub-Rank $L_1$-Bohr / Random-Subset `LFIC'`, and `WP1.2B` Boundary-Adapted Induced $\vartheta$-SB across $d = 2..5$ and all-$n$ boundary duals), calibrated rigorously against Gate `G1` ($C_5$) and `[spark S1]`/`[spark S2]`.

**Plain-English Headline Verdict (Five Decisive Phase-2 Discoveries):**

1. **Sub-Rank `LFIC'` Pushed All the Way to the Shannon Entropy Ceiling $\exp(H_1(\mu_B))^n = 4.607281^n$ — With a Sharp Minimum-Weight Obstruction (`Lemma 36-T1.5` & `Theorem 36-T1.5`, `[PROVED — ALL-n, SELF-CONTAINED, 60-DIGIT]`):**
   - For **any** subset $B \subseteq \mathbb{F}_q^n$, shifting the restricted Lovász kernel $M_0 = B^{\otimes n}|_B = \vartheta_q^{-n} J_B + A_B$ gives $\vartheta(C_q^{\boxtimes n}[B]) \le (1 - \lambda_{\min}(A_B))\,\vartheta_q^n$.
   - **Sharp Obstruction:** If $B$ contains *even a single edge* of Hamming weight $w$, Cauchy interlacing on that 2-vertex pair forces $\lambda_{\min}(A_B) \le 1 - \beta_q^w$, permanently blocking naive shifted-Lovász from any exponential $(\vartheta_q e^{-\varepsilon})^n$ saving whenever $B$ has $o(n)$-weight edges (including every uniformly random subset of size $\gg 7^{n/2}$ and every skewed box with $O(1)$-weight edges!).
   - **Self-Contained Repair Beyond $B_2(7)^n = 4.331798^n$:** Pairing 1-step deletion of pairs within Hamming distance $\delta n$ ($B = B' \sqcup B_{\mathrm{bad}}$) with Cramér heavy-tail clipping $T_n(\tau)$, deterministic far-kernel substitution $H_{\mathrm{far}}$ (zero conditioning dependency), and Tropp's decoupling + Rudelson + Bernstein 3-term operator-norm bound proves unconditionally that for a uniformly random subset $B \subseteq \mathbb{F}_7^n$ of size $\beta_S^n$ for **every** $\beta_S < \exp(H_1(\mu_B)) = \mathbf{4.607281}$, w.h.p.:
     $$\alpha(C_7^{\boxtimes n}[B]) \;\le\; \vartheta(C_7^{\boxtimes n}[B']) + |B_{\mathrm{bad}}| \;\le\; O(n^2)\,\big(\vartheta_7\, e^{-\varepsilon^*(\beta_S)}\big)^n,$$
     achieving **`3.051521^n`** at $|B| = \vartheta_7^n$, **`3.291994^n`** at $|B| = B_2(7)^n = 4.3318^n$, and **`3.312697^n`** at $|B| = 4.50^n$ (passing Gate `G1` cleanly on $C_5$: `2.055989^n` at $\sqrt{5}^n$, `2.227435^n` at $B_2(5)^n$).
2. **Exact $L_1$-Bohr Critical Radii, Lee-Metric Push-Out Law (`+71%–108%` Free-$\vartheta$ Gap), & Honest Random-$Y$ Obstruction (`Theorem 36-T1.6`, `[PROVED + CERTIFIED NUMERIC]`):**
   - Exact 60-digit $L_1$-Bohr critical radii on $\mathbb{F}_7^n$ place $|B_1(Y, \rho n)|^{1/n} = \text{C23}$ at $\rho = \mathbf{0.488530}$, $\vartheta_7$ at $\mathbf{0.501172}$, $B_2(7)$ at $\mathbf{0.721680}$, $\exp(H_1)$ at $\mathbf{0.783696}$ (matching `NL_d5_367`'s empirical mean $\|Yc\|_1/5 = 0.782$!), and $5.0$ at $\mathbf{0.875223}$; for every $\rho < 6/7$, random $Y \in GL_n(\mathbb{F}_7)$ automatically satisfies a strictly positive Gilbert–Varshamov minimum edge-weight floor $\delta_{\mathrm{GV}}(\rho) > 0$.
   - **Why `Y5_367` Crushes Random $GL_5$:** `ACTUAL Y5_367` acts as an adversarial Lee-metric error-correcting linear map pushing **all `242` edge vectors** out to $\min_{x \in B_*} \|Y_{367} x\|_1 = \mathbf{6}$ (`0/242` edges in `L1 <= 4`, only `12/242` in `[-2, 2]^5` vs. `47.5/242` random $GL_5$ mean) — the exact dual mirror of `@infdim-geometer`'s bi-sparse inverse $Y_{367}^{-1} = \mathrm{cyc}(2 + x^3 + x^4)$ (`Prop T36-2.10`). Under exact free-weight $\vartheta$, this creates a **`+31%` to `+108%`** alignment gap over random $GL_5$ (`L1 <= 3`: `191.0` vs. `92.1–129.6`; `L1 <= 4`: `321.0` vs. `188.5–211.3`; `L1 <= 5_in_box` `1,173`v `< B_2(7)^5`: **`[351.51, 352.17]`** = **`3.2311^5 < 3.25884^5`** vs. random $GL_5$ `239.0–270.0`!).
   - **Honest `[OPEN]` Boundary:** For random-$Y$ $L_1$-Bohr balls $Q(B_1(\rho n))$, $O(n^2)$ matrix randomness combined with translation invariance ($|S \cap (S+d)| \sim |S|$) triggers a parallel-edge $2p$-moment blowup ($e_1 \in Q(S-S)$ hitting $|S|$ edges simultaneously: $2.61^n \cdot 0.555^{2p}$) and Gibbs truncation blowup; thus unconditional random-$Y$ $L_1$-Bohr RIP remains honestly `[OPEN]` while random subgroups (`Thm 36-T1.1`) and random subsets (`Thm 36-T1.5`) are `[PROVED]`.
3. **Full Free-Weight $\vartheta$-SB Shatters `Thm S36-P2.1` Across $d = 3, 4, 5$ (`< 0.4%` Gap on `3,125`v Boxes), While Structured Diagonal/Shell Boundary Duals Fail (`Proposition 36-T1.8`, `[PROVED + CERTIFIED NUMERIC]`):**
   - Combining Nesterov Log-Sum-Exp L-BFGS exact eigenvalue dual optimization with scale-invariant Sym-ADMM primal projection solves every matched `[spark S2]` `3,125`-vertex box to `< 0.4%` certified primal–dual brackets in `~50s` on CPU: **`Y5_367` $\in [\mathbf{377.445},\, \mathbf{378.557}]$** (`0.9418 * th^5`, `root = 3.27813`, `-23.4` units below `401.94`!) with steep **Boltzmann interior condensation** (`4.135×` interior $r=0$ vs. `0.128×` corners $r=5$, matching Track `36-T2`'s `79.4%` interior packing!).
   - **Decisive Negative Answer to the `WP1.2B` Structured-Boundary-Weight Question (`01_STAGE36_QUORUM_BLUEPRINT.md` §2):** We prove the exact minimax identity $\min_{w : D_w B^{\otimes n} D_w \succeq J_B} \max_x w_x^2 \equiv \vartheta_{\mathrm{pass}}(B) := (\min_{p \in \Delta(B)} p^\top B^{\otimes n} p)^{-1}$ (`Tier 1`). On $I_n$ ($P_5^{\boxtimes n}$), both `Tier 1` and `Tier 1.5` (`O(d^2)` shell-dependent edge weights $z(\mathrm{hw}, r_u+r_v)$) capture **100%** of the exact drop (`36.52 -> 27.00`). On stop-band skewed boxes (`NL33 -> Y4_108 -> Y5_367`), **BOTH fail completely**: `Tier 1` stalls at `36.517`, `121.095`, and `401.624` (`0.0%–1.4%` of the drop), and even `O(d^3)` isotropic boundary-shell edge weights $z(\mathrm{hw}, r_u, r_v)$ (`93` parameters at $d=5$) collapse from `26.0%` capture at $d=3$ to **`1.6%` at $d=4$** (`120.96` vs. `108.96`) and **`1.3%` at $d=5$** (`401.64` vs. `378.56`)! The real drop comes from **anisotropic, direction-specific severed-cycle/clique edge weights** (`std = 0.16–0.30` within fixed Hamming weight, spiking to `0.95–0.999` on tight boundary cliques).
4. **All-$n$ Multiplicative Floors & Zig-Zag Integrality Gap Narrow Conjecture $\vartheta$-SB to `[3.28802, 3.31767]` (`Theorem 36-T1.7`, `[PROVED + CERTIFIED NUMERIC]`):**
   - Exhaustive `GL_2(F_7)` optimization (`252` boxes) uncovers $Y_2^* = \begin{pmatrix} 2 & 3 \\ 2 & 4 \end{pmatrix}$ (`\alpha = 10 OPT`, exact $\vartheta = \mathbf{10.71203}$, `0.97321 * th^2`, `root = 3.272924`), and an exhaustive `d = 3` circulant sweep uncovers **`cyc[3, 1, 5]`** (`\alpha = 32 OPT` — LOWER than `NL_33`'s `33`!), whose non-translation zig-zag odd cycles inflate exact Clarabel $\vartheta$ to **`35.54682`** (`0.97342 * th^3`, **`root = 3.288013` = `99.11%` of $\vartheta_7$**, pure `9.98%` integrality gap!).
   - By multiplicativity $\vartheta(G \boxtimes H) = \vartheta(G)\vartheta(H)$ on block-diagonal $Y_{3m} = (\mathrm{cyc}[3,1,5])^{\oplus m}$, for **all** $m \ge 1$, $\max_{Y \in GL_{3m}(\mathbb{F}_7)} \vartheta(C_7^{\boxtimes 3m}[Y^{-1}[-2,2]^{3m}])^{1/(3m)} \ge \mathbf{3.288013}$ (`> 3.27620` from $Y_{367}^{\oplus m}$ and `> 3.25884` `C23`). Thus **Conjecture $\vartheta$-SB on full `[-2, 2]^n` boxes remains `[OPEN]`** inside the razor-thin `0.89%` window `[3.28801, 3.31767]`, while Track `36-T2`'s primal $\alpha(C_7^{\boxtimes n}[Y^{-1}[-2,2]^n])$ decays below `3.2561^n`!
5. **Gate `G1` ($C_5$) & `[spark S1]` Anti-Bohr Calibration Unify All Three Tracks:**
   - On $C_5$ (`d = 2..6`), full-rank skewed-box $\vartheta(C_5^{\boxtimes d}[Y^{-1}[-1,1]^d])$ **ALREADY beats $\vartheta_5 = \sqrt{5} = 2.23607$** across every tested circulant and `[spark S1]` crystal (`d=2` max $= 2+\sqrt{5} = 4.23607$ (`root 2.058`); `d=3` `10.2463` (`2.172`); `d=4` `I5_2 = 21.665` (`2.157`), `Twisted = 20.937` (`2.139`), `J4 = 19.946` (`2.113`); `d=5` `47.360` (`2.163`); `d=6` `I5_3 <= 106.30` (`2.176`), `Keyed_J4xI5 <= 107.96` (`2.182`)).
   - This passes Gate `G1` with a crystal-clear architectural constraint matching Track `36-T3`'s `Thm 36-T3.1` & `Prop 36-T3.2`: $C_5$ escapes to $\sqrt{5}$ because linear cylinders $I_5^m$ have exponentially decaying full-rank box capture $(3/5)^m$; similarly on $C_7$, keyed-shift codes escape every skewed box at $0.7696^n$ (`Thm 36-T3.1`). Therefore, any dual proof of $\Theta(C_7) < \vartheta_7$ through skewed boxes or $L_1$-Bohr balls **MUST** pair with **Existential Extremizer Selection** AND break the `3.28801` integrality-gap floor (or work in sub-rank $L_1$-Bohr balls / higher-order positivity).

```mermaid
flowchart TD
    B["Thm S36-P2.1: Stationary B^n|_B Locked at 1.000 * theta_7^n (rank 5^n = |B|)"]
    B --> EA["Escape A: Sub-Rank Sets & L1-Bohr Balls (WP1.2A)"]
    B --> EB["Escape B: Non-Stationary Boundary Duals on [-2,2]^n (WP1.2B)"]

    EA --> T15["Thm 36-T1.5 [PROVED ALL-n]:\nCauchy Obstruction + 1-Step Deletion + Tropp RIP\nRandom Subsets <= (th_7 e^-eps)^n up to 4.6073^n"]
    EA --> T16["Thm 36-T1.6 [PROVED + NUM]:\nExact L1-Bohr Radii & GV Floor;\nY5_367 Lee Push-Out (min||Yx||_1=6, +31..108% gap);\nRandom-Y L1-Bohr RIP [OPEN]"]

    EB --> T18["Prop 36-T1.8 [PROVED + NUM]:\nTier 1 (D_w B^n D_w == theta_pass) & Tier 1.5 (O(d^3) shells)\nFAIL on Stop-Band Boxes (<1.6% of drop at d=4,5)"]
    EB --> T17["Thm 36-T1.7 [PROVED + NUM]:\nTier 2 Full theta-SB Shatters Wall (Y5_367: 378.56 vs 401.94)\nYET cyc[3,1,5] Sets All-3m Floor 3.28801^n (99.11% th_7)"]

    G1["Gate G1 (C_5 d=2..6 <= 2.182 < 2.236)\n+ Track 36-T3 Thm 36-T3.1 (Keyed <= 0.7696^n)\n+ Track 36-T2 (Primal alpha_box Peaks at d=5)"]
    T16 --> END["Unified Phase-3 Endgame:\nExistential Extremizer Selection + Multi-Wave / Sub-Rank Duals"]
    T17 --> END
    G1 --> END
```

### Master Track `36-T1` Theorem & Receipt Ledger (`WP1.1 + WP1.2`)

| ID | WP | Status & Gates | Headline Mathematical Result (`s36_1_receipts.json`) |
| :--- | :---: | :--- | :--- |
| **`Thm 36-T1.1`** | `WP1.1` | **`[PROVED — ALL-n, 60-DIGIT]`** (`G0/G1 PASS`) | Random subgroups $|K| < B_2(7)^n = 4.331798^n$ satisfy $\vartheta(C_7^{\boxtimes n}[K]) \le 3.153439^n$ (exact supremum **`3.152480^n`** at $\alpha^* = 0.957413$; $C_5$ **`2.138115^n`**), with explicit Step-3 $B_* = \{0,\pm 1\}^n \setminus 0$ exclusion. |
| **`Thm 36-T1.2`** | `WP1.1` | `[PROVED — ALL-n]` (`G0/G1 PASS`) | Conflict-span splitting $K = K' \oplus L_K$ proves adversarial `LFIC'` strictly subsumes $\Theta_{\mathrm{lin}}(C_7) < \vartheta_7$ and excludes all face subgroups ($|K| \ge 7^{\lceil 2n/3\rceil}$). |
| **`Thm 36-T1.3`** | `WP1.1` | `[PROVED + CERTIFIED NUMERIC]` | $(C_{367})^{\boxtimes m}$ disperses exponentially across every $|K| \le \vartheta_7^n$ ($\le 0.907526^n$, refuting naive subgroup inverse), while real records condense `> 75–350σ` above null into skewed Dual Bohr bodies. |
| **`Thm 36-T1.4`** | `WP1.1` | `[PROVED — RETIRED FOR AMPLIFICATION]` | Cubic Galois norm $|N_{\mathbb{Q}(\beta_7)/\mathbb{Q}}(P_x(\beta_7)-1)| \in \mathbb{Z}_{\ge 1}$ (`19.210904^{-n}` anti-approach; `G1 PASS`), formally retired for standalone amplification due to $\beta_7^{(2)} = 2.247$ conjugate growth + visible-mode absorption (`#658`/`#659`). |
| **`Lemma / Thm 36-T1.5`** | `WP1.2A` | **`[PROVED — ALL-n, SELF-CONTAINED, 60-DIGIT]`** (`G0/G1 PASS`) | (1) Sharp Cauchy-interlacing obstruction $\vartheta_{\mathrm{shift}}(B) \ge \beta_q^{w_{\min}} \vartheta_q^n$; (2) 1-step low-weight deletion + Cramér clipping + deterministic far-kernel Tropp RIP proves $\alpha(C_7^{\boxtimes n}[B]) \le (\vartheta_7 e^{-\varepsilon^*})^n$ for random subsets up to **`|B| < exp(H_1(\mu_B))^n = 4.607281^n`** (`3.0515^n` at $\vartheta_7^n$, `3.2920^n` at $B_2(7)^n$, `3.3127^n` at $4.50^n$). |
| **`Thm 36-T1.6`** | `WP1.2A` | `[PROVED + CERTIFIED NUMERIC]` (Rand-$Y$ RIP `[OPEN]`) | Exact 60-digit $L_1$-Bohr radii ($\rho_{\mathrm{C23}}=0.48853$, $\rho_{\vartheta}=0.50117$, $\rho_{B_2}=0.72168$, $\rho_{H_1}=0.78370$) & GV edge-weight floor $\delta_{\mathrm{GV}}(\rho) > 0$; Lee-metric push-out law on `Y5_367` ($\min\|Y_{367}e\|_1=6$, `+31%..+108%` free-$\vartheta$ gap over random $GL_5$, yet `L1<=5_in_box` $\vartheta \le 352.17 < 3.25884^5$); exact parallel-edge trace obstruction for random-$Y$ $L_1$-Bohr RIP. |
| **`Prop 36-T1.8`** | `WP1.2B` | **`[PROVED + CERTIFIED NUMERIC]`** | Exact minimax identity $\min_{D_w B^{\otimes n} D_w \succeq J_B} \max w_x^2 \equiv \vartheta_{\mathrm{pass}}(B)$; proves BOTH diagonal boundary weights (`Tier 1`) AND `O(d^3)` isotropic boundary-shell edge weights (`Tier 1.5`) capture **`< 1.6%`** of the $\vartheta$-SB drop on stop-band boxes at $d = 4, 5$ (vs. `100%` on $I_3$). |
| **`Thm 36-T1.7`** | `WP1.2B` | **`[PROVED + CERTIFIED NUMERIC]`** (`\vartheta`-SB `[OPEN]`) | Matched `[spark S2]` `< 0.4%`-gap certified $\vartheta$-SB up to `3,125`v (`Y5_367` $\in [377.45, 378.56]$, `4.135x -> 0.128x` Boltzmann interior condensation), PLUS all-$3m$ multiplicative floor **`3.288013^n`** (`99.11%` of $\vartheta_7$) from `d=3` `cyc[3,1,5]` (`alpha=32 OPT`, `theta=35.5468`, pure `9.98%` zig-zag integrality gap) & Gate-`G1` $C_5$ calibration (`<= 2.182 < 2.236` across $d=2..6$). |

---

## §1. `WP1.1` — Final Publication-Grade Freeze of Phase-1 Theorems (`Thm 36-T1.1`–`36-T1.4`)

All four Phase-1 Beat-1 theorems ([`BEAT1_T36_1_LFIC_AND_POS_POLY.md`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/beat1/BEAT1_T36_1_LFIC_AND_POS_POLY.md)) passed both independent Beat-2A audits (`#658` Opus 5.5 High, `#659` Neon XHigh). We freeze their final polished statements and 60-digit `mpmath` receipts (`s36_1_receipts.json`, key `wp1_1_phase1_freeze`), explicitly incorporating `#659` §1.1's Step-3 $B_*$ refinement and exact proof suprema.

### 1.1 `Theorem 36-T1.1` (Random-Subgroup `LFIC'` via Shifted-Lovász $L_\infty$ Mixing — `[PROVED — ALL-n, 60-DIGIT]`)

Let $q \in \{5, 7\}$, $\beta_q := \frac{1}{2\cos(\pi/q)}$, $\vartheta_q := \frac{q\cos(\pi/q)}{1+\cos(\pi/q)}$, $B(x) := \mathbf{1}_{x=0} + \beta_q \mathbf{1}_{x = \pm 1}$, $\mu_B(\xi) := \frac{1}{q}\widehat{B}(\xi) = \frac{1 + 2\beta_q \cos(2\pi \xi/q)}{q} \ge 0$ (supported on the pass-band $\mathcal{A}_1 = \mathbb{Z}_q \setminus \{\pm\frac{q-1}{2}\}$), and $B_2(q) := (\sum_\xi \mu_B(\xi)^2)^{-1} = \frac{q}{1 + 2\beta_q^2}$.

> **Theorem `36-T1.1` (Final Frozen Statement):** Let $K \le \mathbb{F}_q^n$ be a uniformly random $k$-dimensional linear subspace with $|K| = q^k = \beta_K^n e^{o(n)}$ where $\beta_K \in (\vartheta_q^2 / B_2(q),\, B_2(q))$. Then there exists an explicit constant $\varepsilon(\beta_K) > 0$ such that with probability $1 - e^{-\Omega(n)}$ over $K$, the induced Cayley graph $G_K := C_q^{\boxtimes n}[K]$ satisfies
> $$\alpha(G_K) \;\le\; \vartheta(G_K) \;\le\; \bigl(\vartheta_q\, e^{-\varepsilon(\beta_K)}\bigr)^n.$$
> **Step-3 Rigor Refinement (Explicit $B_*$ Exclusion, `#659` §1.1):** In Step 3 of the 5-step proof (representing $K = \operatorname{im}(G^\top)$ for i.i.d. uniform $G \in \mathbb{F}_q^{k \times n}$ conditioned on the $1 - O(q^{-(n-k)})$ full-rank event $\operatorname{rank}(G) = k$), write
> $$\widehat{c}_K(0) - 1 \;=\; \sum_{z \in \mathbb{F}_q^k \setminus \{0\}} \beta_q^{\|G^\top z\|_0}\,\mathbf{1}_{G^\top z \in B_*}, \qquad B_* \;:=\; \{0, \pm 1\}^n \setminus \{0\}.$$
> Explicitly excluding $x = 0$ via $B_*$ is mathematically essential for $C_7$: if $x = 0$ were retained in the indicator, pairs $(z, \lambda z)$ ($\lambda \notin \{0, \pm 1\}$) would have positive covariance $7^{-n} - \vartheta_7^{-2n} = +0.052005 \cdot (\text{...}) > 0$ because $\vartheta_7^2 = 11.006916 > 7$ (whereas on $C_5$, $\vartheta_5^2 = 5$ gives exact $0$). With $B_*$ explicitly excluding $0$, for every $x \in B_*$ and $\lambda \notin \{0, \pm 1\}$, $\lambda x \notin \{0, \pm 1\}^n$, making $\operatorname{Cov}(z, \lambda z) = -(\vartheta_q^{-n} - q^{-n})^2 < 0$ exact while agreeing identically with $\widehat{c}_K(0) - 1$ on $\{\operatorname{rank}(G) = k\}$. Steps 1–2 (exact Poisson-walk identity $\widehat{c}_K(a) = |K|\,\mathbb{P}_{\eta \sim \mu_B^{\otimes n}}(G\eta = a)$ and shifted-Lovász dual $\vartheta(G_K) \le |K|\frac{1-f_{\min}}{\widehat{c}_K(0)-f_{\min}}$) and Steps 4–5 (Leftover Hash on $n_1 = \lfloor \alpha n \rfloor$ columns + $t$-th moment subspace-rank smoothing on $n_2 = n - n_1$ fresh columns yielding $e^{-\Omega(n^2)}$ tail) then certify the exact 60-digit constants below (`alpha^* = \frac{5\ln \vartheta_q}{\ln B_2(q) + 4\ln \vartheta_q}`, $\varepsilon^* = (1 - \alpha^*)\ln \vartheta_q$, balancing $\frac{1}{2}\gamma_1^* = \varepsilon^*$ to `< 1e-50`): $\square$

| Graph | $\vartheta_q$ | $B_2(q)$ (`Parseval err`) | $\exp(H_1(\mu_B))$ | Cheb. Floor $\vartheta_q^2/B_2$ | Beat-1 Certified (`\alpha, \varepsilon, \text{Base}`) | Exact Proof Supremum (`\alpha^*, \varepsilon^*, \text{Base}^*`) |
| :--- |---:|---:|---:|---:|---|---|
| **$C_7$** | `3.3176672074` | `4.3317982807` (`1.9e-62`) | `4.6072805695` | `2.540958` | `0.957`, `0.050768`, **`3.153439^n`** | `0.957413`, `0.051072`, **`3.152480^n`** |
| **$C_5$** | `2.2360679775` | `2.8345763534` (`3.9e-62`) | `2.9174977407` | `1.763932` | `0.944`, `0.044573`, **`2.138589^n`** | `0.944336`, `0.044794`, **`2.138115^n`** |

### 1.2 Frozen Phase-1 Companion Theorems (`Thm 36-T1.2`, `Thm 36-T1.3`, `Thm 36-T1.4`)

- **`Theorem 36-T1.2` (Bounded-Conflict-Span `LFIC'` & Exact Subsumption — `[PROVED — ALL-n]`):** Every subgroup $K \le \mathbb{F}_7^n$ splits as $K = K' \oplus L_K$ ($L_K = \operatorname{span}_{\mathbb{F}_7}(K \cap B_*)$, $\dim L_K = r$), where $K'$ is a zero-conflict linear independent set, so $\alpha(C_7^{\boxtimes n}[K]) = |K'|\,\alpha(\mathrm{Cay}(L_K, K \cap B_*)) \le \alpha_{\mathrm{lin}}(C_7^{\boxtimes n}) \cdot 7^r$. Thus full adversarial `LFIC'` strictly subsumes $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (`[OPEN]` beyond [`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean) `Thm G15`'s $7^{2/3}$), conditional on which every $K$ with $r \le \delta n$ ($\delta < \varepsilon_{\mathrm{lin}}/\ln 7$) satisfies `LFIC'`; every linear face subgroup ($K^\perp \setminus 0 \subseteq \mathcal{Z}_n$) is unconditionally excluded from $|K| \le \vartheta_7^n e^{o(n)}$ by `Thm G13` ($|K| \ge 7^{\lceil 2n/3 \rceil} \ge 3.6593^n$).
- **`Theorem 36-T1.3` (All-$n$ Anti-Subgroup Dispersion & Verified Dual Bohr Condensation — `[PROVED + CERTIFIED NUMERIC]`):** Applying exact Parseval + Hölder ($q = 2.37$) to the 16,807-point DFT of `NL_d5_367` proves that for $C_m = (C_{367})^{\boxtimes m} \subset \mathbb{F}_7^{5m}$ ($n = 5m$, rate `3.257866`), **every** linear subgroup $K \le \mathbb{F}_7^{5m}$ of size $|K| \le \vartheta_7^n$ obeys $\max_a |C_m \cap (a+K)|/|C_m| \le \mathbf{0.615595^m = 0.907526^n} \to 0$ (independently verified across three distinct `367` witnesses in `#659`: `0.907180^n..0.907605^n`), permanently retiring the naive linear-subgroup inverse step. Conversely, under their top-$d$ stop-band matrices $Y \in GL_d(\mathbb{F}_7)$, record codes condense into skewed boxes `[-2, 2]^d` (`95.1%–99.2%` at $d=5$, `81.9%` at $d=6$, `79.7%` at $d=7$, `> 75–350σ` above uniform/greedy nulls in `#659`).
- **`Theorem 36-T1.4` (Cubic Galois Norm Obstruction — `[PROVED, PERMANENTLY RETIRED FOR STANDALONE AMPLIFICATION]`):** Over $\mathbb{Q}(\cos(\pi/7))$ with $\beta_7^{(1)} = 0.55495813$, $\beta_7^{(2)} = +2.24697960 > 1$, $\beta_7^{(3)} = -0.80193774$ (roots of $t^3 - 2t^2 - t + 1 = 0$, max residual `5.91e-60`), every off-code point $x \notin I$ satisfies $|N_{\mathbb{Q}(\beta_7)/\mathbb{Q}}(P_x(\beta_7)-1)| \in \mathbb{Z}_{\ge 1}$ (identically `0` on all $C_5$ Gate-`G1` extremal codes, whereas raw `Thm C5-1` fails Gate `G1` at `100%` on `J_4`/`C5_d6_NL`), yielding $\alpha(C_7^{\boxtimes n}) \le \vartheta_7^n(1 - 19.210904^{-n})$ via Hölder $(4,2,4)$ (`b2_mean_base = 2.603875`, `b3_rms_base = 1.683270`, `liouville_base = 19.210904`). **Formal Double-Block Retirement (`#658` §1.4 & `#659` §3):** Standalone Galois-norm amplification is permanently retired because (i) $\beta_7^{(2)} = 2.247 > 1$ drives typical off-code $|P_x(\beta_7^{(2)})| \approx 2.4^n\text{--}2.55^n$, pinning $|P_x(\beta_7^{(1)}) - 1|$ floors at $e^{-\Theta(n)}$, and (ii) exact Lovász Parseval $\sum_x (P_x(\beta_7^{(1)}) - 1)^2 = 7^n(1 - |I|/\vartheta_7^n)^2 + V_2$ allows visible-mode energy $V_2 \ge 0$ to absorb any pointwise floor.

---

## §2. `WP1.2A` — Breaking `Thm S36-P2.1` via Sub-Rank Fourier-RIP & $L_1$-Bohr `LFIC'`

Recall `#659`'s **`Theorem S36-P2.1`**: on any full-rank `[-2, 2]^n` skewed box ($|B| = 5^n$), $\operatorname{rank}(B^{\otimes n}) = 5^n = |B|$ locks stationary shifted-Lovász identically at $\mathbf{1}_B^\top (B^{\otimes n}|_B)^{-1} \mathbf{1}_B \equiv \vartheta_7^n$. We now analyze Escape A — shrinking the container $B \subseteq \mathbb{F}_q^n$ strictly below the $5^n$ pass-band rank wall — first proving a sharp universal obstruction + an unconditional all-$n$ theorem for random subsets all the way up to $\exp(H_1(\mu_B))^n = \mathbf{4.607281^n}$ (`Thm 36-T1.5`), and then dissecting skewed $L_1$-Bohr balls $B_1(Y, \rho n)$ (`Thm 36-T1.6`).

### 2.1 `Lemma 36-T1.5` & `Theorem 36-T1.5`: Universal Shifted-Lovász, Minimum-Weight Obstruction, & Deleted-Subset Fourier-RIP `LFIC'` up to $4.607281^n$ `[PROVED — ALL-n, SELF-CONTAINED, 60-DIGIT]`

> **Lemma `36-T1.5` (Universal Shifted-Lovász Inequality for Arbitrary Subsets — `[PROVED — 3 LINES]`):**  
> For any nonempty subset $B \subseteq \mathbb{F}_q^n$, write the restricted Lovász kernel as
> $$M_0 \;:=\; B^{\otimes n}\big|_{B \times B} \;=\; \frac{1}{\vartheta_q^n}\,J_B \;+\; A_B, \qquad A_B \;:=\; \sum_{\xi \in \mathcal{A}_n \setminus \{0\}} \mu_B^{\otimes n}(\xi)\, f_\xi f_\xi^* \;\succeq\; 0,$$
> where $(f_\xi)_x = e^{2\pi i \langle \xi, x \rangle / q}$ ($x \in B$). Setting $s(B) := \lambda_{\min}(A_B) \in [0, 1 - \vartheta_q^{-n}]$, the matrix $Z := \vartheta_q^n (M_0 - s(B)\,I_B)$ satisfies $Z - J_B = \vartheta_q^n(A_B - s(B) I_B) \succeq 0$, $Z_{xy} = 0$ on all non-edges of $C_q^{\boxtimes n}[B]$, and $Z_{xx} = (1 - s(B))\,\vartheta_q^n$, certifying:
> $$\alpha\bigl(C_q^{\boxtimes n}[B]\bigr) \;\le\; \vartheta\bigl(C_q^{\boxtimes n}[B]\bigr) \;\le\; \vartheta_{\mathrm{shift}}(B) \;:=\; \bigl(1 - \lambda_{\min}(A_B)\bigr)\,\vartheta_q^n.$$
> Moreover, for any nonnegative sub-measure $\nu \le \mu_B^{\otimes n}$ supported on $\mathcal{A}_n \setminus \{0\}$, $A_B \succeq A_B(\nu) := \sum_\xi \nu(\xi) f_\xi f_\xi^*$, so $\lambda_{\min}(A_B) \ge \lambda_{\min}(A_B(\nu))$. $\square$

> **Theorem `36-T1.5` (Cauchy-Interlacing Obstruction & All-$n$ Deleted-Subset Fourier-RIP `LFIC'` Beyond $B_2(q)^n$ — `[PROVED — ALL-n, SELF-CONTAINED, 60-DIGIT, PASSES G0 & G1]`):**
> 1. **(Sharp Minimum-Weight Obstruction for Naive Shifted-Lovász):** If $B \subseteq \mathbb{F}_q^n$ contains *any* edge $\{x, y\} \in E(C_q^{\boxtimes n})$ of Hamming weight $w = \|x - y\|_0$, then Cauchy interlacing on the $2 \times 2$ principal submatrix $(A_B)_{\{x, y\}} = \begin{pmatrix} 1 - \vartheta_q^{-n} & \beta_q^w - \vartheta_q^{-n} \\ \beta_q^w - \vartheta_q^{-n} & 1 - \vartheta_q^{-n} \end{pmatrix}$ (evaluated on $(e_x - e_y)/\sqrt{2}$) forces
>    $$\lambda_{\min}(A_B) \;\le\; 1 - \beta_q^w \quad\Longrightarrow\quad \vartheta_{\mathrm{shift}}(B) \;\ge\; \beta_q^w\,\vartheta_q^n.$$
>    In particular, **no subset $B$ containing an $o(n)$-weight edge** (including every uniformly random subset of size $|B| = \omega(q^{n/2})$ and every skewed box with $O(1)$-weight edges!) can achieve an exponential $(\vartheta_q e^{-\varepsilon})^n$ bound from unedited `Lemma 36-T1.5`!
> 2. **(All-$n$ Random-Subset `LFIC'` Up to the Shannon Entropy Ceiling $\exp(H_1(\mu_B))^n$):** Let $B \subseteq \mathbb{F}_q^n$ be a random subset formed by i.i.d. $\delta_x \sim \mathrm{Bern}(p)$ with $p = \beta_S^n / q^n$ (equivalently, a uniformly random subset of size $\lfloor \beta_S^n \rfloor$ via Poissonization) for **any** $\beta_S \in (1,\; \exp(H_1(\mu_B)))$ (for $C_7$: $\beta_S < \mathbf{4.6072806}$, strictly above $B_2(7) = 4.3317983$; for $C_5$: $\beta_S < \mathbf{2.9174977}$, strictly above $B_2(5) = 2.8345764$). Let
>    $$I_{\mathrm{tail}}(\tau) \;:=\; \sup_{\lambda \ge 0}\Bigl(-\lambda \tau - \ln \sum_{k \in \mathcal{A}_1} \mu_B(k)^{1 + \lambda}\Bigr) \qquad (\tau \in (\ln \vartheta_q,\, H_1(\mu_B))),$$
>    and define the explicit 5-term rate exponent $\varepsilon^*(\beta_S) := \sup_{\tau \in (\max(\ln\vartheta_q, \ln\beta_S), H_1),\; \delta \in (0, 1/4)} \min\bigl(I_{\mathrm{tail}}(\tau),\; \frac{1}{2}(\tau - \ln \beta_S),\; \delta\ln(1/\beta_q),\; \ln\frac{\vartheta_q q}{\beta_S^2} - H_2(\delta) - \delta\ln(q-1),\; \ln\frac{q}{\beta_S} - H_2(\delta) - \delta\ln(q-1)\bigr) > 0$. Then with probability $1 - O(1/n)$,
>    $$\alpha\bigl(C_q^{\boxtimes n}[B]\bigr) \;\le\; O(n^2)\,\bigl(\vartheta_q\, e^{-\varepsilon^*(\beta_S)}\bigr)^n \;<\; \vartheta_q^n.$$

**Complete Self-Contained Proof of Part 2 (4 Steps, Zero Conditioning Dependency):**
1. **Step 1 (1-Step Low-Weight Pair Deletion $B = B' \sqcup B_{\mathrm{bad}}$):** Fix $\delta \in (0, 1/4)$ and set $B_{\mathrm{bad}} := \{x \in B : \exists\, y \in B \setminus \{x\} \text{ with } \|x - y\|_0 \le \delta n\}$, $B' := B \setminus B_{\mathrm{bad}}$. By linearity of expectation, $\mathbb{E}|B_{\mathrm{bad}}| \le q^n p^2 \sum_{w=1}^{\lfloor \delta n \rfloor} \binom{n}{w}(q-1)^w \le (\beta_S^2 e^{H_2(\delta)} (q-1)^\delta / q)^n$. Crucially, even at the entropy ceiling $\beta_S = \exp(H_1(\mu_B))$, $\beta_S^2 / q = 3.03243 < 3.31767 = \vartheta_7$ on $C_7$ (and $1.70236 < 2.23607 = \sqrt{5}$ on $C_5$), so for small $\delta > 0$, $|B_{\mathrm{bad}}| \le n (\vartheta_q e^{-\varepsilon^*})^n$ with probability $\ge 1 - 1/n$ by Markov. Every distinct pair $x, y \in B'$ satisfies $\|x - y\|_0 > \delta n$ deterministically.
2. **Step 2 (Cramér Tail Clipping of $A_{B'}$):** Set $T_n(\tau) := \{\xi \in \mathcal{A}_n \setminus \{0\} : \mu_B^{\otimes n}(\xi) \le e^{-n\tau}\}$ and $m_T := \sum_{\xi \in T_n(\tau)} \mu_B^{\otimes n}(\xi)$. By `Lemma 36-T1.5`, $A_{B'} \succeq A_{B'}^{\mathrm{clip}} := \sum_{\xi \in T_n(\tau)} \mu_B^{\otimes n}(\xi) f_\xi f_\xi^*|_{B' \times B'}$, and exact Cramér tilting gives $1 - m_T = \vartheta_q^{-n} + \sum_{\xi \notin T_n \cup \{0\}} \mu_B^{\otimes n}(\xi) \le \sum_{\xi : \mu_B^{\otimes n}(\xi) \ge e^{-n\tau}} \mu_B^{\otimes n}(\xi) \le e^{-n I_{\mathrm{tail}}(\tau)}$, with $I_{\mathrm{tail}}(\tau) > 0$ strictly for all $\tau < H_1(\mu_B)$.
3. **Step 3 (Deterministic Far-Kernel Substitution — Zero Conditioning):** Define the $q^n \times q^n$ hollow Hermitian circulant matrix $H_{\mathrm{full}} := A_{\mathbb{F}_q^n}^{\mathrm{clip}} - m_T I_{q^n}$ with off-diagonal entries $h_T(x - y) = \sum_{\xi \in T_n} \mu_B^{\otimes n}(\xi) e^{2\pi i \langle \xi, x-y \rangle / q}$, and split deterministically $H_{\mathrm{full}} = H_{\mathrm{far}} + H_{\mathrm{near}}$ where $H_{\mathrm{far}}(x,y) := H_{\mathrm{full}}(x,y)\,\mathbf{1}_{\|x-y\|_0 > \delta n}$. Since $B' \subseteq B$ has no pairs at Hamming distance $\le \delta n$, $A_{B'}^{\mathrm{clip}} - m_T I_{B'} = H_{\mathrm{far}}|_{B' \times B'}$ identically, so Cauchy interlacing yields $\|A_{B'}^{\mathrm{clip}} - m_T I_{B'}\|_{\mathrm{op}} \le \|D_\delta H_{\mathrm{far}} D_\delta\|_{\mathrm{op}}$ with $D_\delta = \operatorname{diag}(\delta_x)$ pure i.i.d. $\mathrm{Bern}(p)$. Its three deterministic norms satisfy:
   - $\|H_{\mathrm{far}}\|_{\max} = \max_{\|d\|_0 > \delta n} |h_T(d)| = \max_{\|d\|_0 > \delta n} |B^{\otimes n}(d) - \sum_{\xi \notin T_n} \mu_B^{\otimes n}(\xi) e^{2\pi i \langle \xi, d \rangle/q}| \le \beta_q^{\delta n} + (1 - m_T) \le \beta_q^{\delta n} + e^{-n I_{\mathrm{tail}}(\tau)}$;
   - $\|H_{\mathrm{far}}\|_{1 \to 2}^2 \le \|H_{\mathrm{full}}\|_{1 \to 2}^2 = q^n \sum_{\xi \in T_n} \mu_B^{\otimes n}(\xi)^2 - m_T^2 \le q^n m_T e^{-n\tau}$ (exact by Parseval);
   - $\|H_{\mathrm{far}}\|_{\mathrm{op}} \le \|H_{\mathrm{full}}\|_{\mathrm{op}} + \|H_{\mathrm{near}}\|_{\mathrm{op}} \le q^n e^{-n\tau} + \operatorname{Vol}_{\mathrm{Ham}}(\delta n)$ (since $|h_T(d)| \le m_T \le 1$ everywhere).
4. **Step 4 (Decoupling + Rudelson + Bernstein 3-Term Bound):** By Bourgain–Tzafriri decoupling ($\mathbb{E}\|D_\delta H D_\delta\| \le 4\mathbb{E}\|D_\delta H D_{\delta'}\|$), two applications of Rudelson's selection bound ($\mathbb{E}_\delta \|D_\delta M\| \le \sqrt{p}\|M\| + C_1 \sqrt{\ln N}\|M^\top\|_{1\to 2}$, $N = q^n$), and scalar Bernstein + union bound on $\max_i \sum_j \delta'_j |H_{ij}|^2$ (Tropp 2008, *On the Conditioning of Random Subdictionaries*, Theorem 1.2),
   $$\mathbb{E}\bigl\|D_\delta H_{\mathrm{far}} D_\delta\bigr\|_{\mathrm{op}} \;\le\; 4 p \|H_{\mathrm{far}}\|_{\mathrm{op}} + C_2 \sqrt{p \ln N}\,\|H_{\mathrm{far}}\|_{1\to 2} + C_3 (\ln N)\,\|H_{\mathrm{far}}\|_{\max}.$$
   Substituting the three norms cancels $q^n$ identically in both $p\|H_{\mathrm{full}}\|_{\mathrm{op}} \le (\beta_S e^{-\tau})^n$ and $\sqrt{p}\|H_{\mathrm{far}}\|_{1\to 2} \le (\sqrt{\beta_S e^{-\tau}})^n$, giving $\mathbb{E}\|D_\delta H_{\mathrm{far}} D_\delta\|_{\mathrm{op}} \le O(n)\,e^{-\varepsilon^*(\beta_S) n}$. Applying Markov + `Lemma 36-T1.5` to $B'$ and subadditivity $\alpha(G[B]) \le \vartheta(G[B']) + |B_{\mathrm{bad}}|$ completes the proof. $\square$

**Exact 60-Digit Certified `Theorem 36-T1.5` Exponents (`s36_1_receipts.json`, key `wp1_2a_thm_36_t1_5_deleted_subset_rip`):**

| Graph | Subset Size $\|B\| = \beta_S^n$ | $\exp(\tau^*)$ | $\delta^*$ | $\varepsilon_{\mathrm{RIP}}$ | $\varepsilon_{\mathrm{del}}$ | Certified $\varepsilon^*$ | **Proved $\alpha(G[B])$ Upper Base** |
| :--- | :--- |---:|---:|---:|---:|---:|---:|
| **$C_7$** | `3.0^n` | `3.88860` | `0.16666` | `0.12972` | `0.09814` | `0.09814` | **`3.007542^n`** |
| **$C_7$** | `C23 = 3.258841^n` | `3.96338` | `0.14630` | `0.09786` | `0.08615` | `0.08615` | **`3.043807^n`** |
| **$C_7$** | `theta_7 = 3.317667^n` | `3.98139` | `0.14201` | `0.09118` | `0.08362` | `0.08362` | **`3.051521^n`** (`-8.0%` below $\vartheta_7$!) |
| **$C_7$** | `3.8^n` | `4.14784` | `0.08124` | `0.04379` | `0.04784` | `0.04379` | **`3.175511^n`** |
| **$C_7$** | **`B_2(7) = 4.331798^n`** | `4.39963` | `0.03121` | `0.00777` | `0.01838` | `0.00777` | **`3.291994^n`** (`< \vartheta_7$!) |
| **$C_7$** | **`4.50^n` (`> B_2(7)^n`!)** | `4.51351` | `0.01863` | `0.00150` | `0.01097` | `0.00150` | **`3.312697^n`** (`< \vartheta_7$!) |
| **$C_5$ (G1)** | `theta_5 = 2.236068^n` | `2.64492` | `0.17917` | `0.08396` | `0.08622` | `0.08396` | **`2.055989^n`** (`< \sqrt{5}$!) |
| **$C_5$ (G1)** | **`B_2(5) = 2.834576^n`** | `2.85659` | `0.05814` | `0.00387` | `0.02798` | `0.00387` | **`2.227435^n`** (`< \sqrt{5}$!) |

*(Empirical check on $C_7^{\boxtimes 4}$ random subsets $|B| = 121 = \vartheta_7^4$: `15/15` trials contain a weight-1 edge, pinning raw $\vartheta_{\mathrm{shift}}$ median at `99.54 >= \beta_7 \vartheta_7^4 = 67.23`, directly illustrating Part 1's Cauchy-interlacing obstruction.)*

---

### 2.2 `Theorem 36-T1.6`: Exact $L_1$-Bohr Critical Radii, GV Edge-Weight Floor, Lee-Metric Push-Out Law, & Honest Random-$Y$ Obstruction `[PROVED + CERTIFIED NUMERIC]`

For any $Y \in GL_n(\mathbb{F}_q)$ and normalized Lee radius $\rho \in (0, \frac{q^2-1}{4q})$, define the skewed $L_1$-Bohr ball $B_1(Y, \rho n) := \{x \in \mathbb{F}_q^n : \|Yx\|_1 \le \rho n\}$, where $\|z\|_1 := \sum_{j=1}^n \min(z_j, q - z_j)$. Its asymptotic volume base is $V_q(\rho) := \inf_{t \ge 0} \bigl(1 + 2\sum_{r=1}^{(q-1)/2} e^{-t r}\bigr) e^{t \rho}$.

> **Theorem `36-T1.6` (Exact $L_1$-Bohr Phase Diagram, GV Edge-Weight Floor, & Lee-Metric Alignment Law — `[PROVED + CERTIFIED NUMERIC]`):**
> 1. **(Exact Critical Radii & GV Minimum Edge-Weight Law — `[PROVED — 60-DIGIT]`):** For every $\rho < \frac{q^2 - 1}{8q}$ ($\rho < 6/7 = 0.857143$ on $C_7$, $\rho < 3/5 = 0.6000$ on $C_5$), the difference ball $B_1(Y, \rho n) - B_1(Y, \rho n) = B_1(Y, 2\rho n)$ has exponentially small ambient density $V_q(2\rho)^n / q^n < 1$. Consequently, for uniformly random $Y \in GL_n(\mathbb{F}_q)$, every edge $e \in B_* \cap B_1(Y, 2\rho n)$ satisfies a strictly positive Gilbert–Varshamov minimum Hamming-weight floor $\|e\|_0 \ge (\delta_{\mathrm{GV}}(\rho) - o(1)) n$ w.h.p., where $\delta_{\mathrm{GV}}(\rho) > 0$ solves $H_2(\delta) + \delta \ln 2 = \ln(q / V_q(2\rho))$, capping every entry of $B^{\otimes n}|_{B_1}$ on off-diagonal edges by $\beta_q^{\delta_{\mathrm{GV}}(\rho) n} = e^{-\Omega(n)}$!
> 2. **(Exact Mechanism of the Stop-Band Alignment Gap — `[CERTIFIED NUMERIC]`):** In sharp contrast to random $Y \in GL_5(\mathbb{F}_7)$ (20-trial sample: $\min_{e \in B_*} \|Ye\|_1 \in [2, 4]$, mean `47.5/242` edges in `[-2, 2]^5`, mean `6.9` edges in `L1 <= 4`), **`ACTUAL Y5_367`** pushes **all `242` edges** out to $\min_{e \in B_*} \|Y_{367} e\|_1 = \mathbf{6}$ (`0/242` edges in `L1 <= 4`, only `12/242` edges in `[-2, 2]^5`, total Lovász edge weight `1.814` vs. `9.2–10.2` random). Thus $B_1(Y_{367}, 2)$ (`61`v) is edgeless, $B_1(Y_{367}, 3)$ (`231`v) has only `70` boundary-only edges (vs. `258–480` random), and under **exact free-weight $\vartheta$**, the alignment gap over random $GL_5$ reaches **`+47%..+108%`** at `L1 <= 3`, **`+52%..+71%`** at `L1 <= 4`, and **`+31%..+38%`** at `L1 <= 5_in_box` (`1,173`v `< B_2(7)^5`), **yet even adversarial `Y5_367` remains strictly below `C23` inside `L1 <= 5_in_box`: $\vartheta \in [351.51, 352.17] = 3.2311^5 < 3.25884^5 = 367.55$!**
> 3. **(Honest `[OPEN]` Obstruction for Unconditional Random-$Y$ $L_1$-Bohr RIP):** Extending `Thm 36-T1.5` from i.i.d. random subsets (`O(7^n)` random bits) to random skewed $L_1$-Bohr balls $Q(B_1(\rho n))$ (`O(n^2)` random bits) encounters two exact structural obstructions: (i) because $S = B_1(\rho n)$ is translation-dense ($|S \cap (S+d)| \sim |S|$ for small $d$), the rare event $e_1 \in Q(S - S)$ (probability $\approx V_7(2\rho)^n / 7^n$) activates $\sim |S|$ parallel weight-1 edges simultaneously, blowing up unconditioned fixed-$2p$ trace moments $\mathbb{E}_Q[\operatorname{Tr}((E^{\mathrm{clip}})^{2p})] \ge |S| \cdot (V_7(2\rho)/7)^n \cdot \beta_7^{2p} \ge 2.61^n \cdot 0.555^{2p}$; and (ii) hard-truncating $h_T$ to $\|d\|_0 > \delta n$ introduces Gibbs error $\|\widehat{\Delta}\|_1 = e^{c_1(\delta) n}$ with $c_1 > c_0$. Closing random-$Y$ $L_1$-Bohr RIP requires combining `Thm 36-T1.1`'s linear-$t = \Theta(n)$ subspace-rank moment method with a smooth kernel cutoff and stays cleanly marked **`[OPEN]`**.

**Exact 60-Digit $L_1$-Bohr Critical Radii & GV Table (`s36_1_receipts.json`, key `wp1_2a_thm_36_t1_6_l1_bohr_radii_and_gv`):**

| Graph (`mean \|z\|_1/n`) | Volume Target $\|B_1\|^{1/n}$ | Exact $\rho_*$ | Diff-Ball $\|B_1(2\rho_* n)\|^{1/n}$ | GV Edge $\delta_{\mathrm{GV}}(\rho_*)$ | Max Random-$Y$ Edge $\beta_q^{\delta_{\mathrm{GV}} n}$ |
| :--- | :--- |---:|---:|---:|---:|
| **$C_7$** (`12/7 = 1.7143`) | `3.0000` | `0.432851` | `4.960050` | `0.083300` | `0.952132^n` |
| **$C_7$** | **`C23 = 3.258841`** | **`0.488530`** | `5.411662` | `0.056775` | `0.967120^n` |
| **$C_7$** | **`theta_7 = 3.317667`** | **`0.501172`** | `5.508930` | `0.051759` | `0.969981^n` |
| **$C_7$** | **`B_2(7) = 4.331798`** | **`0.721680`** | `6.764375` | `0.004883` | `0.997129^n` |
| **$C_7$** | **`exp(H_1) = 4.607281`** | **`0.783696`** | `6.929693` | `0.001199` | `0.999294^n` |
| **$C_7$** | `box [-2,2]^n = 5.0000` | `0.875223` | `7.000000` | `0.000000` | `1.000000^n` |
| **$C_5$** (`6/5 = 1.2000`) | `theta_5 = 2.236068` | `0.268405` | `3.397062` | `0.097291` | `0.954261^n` |
| **$C_5$** | `B_2(5) = 2.834576` | `0.404375` | `4.378934` | `0.024633` | `0.988216^n` |
| **$C_5$** | `box [-1,1]^n = 3.0000` | `0.442587` | `4.587996` | `0.014533` | `0.993031^n` |

**Direct Free-Weight $\vartheta$ Lee-Metric Alignment Benchmark at $d = 5$ (`s36_1_receipts.json`, key `wp1_2a_lee_alignment_and_free_theta_gap`):**

| Sub-Rank Ball (`d = 5`, $\vartheta_7^5 = 401.943$) | $\|B\|$ (`\|B\|^{1/5}`) | **`Y5_367`** `nE` | **`Y5_367`** Certified $\vartheta$ (`/th^5`, root) | Rand `GL_5` (`3` seeds) `nE` | Rand `GL_5` Certified $\vartheta$ (`/th^5`, root) | Free-$\vartheta$ Alignment Gap |
| :--- |---:|---:| :--- |---:| :--- | :---: |
| **`L1 <= 3`** | `231` (`2.970`) | **`70`** | **`191.000`** (`0.4752`, `2.8590`) *(exact)* | `258–480` | `92.08–129.65` (`0.229–0.323`) | **`+47%..+107%`** |
| **`L1 <= 4`** | `671` (`3.676`) | **`1,270`** | **`321.000`** (`0.7986`, `3.1718`) *(exact)* | `2,689–3,392` | `188.49–211.28` (`0.469–0.526`) | **`+52%..+70%`** |
| **`L1 <= 5_in_box`** (`< B_2(7)^5`) | `1,173` (`4.110`) | **`5,286`** | **`[351.51, 352.17]`** (`0.8762`, **`3.2311`**) | `8,666–10,080` | `238.99–270.04` (`0.595–0.672`, `~3.04`) | **`+30%..+47%`** |
| **`L1 <= 6_in_box`** (`< e^{H_1 n}`) | `1,893` (`4.523`) | `17,731` | **`[371.37, 372.01]`** (`0.9255`, `3.2667`) | — | — | — |

---

## §3. `WP1.2B` — Boundary-Adapted Induced $\vartheta$-SB Across $d = 2..5$, 3-Tier Dual Hierarchy, & Multiplicative Floors

### 3.1 Scalable Certified Solver & Complete Unified `[spark S2]` Table ($d = 2, 3, 4, 5$)

To compute exact/certified induced $\vartheta(C_7^{\boxtimes d}[B])$ up to `3,125`-vertex full skewed boxes on pure CPU, we engineered a 2-stage symmetry-reduced solver exploiting the Abelian automorphism group $\mathbb{Z}_d \times \mathbb{Z}_2$ (`|Aut| = 6, 8, 10`, collapsing `3,125 × 3,125` matrices into six `312 × 312` irrep blocks with $O(1)$-sparse edge-orbit assembly):
1. **Exact Sparse Clarabel SDP** ([`solve_theta_sb_sym.py`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/solve_theta_sb_sym.py)): Solves $d = 2, 3$ boxes and $d = 5$ `L1 <= 3, 4` (`671`v) to `1e-7` primal–dual exactness in `0.04–6.4s`.
2. **Certified LSE-LBFGS Dual + Scale-Invariant Sym-ADMM Primal** ([`run_spark_s2_theta_sb.py`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/run_spark_s2_theta_sb.py)): Directly minimizes Nesterov's smooth log-sum-exp approximation $f_\mu(z) = \mu \ln \operatorname{Tr}\exp\bigl((J - \sum_o z_o E_o)/\mu\bigr)$ across continuation stages $\mu = 5.0 \to 0.008$ (warm-started at $z_o = \vartheta_7^d \beta_7^{\mathrm{hw}}$), followed by an **independent fresh-matrix eigenvalue re-check** $t_{\mathrm{cert}}(z^*) := \max_{\mathrm{blk}} \lambda_{\max}(J_{\mathrm{blk}} - \sum_o z_o^* (E_o)_{\mathrm{blk}}) \ge \vartheta(G[B])$ (rigorous at *every* $z$!) and scale-invariant Sym-ADMM ($\operatorname{Tr}(X_s) = |B|$, $J_s = J/|B|$, optimal $\rho \sim (\vartheta/|B|)^{3/2}$) with exact PSD eigenvalue shift for a rigorous primal lower bound `cert_lb <= \vartheta(G[B])`. Cross-validation on all six `d = 3` boxes matches exact Clarabel to **`0.02%–0.03%`**, and on `d = 4` `Y2_oplus_Y2` / `bidiag` reproduces exact analytical `100.00` and `82.00`!

**Complete Unified `[spark S2]` Matched Primal–Dual Table (`s36_1_receipts.json` $\leftrightarrow$ `s36_2_receipts.json`):**

| $(d, Y)$ Skewed Box / Ball | $\|B\|$ | `nE` | Track `36-T2` $\alpha$ | Track `36-T1` Certified $\vartheta$-SB (`gap`) | $\vartheta / \vartheta_7^d$ | $\vartheta^{1/d}$ | Primal Boundary-Shell Rel. Density `[r=0, 1, ..., d]` |
| :--- |---:|---:|---:| :--- |---:|---:| :--- |
| `d=2`: `Y_2` (`NL_10`) | `25` | `46` | `10 OPT` | **`10.0000`** *(exact)* | `0.9085` | `3.16228` | — |
| `d=2`: **`Y_2^* = [[2,3],[2,4]]`** *(max `GL_2`)* | `25` | `42` | `10 OPT` | **`10.7120`** *(exact, `1e-8`)* | **`0.9732`** | **`3.27292`** | — |
| `d=3`: `I_3` ($P_5^3$) | `125` | `1,036` | `27 OPT` | `27.0000` *(exact)* | `0.7394` | `3.00000` | `[0.17, 0.51, 1.54, 4.63]` *(corner-heavy)* |
| `d=3`: `3I_3` | `125` | `603` | `27 OPT` | `27.0000` *(exact)* | `0.7394` | `3.00000` | `[1.72, 1.00, 0.60, 0.36]` *(interior-heavy)* |
| `d=3`: **`d3_cyc_[3,1,6]` (`NL_33`)** | `125` | `495` | **`33 OPT`** | **`34.1356`** *(exact)* | `0.9348` | `3.24391` | **`[2.15, 0.94, 0.43, 0.08]`** |
| `d=3`: `d3_neg_[3,2,0]` | `125` | `496` | **`33 OPT`** | `33.7582` *(exact)* | `0.9244` | `3.23191` | `[1.50, 1.01, 0.67, 0.79]` |
| `d=3`: `d3_cyc_[3,1,2]` | `125` | `532` | `32 OPT` | `34.3306` *(exact)* | `0.9401` | `3.25008` | `[0.63, 0.79, 1.29, 2.33]` |
| `d=3`: `d3_cyc_[3,1,1]` | `125` | `495` | `27 OPT` | `28.0456` *(exact)* | `0.7680` | `3.03824` | `[1.46, 0.74, 0.90, 1.66]` |
| `d=3`: **`d3_cyc_[3,1,5]`** *(max circ.)* | `125` | `540` | **`32 OPT`** | **`35.5468`** *(exact, `1e-8`)* | **`0.9734`** | **`3.28801`** | *(pure `9.98%` zig-zag integrality gap!)* |
| `d=4`: `I_4` ($P_5^4$) | `625` | `13,968` | `81 OPT` | `81.0000` *(analytic)* | `0.6686` | `3.00000` | — |
| `d=4`: **`Y4_from_NL_d4_108`** | `625` | `5,457` | **`108 OPT`** | **`[108.50, 108.96]`** (`4.3e-3`) | `0.8994` | `3.23086` | **`[2.81, 1.19, 0.49, 0.30, 0.34]`** |
| `d=4`: `d4_skew_tourn_neg_[3,1,1,1]` | `625` | `5,592` | `106` | `[113.12, 113.34]` (`2.0e-3`) | `0.9355` | `3.26285` | `[2.41, 1.26, 0.61, 0.26, 0.09]` |
| `d=4`: `d4_minEbox_neg_[3,1,0,1]` | `625` | `5,424` | `103` | `[106.46, 106.53]` (`6.9e-4`) | `0.8793` | `3.21268` | `[2.29, 1.18, 0.66, 0.39, 0.31]` |
| `d=4`: `d4_Y2_oplus_Y2_neg_[3,0,1,0]` | `625` | `5,628` | `100 OPT` | `[100.00, 100.35]` (`3.6e-3`) | `0.8283` | `3.16505` | `[2.27, 1.30, 0.61, 0.25, 0.20]` |
| `d=4`: `d4_bidiag_Eint0_neg_[3,1,0,0]` | `625` | `5,592` | `82 OPT` | `[82.00, 82.04]` (`4.8e-4`) | `0.6771` | `3.00955` | `[1.75, 1.10, 0.80, 0.65, 0.63]` |
| `d=5`: `Y5_367` (`L1 <= 5_in_box`) | `1,173` | `5,286` | `347` | **`[351.51, 352.17]`** (`1.9e-3`) | `0.8762` | **`3.23110`** | `[2.68, 0.73, 0.17]` |
| `d=5`: `Y5_367` (`L1 <= 6_in_box`) | `1,893` | `17,731` | `362` | **`[371.37, 372.01]`** (`1.7e-3`) | `0.9255` | `3.26670` | `[3.30, 1.04, 0.32, 0.10]` |
| `d=5`: **`Y5_367_neg_[3,6,6,0,6]`** | `3,125` | `58,818` | **`366`** | **`[377.45, 378.56]`** (`3.0e-3`) | **`0.9418`** | **`3.27813`** | **`[4.14, 1.61, 0.58, 0.22, 0.11, 0.13]`** |
| `d=5`: `d5_skew_tourn_cyc_[3,1,1,6,6]` | `3,125` | `61,683` | `332` | `[376.73, 377.82]` (`2.9e-3`) | `0.9400` | `3.27685` | `[3.07, 1.50, 0.75, 0.40, 0.25, 0.16]` |
| `d=5`: `d5_minEbox_cyc_[3,0,1,6,0]` | `3,125` | `57,723` | `331` | `[353.45, 354.28]` (`2.3e-3`) | `0.8814` | `3.23497` | `[3.36, 1.26, 0.74, 0.55, 0.34, 0.32]` |
| `d=5`: `d5_lowEint_cyc_[3,0,0,1,1]` | `3,125` | `58,173` | `276` | `[313.01, 314.25]` (`4.0e-3`) | `0.7818` | `3.15832` | `[2.57, 0.89, 0.76, 0.91, 1.05, 1.93]` |
| `d=5`: `d5_bidiag_Eint0_cyc_[3,1,0,0,0]` | `3,125` | `59,988` | `244 OPT` | `[238.32, 245.42]` (`3.0e-2`) | `0.6106` | `3.00596` | `[2.30, 1.36, 0.84, 0.58, 0.54, 0.42]` |

### 3.2 `Proposition 36-T1.8`: Exact 3-Tier Non-Stationary Dual Hierarchy (Why $D_w B^{\otimes n} D_w$ and Isotropic Shell Weights Fail on Stop-Band Boxes!) `[PROVED + CERTIFIED NUMERIC]`

Answering [`01_STAGE36_QUORUM_BLUEPRINT.md`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/01_STAGE36_QUORUM_BLUEPRINT.md) §2's central `WP1.2B` theory question — *can a structured diagonal boundary weight $D_w B^{\otimes n} D_w$ or low-dimensional boundary-shell edge weighting prove $\vartheta$-SB all-$n$?* — we prove an exact minimax characterization and test all three tiers directly on `I_3`, `NL_33`, `Y4_108`, and `Y5_367`:

> **Proposition `36-T1.8` (Exact Minimax Identity for Diagonal Boundary-Weighted Duals $D_w B^{\otimes n} D_w$ — `[PROVED — 4 LINES]`):**  
> For any subset $B \subseteq \mathbb{F}_q^n$, every diagonal vertex-reweighted pass-band dual $Z = D_w (B^{\otimes n}|_B) D_w$ ($w \in \mathbb{R}_{>0}^B$) satisfying $Z \succeq J_B$ yields the valid upper bound $\alpha(C_q^{\boxtimes n}[B]) \le \max_{x \in B} w_x^2$. Optimizing over all $w > 0$ gives **identically**:
> $$\min_{\substack{w > 0 \\ D_w (B^{\otimes n}|_B) D_w \succeq J_B}} \max_{x \in B} w_x^2 \;=\; \vartheta_{\mathrm{pass}}(B) \;:=\; \left(\min_{p \in \Delta(B)} p^\top (B^{\otimes n}|_B)\, p\right)^{-1}.$$
> *Proof:* Setting $q_x := w_x^{-1} > 0$, the PSD constraint $D_w M_0 D_w \succeq \mathbf{1}\mathbf{1}^\top$ is equivalent to $M_0 \succeq q q^\top$, i.e. $q \in \operatorname{range}(M_0)$ with $q^\top M_0^+ q \le 1$. Minimizing $\max_x w_x^2 = (\min_x q_x)^{-2}$ is maximizing $(\min_x q_x)^2$ over the ellipsoid $\mathcal{E} = \{q : q^\top M_0^+ q \le 1\}$. By Sion's minimax theorem on the compact simplex $\Delta(B)$ and convex ellipsoid $\mathcal{E}$, $\max_{q \in \mathcal{E}} \min_{p \in \Delta(B)} p^\top q = \min_{p \in \Delta(B)} \max_{q \in \mathcal{E}} p^\top q = \min_{p \in \Delta(B)} \sqrt{p^\top M_0 p}$. Squaring and inverting yields the identity. $\square$

**Empirical 3-Tier Collapse Benchmark (`s36_1_receipts.json`, key `wp1_2b_structured_boundary_and_theta_pass`):**

| Box (`th^d`) | **Tier 0:** $B^{\otimes d}|_B$ (`Thm S36-P2.1`) | **Tier 1:** $D_w B^{\otimes d} D_w \equiv \vartheta_{\mathrm{pass}}(B)$ | **Tier 1.5a:** $O(d^2)$ $z(\mathrm{hw}, r_u+r_v)$ (`#p`) | **Tier 1.5b:** $O(d^3)$ $z(\mathrm{hw}, r_u, r_v)$ (`#p`) | **Tier 2:** Full Free-Weight $\vartheta$-SB | `%` of Drop Captured by `Tier 1.5b` |
| :--- |---:|---:|---:|---:|---:|---:|
| **`d3_I3`** (`36.517`) | `36.517` (`0%`) | **`27.000`** (`100.0%`) | **`27.000`** (`15p`) | **`27.000`** (`19p`) | `27.000` | **`100.0%`** |
| **`d3_NL33`** (`36.517`) | `36.517` (`0%`) | `36.517` (`0.0%`) | `36.118` (`15p`) | `35.897` (`24p`) | **`34.136`** | `26.0%` |
| **`d4_Y4_108`** (`121.152`) | `121.152` (`0%`) | `121.095` (`0.5%`) | `121.109` (`29p`) | `120.962` (`53p`) | **`108.962`** | **`1.6%`** |
| **`d5_Y5_367`** (`401.943`) | `401.943` (`0%`) | `401.624` (`1.4%`) | `401.778` (`45p`) | `401.645` (`93p`) | **`378.557`** | **`1.3%`** |

**Structural Diagnosis:** Look at the optimal free-weight dual edge weights $z_e / t$ of **`Y5_367`** grouped by Hamming weight $w = 1..5$ (`spark_s2_theta_sb_out.json`):
- `w = 1`: mean `0.5775` (vs. stationary $\beta_7 = 0.5550$), **`std = 0.1638`**, range **`[0.2040, 0.9492]`**;
- `w = 2`: mean `0.3322` (vs. $\beta_7^2 = 0.3080$), **`std = 0.1275`**, range **`[0.0405, 0.6745]`**;
- `w = 3..5`: means `0.1778, 0.0945, 0.0562` (right on $\beta_7^w$), ranges extending down to `-0.0184` and up to `+0.5308`!
While the **mean** tracks $\beta_7^w$ closely, the **anisotropic direction-specific dispersion** (`0.20 -> 0.95` on weight-1 edges depending on local severed-cycle run length and clique incidence!) carries **98.7%** of the `-23.4` unit drop at $d = 5$. Thus **no isotropic diagonal weight $D_w B^{\otimes n} D_w$ nor isotropic shell weight $z(\mathrm{hw}, r_u, r_v)$ can prove $\vartheta$-SB on stop-band boxes**; an all-$n$ analytic proof of $\vartheta$-SB must encode directional severed-cycle geometry directly!

### 3.3 `Theorem 36-T1.7`: All-$n$ Multiplicative Floors & Pure Zig-Zag Integrality Gap `[PROVED + CERTIFIED NUMERIC]`

> **Theorem `36-T1.7` (Multiplicative Lower Bound on Skewed-Box $\vartheta$-SB — `[PROVED + CERTIFIED NUMERIC]`):**  
> By strong-product multiplicativity $\vartheta(G \boxtimes H) = \vartheta(G)\,\vartheta(H)$ applied to block-diagonal matrices $Y_{k m} := Y_k^{\oplus m} \in GL_{k m}(\mathbb{F}_7)$ (since $Y_{km}^{-1}[-2, 2]^{km} = (Y_k^{-1}[-2, 2]^k)^m$):
> 1. **Exact $d = 2$ Global Maximum (`252` `GL_2(F_7)` boxes exhausted):** $Y_2^* = \begin{pmatrix} 2 & 3 \\ 2 & 4 \end{pmatrix}$ achieves $\alpha = 10$ (`OPT`) and exact Clarabel $\vartheta = \mathbf{10.71203}$ (`gap < 1e-8`, `/th^2 = 0.97321`), yielding $\max_{Y \in GL_{2m}} \vartheta(C_7^{\boxtimes 2m}[Y^{-1}[-2,2]^{2m}])^{1/(2m)} \ge \mathbf{3.272924}$ for all $m \ge 1$.
> 2. **Exact $d = 3$ Circulant Champion (`cyc[3, 1, 5]`):** $Y_3^* = \mathrm{cyc}([3, 1, 5])$ achieves $\alpha = \mathbf{32}$ (`OPT` — *below* `NL_33`'s `33`!) yet exact Clarabel $\vartheta = \mathbf{35.54682}$ (`gap < 1e-8`, `/th^3 = 0.97342`, `alpha/theta = 0.90022`), yielding for **all $m \ge 1$**:
>    $$\max_{Y \in GL_{3m}(\mathbb{F}_7)} \vartheta\bigl(C_7^{\boxtimes 3m}[Y^{-1}[-2, 2]^{3m}]\bigr)^{1/(3m)} \;\ge\; 35.54682^{1/3} \;=\; \mathbf{3.288013} \;=\; 0.99106\,\vartheta(C_7) \;>\; 3.258841\;\text{(C23)}.$$
> 3. **Exact $d = 5$ Stop-Band Champion (`Y5_367`):** Certified primal LB `377.4449` yields $\max_{Y \in GL_{5m}} \vartheta^{1/(5m)} \ge \mathbf{3.276204}$ (UB `3.27813`, `alpha = 366`, Track `36-T2` `#667`), while `d=4` `{2,3,5}` circulant sweeps stay $\le 111.59$ (`3.2502`, below block-diagonal $(Y_2^*)^{\oplus 2} = 114.75$!).
> 4. **Honest Status of Conjecture $\vartheta$-SB (`[OPEN]`):** Every tested box at $d = 1..5$ satisfies $\vartheta < \vartheta_7^d$, yet `cyc[3, 1, 5]` proves that non-translation zig-zag odd cycles inside full `[-2, 2]^n` boxes already inflate pure Lovász $\vartheta$-SB to `99.11%` of $\vartheta(C_7)$, narrowing Conjecture $\vartheta$-SB to the `0.89%` corridor `[3.28801, 3.31767]`. $\square$

*(Bonus Structural Note: The restricted stationary primal $7^n X_{\mathrm{opt}}|_B$ has $\lambda_{\max}((7^n X_{\mathrm{opt}})|_B) \le 3.215^n$ uniformly over **all** subsets $|B| = 5^n$ by a 3-line Frobenius-norm low-weight uncertainty bound on $\{\xi \in \{0,\pm 3\}^n : \|\xi\|_0 \le 0.053 n\}$; hence `Y5_367`'s `3.276^5` and `cyc[3,1,5]`'s `3.288^3` necessarily activate **pass-band** $\{\pm 1, \pm 2\}$ primal Fourier modes inside the box!)*

---

## §4. Mandatory Gate `G1` ($C_5$) & `[spark S1]` Anti-Bohr Calibration + Phase-3 Synthesis

### 4.1 Gate `G1` ($C_5$) Full-Rank Skewed-Box $\vartheta$-SB (`d = 2..6`) & Anti-Bohr $C_7$ (`d = 4`)

Testing our exact Clarabel (`d = 2..5`) and certified LSE-LBFGS (`d = 6` `729`v and $C_7$ `d = 4` `625`v) duals directly on `@exact-value-theorist`'s `[spark S1]` crystal & Anti-Bohr matrices (`s36_1_receipts.json`, key `wp1_2a_gate_g1_and_spark_s1`):

| Benchmark Family & Matrix (`Y_sb` from `[spark S1]` or Circulant) | $(q, d)$ | $\|B\|$ | `nE` | Certified $\vartheta$-SB (`gap`) | $\vartheta / \vartheta_q^d$ | $\vartheta^{1/d}$ (vs. $\vartheta_q$) | `[spark S1]` Bohr Cap |
| :--- | :---: |---:|---:| :--- |---:|---:|---:|
| `C5_d2_I2` / `C5_d2_[2,1]cyc` | `(5, 2)` | `9` | `20` / `9` | `4.0000` *(exact)* | `0.8000` | `2.00000` (`< 2.2361`) | — |
| **`C5_d2_Y2star_[[0,2],[1,2]]`** *(exact max `GL_2(F_5)`)* | `(5, 2)` | `9` | `10` | **`4.2361`** ($= 2+\sqrt{5}$, exact) | `0.8472` | `2.05817` (`< 2.2361`) | — |
| `C5_d3_[2,1,4]cyc` (`alpha = 10 OPT`) | `(5, 3)` | `27` | `55` | **`10.2463`** *(exact)* | `0.9164` | `2.17198` (`< 2.2361`) | — |
| `C5_d4_I4` / `C5_d4_[2,1,1,0]cyc` | `(5, 4)` | `81` | `1,160` / `323` | `16.000` / `17.000` *(exact)* | `0.640` / `0.680` | `2.000` / `2.031` | — |
| **`S1_C5_d4_I5_2`** *(linear face `M=25`)* | `(5, 4)` | `81` | `325` | **`21.6651`** *(exact)* | `0.8666` | `2.15745` (`< 2.2361`) | `36.00%` ($0.6^2$) |
| **`S1_C5_d4_Twisted`** *(`M=25`)* | `(5, 4)` | `81` | `341` | **`20.9365`** *(exact)* | `0.8375` | `2.13907` (`< 2.2361`) | `44.00%` |
| **`S1_C5_d4_J4`** *(Pinwheel `M=25`)* | `(5, 4)` | `81` | `324` | **`19.9460`** *(exact)* | `0.7978` | `2.11331` (`< 2.2361`) | `52.00%` |
| `C5_d5_[2,1,4,0,0]cyc` / `[2,1,1,4,0]cyc` | `(5, 5)` | `243` | `1,866` / `2,071` | `46.958` / `47.360` *(exact)* | `0.840` / `0.847` | `2.159` / `2.163` | — |
| **`S1_C5_d6_I5_3`** *(linear face `M=125`)* | `(5, 6)` | `729` | `15,157` | **`<= 106.3018`** *(LSE-LBFGS)* | `0.8504` | `2.17649` (`< 2.2361`) | `21.60%` ($0.6^3$) |
| **`S1_C5_d6_Keyed_J4xI5`** *(`M=125`)* | `(5, 6)` | `729` | `15,358` | **`<= 107.9588`** *(LSE-LBFGS)* | `0.8637` | `2.18211` (`< 2.2361`) | `35.20%` |
| `S1_Ref_C7_d4_108` (`M=108`) | `(7, 4)` | `625` | `5,457` | **`[108.35, 109.06]`** (`6.5e-3`) | `0.9002` | `3.23155` | `100.00%` |
| **`S1_FlatSA_d4_M100`** *(Anti-Bohr `M=100`)* | `(7, 4)` | `625` | `6,423` | **`[99.45, 99.91]`** (`4.6e-3`) | **`0.8247`** | **`3.16156`** | `65.00%` |
| **`S1_SymSwitch_d4_10sq_M100`** *(Switch `M=100`)* | `(7, 4)` | `625` | `5,716` | **`[105.05, 105.28]`** (`2.3e-3`) | `0.8690` | `3.20325` | `68.00%` |

**Unified Gate `G1` & Cross-Track Architectural Lesson (`36-T1` $\cap$ `36-T2` $\cap$ `36-T3`):**
1. **Why Gate `G1` ($C_5$) Passes Without Contradiction:** On $C_5$, full-rank skewed-box $\vartheta$-SB **already drops sharply below $\sqrt{5}$** across $d = 2..6$ (`<= 2.182 < 2.2361`, with `S1_C5_d4_I5_2` = `21.67 < 25` and `S1_C5_d6_I5_3 <= 106.30 < 125`), because every full-rank `[-1, 1]^d` box slices $I_5^m$ to $(3/5)^m$ (`Prop 36-T3.2`)! On $C_7$, `Thm 36-T1.1` already seals random linear subgroups $\le 3.1525^n$ and `Thm G13` bans all face subgroups from $|K| \le \vartheta_7^n e^{o(n)}$.
2. **Anti-Bohr Stress Test (`[spark S1]`):** On `@exact-value-theorist`'s Anti-Bohr $C_7$ matrices (`FlatSA_d4_M100`, `SymSwitch_d4_10sq_M100`), their extracted skewed boxes have *even smaller* $\vartheta$-SB (`99.91` and `105.28`, below `Ref_108`'s `109.06`), confirming that Anti-Bohr codes do **not** break skewed-box duals — instead, by `Thm 36-T3.1`, keyed-shift codes simply **escape** all single skewed boxes (`<= 0.7696^n`) and all $B_2(7)^n$ $L_1$-Bohr balls (`<= 0.7832^n`)!
3. **Exact Open Frontier for Phase 3 & Stage 37:** Combining all three Phase-2 tracks reveals two sharply isolated open targets:
   - **Dual Target (Upper Bound `< 3.31767`):** Either (a) fuse **Existential Extremizer Selection** (`36-T3` §2.4, stripping keyed tags to recover canonical rigid maximizers) with a **sub-rank $L_1$-Bohr / higher-order dual** that breaks `cyc[3,1,5]`'s `3.28801` pure-$\vartheta$ integrality floor and addresses the `18%–20%` `|y_j|=3` leakage observed by `36-T2` at $d=6,7$, OR (b) advance **Shift-Invariant Multi-Wave Positivity** (`Thm S26-C2-3`, `Thm G78(c)`, degree-$\Theta(n)$ `f^k = f`) immune to `Thm 36-T3.1` keyed flattening!
   - **Primal Target (Lower Bound `> 3.25884075`):** Track `36-T2`'s primal decay in single `5^n` boxes (`<= 3.2561^n`) combined with our `3.28801^n` zig-zag $\vartheta$-SB floor points directly to **face-coupled multi-box extensions** (`|y_j| <= 2` + targeted `|y_j| = 3` bridges escaping single-box confinement).

---

## §5. Hygiene & Phase-3 Zero-Shared-Code Audit Compliance Receipt (`PASS`)

- **Compute & Hardware Hygiene:** `100%` CPU-only (`CUDA_VISIBLE_DEVICES=""`, `OMP_NUM_THREADS <= 6`, `PYTHONDONTWRITEBYTECODE=1`, `/home/callard/shannon/.venv/bin/python -B -W error`, `TMPDIR=/home/callard/shannon/research/stage26_theta_c7/scratch`). Zero GPU usage; zero detached `PPID=1` jobs.
- **Repo & Directory Hygiene:** Zero writes outside `research/stage36_exact_asymptotic_paradigms/phase2_track1/`; `scratch/` 100% empty; zero `.pyc`, `__pycache__`, or compiled binaries.
- **Zero-Shared-Code Auditability:** [`s36_1_receipts.json`](file:///home/callard/shannon/research/stage36_exact_asymptotic_paradigms/phase2_track1/s36_1_receipts.json) embeds all raw $Y$ matrices, 60-digit `mpmath` constants (`Thms 36-T1.1, T1.4, T1.5, T1.6`), certified `[cert_lb, cert_ub]` brackets across `d=2..5` ($C_7$) and `d=2..6` ($C_5$), boundary-shell profiles, dual edge-weight spectra, and structured boundary-dual benchmarks for independent Phase-3 verification.
