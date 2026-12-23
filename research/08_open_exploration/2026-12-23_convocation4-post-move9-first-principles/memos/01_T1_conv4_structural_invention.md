# Convocation 4 — Chair T1 Memo: Post-Move-9 Honest Assessment & First-Principles Structural Inventions

**Date:** 2026-12-23 · **Chair:** T1 (Algebraic & Structural, Chair 1 of 4)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Lean LB `3.258840066218353`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`); gap `0.058826` (`1.773%`, log-gap `0.0178903522`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Excluded (no tweaks below):** `T1-C3-L` (killed by Move 7c), `T1-C3-U`, `deg1=0` (Move 7b), finite-level conic/rank bounds, `exp206`/`exp211`.

---

## Executive Headline Findings

1. **Major analytic catch on Move 3b's `R_lin_avg` / `w_eff` prize (`proved (written)`, verified numerically in `0.01 s`):** Both `R_lin_avg` **and** `R_phi` suffer a **fatal `16%–26%` single-coordinate collision loss** against true ternary entropy $H_1$ at $\alpha \le 0.39$ (matching `n12_A` where $\alpha = 0.34$!). On a symmetric-marginal ternary code with **zero** `H(p) - L_n` gap, **`R_lin_avg/n` is strictly negative (`-0.0309..-0.0508`) across ALL $\alpha \in [0.20, 0.526]$** — proving `R_lin_avg >= 0` requires $H(p) - L_n \ge 0.0419..0.0608/c$ (`2.3×–3.4×` **larger** than the entire corridor gap `0.017890`!). **`R_lin_avg` stayed positive on `n<=24` linear crystals *only* because $r/n \le 1/3$ forces $H(p) - L_n \ge 0.098012\,n$ automatically!** By contrast, `R_phi` collapses to **`0.6%` loss (min gap `0.0020/c`)** precisely at the `k_3 = 1` Lovász equilibrium $\alpha^* = \frac{2u_1}{1+2u_1} = 0.526048$.
2. **Co-homomorphism host-graph ceiling lemma (`proved (written)`):** For **any** graph $H$ certified below $\vartheta(H)$ by fractional Haemers rank $\mathcal{H}_f^{\mathbb{F}}(H) < \vartheta(H)$ (including $G_{27}$, where $\mathcal{H}_f \le 7$), **no** embedding $C_7^{\boxtimes d} \le H^{\boxtimes m}$ can beat `3.5` (since $\mathcal{H}_f^{\mathbb{F}}(C_7) = 3.5$ forces $m/d \ge \ln 3.5 / \ln 7 = 0.643793 > \ln\vartheta(C_7)/\ln 7 = 0.616299$).
3. **Finite-power decay parallel between `C_7` and `Q_H` (`numerical`):** Move 9's `Q_H^2` ratios `r_{1->2} ≈ 0.601 (core), 0.664 (cl)` mirror `C_7`'s own `r_{1->2} = (1 - 10.302820/\vartheta^2)/(1 - 3/\vartheta) = 0.6681` (vs closed-neighborhood fractions `|N[0]|/|V| = 27/49 = 0.5510` on $Q_H$ and `3/7 = 0.4286` on $C_7$).

---

## 1. Honest Post-Move-9 Assessment of Algebraic / Structural Routes (`S3` & `S4`)

- **Co-homomorphism poset (`H_8 <= C_7 <= Q_H`, verified in `pre_conv4_cohom.json`):** Combining $H_8 \le C_7 \le Q_H$ with the quotient lift $\overline{K_7} \boxtimes Q_H \le C_7^{\boxtimes 3}$ (every IS $S \subseteq Q_H^k$ lifts to $S + H^k \subseteq C_7^{3k}$) forces **every** Vrana spectral point $\phi \in \Delta(\mathcal{G})$ to satisfy:
  $$\phi(H_8) \le \phi(C_7) \le \phi(Q_H) \le \frac{\phi(C_7)^3}{7}, \qquad \phi(\overline{Q_H}) \ge \frac{343}{\phi(C_7)^3}.$$
  *(Bounds on $\mathcal{H}_f^{\mathbb{F}}(Q_H)$: $3.5 \le \mathcal{H}_f^{\mathbb{F}}(Q_H) \le 6.125 = 3.5^3/7$. Note `Q_H` is NOT Galois-silent: $\sigma(\vartheta(Q_H)) = \sigma(\vartheta(C_7))^3/7 \approx 0.2955 \in (0, 5.2168)$.)*
- **Distance on `S3` (Global non-PSD / non-positive-map / non-rank Vrana point):** **Still at zero live candidates.** Buckets 16 + 38 + 39, Stage 29 `S29-A2`, Stage 40 `M2-1..M2-6`, and Stage 41 `CS41-All-s-PR` seal every known conic, positive-map, rank, and tensor-partition invariant. Our 2-line lemma above further proves **no fractional-Haemers host $H$** (like $G_{27}$) can certify $\Theta(C_7) < 3.5$ via co-homomorphic embedding $C_7^{\boxtimes d} \le H^{\boxtimes m}$. Any genuine `S3` object must be non-submodular, non-matrix-cone, non-positive-map, and **not** dominated by any $\mathcal{H}_f^{\mathbb{F}}$-host.
- **Distance on `S4` (`Q_H` & post-`Thm D2` fix):**
  - Move 9 (`Q_H^2`: `core in [22.8, 24.0]`, `cl in [22.0, 24.0]` vs `alpha=21, vartheta^2=27.2145`) shows `Q_H` behaves like a larger, higher-density twin of `C_7` under `S_3`-symmetric 3-point SDPs (`r_{1->2}` `0.601/0.664` vs `C_7`'s `0.6681`). It does **not** kill $\Theta(Q_H) = \vartheta(Q_H)$ — and even if it did, the implication is strictly one-way ($\Theta(Q_H)=\vartheta(Q_H) \implies \Theta(C_7)=\vartheta(C_7)$).
  - Move 7c permanently killed `T1-C3-L` (`I_10 × I_10` capped at `101`).
  - **The single sharpest unverified *structural* lower/dual bifurcation remaining on `S4/S6`** is the **repaired Step 19 `Thm D2`** (`P* = C_5[359, 19, 8, 8, 348] <= H_6[w] <= C_7^5`, normalized `p* = (0.4838, 0.0256, 0.0108, 0.0108, 0.4690)`): equality $C(C_5, p^*) = \lambda(C_5, p^*)$ proves $\Theta(C_7) \ge 3.2589102 > \mathrm{C23}$ (`d=700`), while strict inequality seals `H_6` and produces a non-$\vartheta$ Vrana spectral point on `C_5[q]`.
- **Distance on `S1` (`u_1`-face $\mathcal{P}_n$):** Move 8a showed `S_lt1` fails on `I_367` (`5 g_5 = 0.0272 < 3 g_3 = 0.0567`), and Move 7b showed `deg1=0` keeps `d=6` LNS frozen. Meanwhile, §2 below proves Move 3b's `R_lin_avg` prize is **strictly over-strong** on low-$\alpha$ distributions — shifting `S1` cleanly to the exact zero-loss `D_KL` / Total-Correlation identity and the $\alpha \to \alpha^*$ equilibrium.

---

## 2. Two Genuinely Novel Structural Mechanisms

### Mechanism 1 (`S1` — Analytic / Information-Algebraic): **`T1-C4-1` — Zero-Loss `D_KL` / Total-Correlation Decomposition & `k_3 = 1` Equilibrium Dichotomy on $\mathcal{P}_n$**

- **Status:** Collision-loss table & exact identities **`proved (written)`** (`0.01 s` exact arithmetic check); all-$n$ `TC` upper bound **`conjecture`**.

#### Exact Proof That `R_lin_avg` (and Low-$\alpha$ `R_phi`) Cannot Close `S1` on Zero-Gap Ternary Codes
For any symmetric-marginal ternary distribution $p_1 = (1 - \alpha, \alpha/2, \alpha/2)$ with entropy $H_1(\alpha)$, collision probability $C(\alpha) = (1-\alpha)^2 + \alpha^2/2$, and rate matching zero `H(p) - L_n` gap ($k^*/n = \frac{\alpha \ln(1/u_1)}{H_1(\alpha)}$):

| $\alpha$ | $H_1$ | `2 ln 2 (1-C)` (`loss%`) | $\varphi_3(C)$ (`loss%`) | `R_lin/n` (gap=0) | `R_phi/n` (gap=0) | Min gap for `R_lin >= 0` | Min gap for `R_phi >= 0` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.200` | `0.6390` | `0.4713` (`26.2%`) | `0.5233` (`18.1%`) | `-0.0309` | `-0.0213` | `0.0419` | `0.0261` |
| `0.300` | `0.8188` | `0.6446` (`21.3%`) | `0.6577` (`19.7%`) | `-0.0376` | `-0.0348` | `0.0477` | `0.0433` |
| **`0.340`** | `0.8767` | `0.7023` (`19.9%`) | `0.7286` (`16.9%`) | **`-0.0398`** | **`-0.0338`** | **`0.0497`** | **`0.0407`** |
| `0.400` | `0.9503` | `0.7763` (`18.3%`) | `0.8919` (`6.1%`) | `-0.0431` | `-0.0145` | `0.0528` | `0.0154` |
| `0.450` | `1.0001` | `0.8266` (`17.3%`) | `0.9725` (`2.8%`) | `-0.0460` | `-0.0073` | `0.0556` | `0.0075` |
| **`0.526`** ($\alpha^*$) | `1.0564` | `0.8831` (`16.4%`) | **`1.0497` (`0.6%`)** | **`-0.0508`** | **`-0.0020`** | **`0.0608`** | **`0.0020`** |

*(Compare every number in the last two columns against the entire corridor gap $\ln(\vartheta / \mathrm{C23}) = 0.017890$! At `alpha = 0.34`, `R_lin >= 0` demands $\Theta \le \vartheta e^{-0.0497} = 3.1568 < 3.258841$; `R_phi >= 0` demands $\Theta \le 3.1853 < 3.258841$! And at `alpha = 0.34`, predicting `n12_A` with its forced linear gap `H-L = 0.098012/c` gives `R_lin/n = +0.0387`, matching measured `+0.0401` to `0.0014`!)*

#### Exact Zero-Loss Reformulation (`T1-C4-1`)
For every $p \in \mathcal{P}_n = \Delta(\mathbb{Z}_7^n) \cap \ker(A_n)$, let $q_x(d) := \vartheta^n u_1^{\|d\|_0} p(x+d)$ ($d \in \{-1,0,1\}^n$, $\sum_d q_x(d) = 1$ for every $x \in \mathbb{Z}_7^n$), and let $\mu_{u_1}(d_i) = \frac{u_1^{|d_i|}}{1+2u_1}$ (`\alpha^* = 2u_1/(1+2u_1) = 0.526048`). Then **with zero collision loss and zero Jensen gap**:
$$H(p) - n\ln\vartheta \;=\; n\ln\frac{7}{\vartheta} - \mathbb{E}_{X\sim p}\!\Big[D_{\mathrm{KL}}(q_X \| \mu_{u_1}^{\otimes n})\Big] \;=\; n\ln\frac{7}{\vartheta} - \mathbb{E}_{X\sim p}\!\Big[\underbrace{\sum_{i=1}^n D_{\mathrm{KL}}(q_{X,i} \| \mu_{u_1})}_{\text{pinned by } k_3(\xi)=1:\; B_1(p)} \;+\; \underbrace{\mathrm{TC}(q_X)}_{\ge 0}\Big],$$
where $\ln(7/\vartheta) = 0.746648$ and $\mathrm{TC}(q_X) := \sum_{i=1}^n H(D_i \mid X) - H(D \mid X) \ge 0$ is the exact conditional **total correlation** of $q_X$.
- **Exact equilibrium dichotomy:**
  - **Low-$\bar\alpha$ branch ($\bar\alpha \le 0.42$):** `R_lin_avg` and `R_phi` are provably too lossy (`16–20%`); instead, at $\bar\alpha = 0.34$, `1`-coord KL is only `D_KL(0.34 || 0.526048) = 0.070156`, forcing **$\mathbb{E}_X[\mathrm{TC}(q_X)]/n \ge 0.676492 - o(1)$** (90.6% of the entire entropy budget!) for any near-$\vartheta^n$ distribution! Moreover, $\bar\alpha = 0$ is **strictly impossible** on $C_7^{\boxtimes n}$ (since $q_X = \delta_0 \implies p(X) = \vartheta^{-n}$ on all $X \in \operatorname{supp}(p) \implies |\operatorname{supp}(p)| = \vartheta^n \in \mathbb{Z}$, contradicting `CubicBounds.lean`, whereas `C_5^2` hits $\bar\alpha = 0, \mathrm{TC} = 0$ identically!).
  - **High-$\bar\alpha$ branch ($\bar\alpha \to \alpha^* = 0.526048$):** `B_1(p)/(2u_1 n) -> 0` and **`R_phi` becomes tight (`0.6%` loss, min gap `0.0020/c`)**, while `R_lin_avg` stays broken (`16.4%` loss!).

- **Closed Bucket(s) & hidden assumption(s) broken (one sentence):** Breaks **Bucket 45** (`R_2, R_J, R_{\mathrm{full}}$) and **Move 3b's `R_lin_avg` / `w_eff` framing** by eliminating the `16%–26%` single-coordinate collision proxy $\varphi_3(C)$ / $2\ln 2(1-C)$ and rewriting `H(p) - L_n` exactly as $n\ln(7/\vartheta)$ minus the $k_3=1$-pinned 1-coord KL plus conditional Total Correlation $\mathrm{TC}(q_X)$.
- **Dual prior-art citations:**
  - `atlas_query.py --search "u1 face"` $\to$ Buckets 20, 21, 22, 25, 26, 41, 42, 45 (`0` open seams).
  - `atlas_query.py --search "entropy"` $\to$ Buckets 7, 20–22, 25–26, 39, 41–42, 45 + `S1, S6`.
  - `archive_search.py "w_eff OR f_p(k) OR collision probability kernel P_n" --all` $\to$ 8 hits (`move3b`, `move3c`, Convocation 2 `T2-C2-1/2`).
  - `archive_search.py "total correlation AND (u_1 OR q_X OR P_n OR D_KL)" --all` $\to$ 8 hits (`W5_SP.md`, `BEAT1_T31_1`, `mlib.py` — none splits `H(p)-L_n` into `k_3=1`-pinned 1-coord KL + `TC(q_X)` or proves the `0.0497`/`0.0407` collision-loss impossibility on zero-gap ternary codes!).
- **Calibration Quartet check:** On `C_5^2` (`I_5`), $q_X = \delta_0$, $\bar\alpha = 0$, $D_{\mathrm{KL}}(q_X \| \mu_{u_5}^{\otimes 2}) = 2\ln(5/\sqrt{5})$, $\mathrm{TC}(q_X) = 0$, and $H(p) - L_2 = 0.000000$ exact (`0` overkill). On `C_5^4` keyed-flat ($M=25$), same exact `0`. (`W32.3, P_6, H_8, G_27`: `N/A`, $\mathcal{P}_n$-face identity.)
- **Exact `< 60 s` local falsifier (`N <= 343`, `< 80 MB` RAM):**
  1. On exact $\mathcal{P}_2$ (`49`v), $\mathcal{P}_3$ (`343`v), and existing Move 3b/4 crystals (`n = 3, 6, 9, 12`), compute exact $\big(\bar\alpha,\; \frac{1}{n}\sum D_{\mathrm{KL}}(q_{X,i}\|\mu_{u_1}),\; \frac{1}{n}\mathrm{TC}(q_X),\; \frac{1}{n}(H - L_n),\; \frac{1}{n} R_\varphi\big)$ and run Frank–Wolfe on $\mathcal{P}_3$ to **minimize** $\mathrm{TC}(q_X)/n$ and **maximize** $\bar\alpha(p)$ (testing whether ANY $p \in \mathcal{P}_3$ reaches $\bar\alpha \ge 0.42$ with small `H - L_n`!).
  2. **Decisive fork:** If minimizing $H - L_n$ on $\mathcal{P}_n$ drives $\bar\alpha \to \alpha^* = 0.526048$, **only `R_phi`** (never `R_lin_avg`) is a viable `S1` target; if minimizing $H - L_n$ stays at $\bar\alpha \le 0.40$, **`R_phi` also needs replacement** by a direct upper bound on $\mathrm{TC}(q_X)/n < \ln(7/\vartheta) - D_{\mathrm{KL}}(\bar\alpha \| \alpha^*)$ (i.e., proving `q_X` cannot concentrate 90.6% of its KL deficit into pure multi-coordinate total correlation!).

---

### Mechanism 2 (`S4 × S6 × S3` — Structural / Equality–Lower): **`T1-C4-2` — Repaired `Thm D2` Asymmetric `C_5[p*]` Capacity Test (`p* = (359,19,8,8,348)/742`) & Co-Homomorphic `Q_H` Host Audit**

- **Status:** Co-homomorphism `G_{27}` impossibility lemma **`proved (written)`**; `C(C_5, p*)` vs `lambda(C_5, p*)` **`open / conjecture`**.

#### Exact Formulation
Move 6c only tested `P_6 = (2,1,1,1,1)/6` and `P_7 = (2,2,1,1,1)/7` (nearly uniform types where `P_6` hit exact `I_45`). By contrast, the repaired **Step 19 `Thm D2`** (`r3_dual_prover.md#L145-L176`) embeds the **radically asymmetric** weighted 5-cycle
$$P^* = C_5[359, 19, 8, 8, 348] \;\le\; H_6[w] \;\le\; C_7^{\boxtimes 5}, \qquad p^* = (0.4838,\; 0.0256,\; 0.0108,\; 0.0108,\; 0.4690)$$
(almost a 2-vertex edge doublet `{0, 4}` carrying **95.3%** of all mass, with 3 tiny satellites `{1, 2, 3}`!). This creates an exact **structural two-way bifurcation**:
- **Equality:** $C(C_5, p^*) = \lambda(C_5, p^*) \implies \Theta(C_7) \ge 3.2589102 > 3.2588408$ (`C23 d=700`) **structurally, without a finite-power trophy search!**
- **Strict gap:** $C(C_5, p^*) < \lambda(C_5, p^*) \implies$ **seals `H_6` permanently** and exhibits a genuine **non-$\vartheta$ Vrana spectral point on `C_5[q]`** (escaping Buckets 16, 38, and 39 on weighted $C_5$!). *(Check whether $\mathcal{H}_f^{\mathbb{F}}(C_5, p^*) < \lambda(C_5, p^*)$ first so we know if any gap is Haemers or genuinely non-Haemers!)*

Simultaneously, apply the exact verified co-homomorphism chain $H_8 \le C_7 \le Q_H$ and $\overline{K_7} \boxtimes Q_H \le C_7^{\boxtimes 3}$ to check `Q_H`'s exact **fractional Haemers ceiling** $\mathcal{H}_f^{\mathbb{F}}(Q_H) \in [3.5, 6.125]$ (remember `vartheta(Q_H) = 5.216755`: if $\mathcal{H}_f^{\mathbb{F}}(Q_H) < 5.216755$ over ANY field $\mathbb{F}$, it kills $\Theta(Q_H) = \vartheta(Q_H)$ in one line without touching `C_7`!).

- **Closed Bucket(s) & hidden assumption(s) broken (one sentence):** Breaks **Move 6c's near-uniform `P_6/P_7` restriction** (testing the exact `95.3%`-doublet `p*` from repaired `Thm D2`, which governs `Theta(C_7) >= 3.2589102` vs a non-$\vartheta$ `C_5[q]` point) and checks **Bucket 16's untested `Q_H` field-rank** (since `Q_H` is a 49-vertex quotient with $\vartheta = 5.2168$, NOT bounded below by `6.125`!).
- **Dual prior-art citations:**
  - `atlas_query.py --search "vrana"` $\to$ Buckets 36, 37, 43, 47 + `S3, S6` (reflects fixed `Thm D2` erratum!).
  - `archive_search.py "C_5[q] OR H_6[w] OR substitution AND Vrana" --all` $\to$ 8 hits (`cycle35`, `cycle36`, `wp22_h6_analytic_check.py`, `cross_field_playbook.md`).
  - `archive_search.py "H_8 <= C_7 OR C_7 <= Q_H OR co-homomorphism P_n OR pullback u_1" --all` $\to$ 8 hits (`pre_conv4_cohom.py` confirming `H_8 <= C_7 <= Q_H`).
- **Calibration Quartet check:**
  - `C_5` uniform (`U`) & `C_5^4` keyed-flat: $\mathcal{H}_f(C_5, U) = 2.5 > \sqrt{5}$, and $\lambda(C_5, U) = \ln\sqrt{5}$.
  - `G_27`: $\mathcal{H}_f(G_{27}) \le 7 < 9 = \vartheta(G_{27})$ (positive control for any `minrk(Q_H)` check!).
  - `W32.3`, `P_6 = 3`, `H_8 = 3.301694`: Any strict `C(C_5, p*) < \lambda(C_5, p*)` gives a Vrana point on `C_5[q]` (not claimed as a direct $\Theta(C_7) < \vartheta(C_7)$ upper bound per fixed `Thm D2`!).
- **Exact `< 60 s` local falsifier (`N <= 343`, `< 80 MB` RAM):**
  1. **Part A (`p*` weighted `C_5`):** Compute (i) exact **weighted fractional Haemers / `minrk`** LP on `C_5` with weights `p* = (359,19,8,8,348)/742` (does $\mathcal{H}_f^{\mathbb{F}}(C_5, p^*) < \lambda(C_5, p^*)$?), and (ii) exact **block-scaled `C_5[m_0, m_1, m_2, m_3, m_4]`** small rational approximant `q = (6, 1, 0/1, 0/1, 6)` / `(7, 1, 1, 1, 7)` (Wait: `P*` puts `95.3%` on `{0, 4}`, which is an **edge** of `C_5` — compute exact $\alpha(T_q)$ and $\vartheta(T_q)$ vs `2^{H(q)}`/Marton $\lambda(C_5, q)$ for `q = (a, 1, 1, 1, a)`, `a = 2, 3, 4` AND exact `alpha_w(C_5^k, (p*)^{\otimes k})` at `k = 2, 3, 4` (`N = 25, 125, 625` sparse!) to test whether `C_5` at extreme doublet asymmetry exhibits a **real gap** `C(C_5, p*) < lambda(C_5, p*)` or saturates at `3.2589102`!).
  2. **Part B (`Q_H` exact `minrk` check, `N = 49 <= 343`):** Compute `minrk` over $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_7$ and rank-`<= 5` circulant/$\mathrm{Aut}$-invariant fitting matrices over $\mathbb{Q}/\mathbb{R}$ on `Q_H` (`49`v, $\vartheta(Q_H) = 5.216755$). If `minrk(Q_H) <= 5`, that **immediately kills** $\Theta(Q_H) = \vartheta(Q_H)$ in `< 30 s`! *(Note: `minrk(Q_H) <= 5` kills `Q_H` equality ONLY, not $\Theta(C_7) = \vartheta(C_7)$.)*

---

## Summary Table for Chairs T2–T4

| Proposal | Seam | Core Status | Closed Assumption Broken | `< 60 s` Decisive Test (`N <= 343`) |
|---|---|---|---|---|
| **`T1-C4-1`** | `S1` | Collision-loss table `proved (written)`; `TC` bound `conjecture` | Bucket 45 + Move 3b `R_lin_avg`/`w_eff` (shows `R_lin>=0` requires gap `0.042..0.061/c`, `2.3–3.4×` full corridor!) | Exact `(\bar\alpha, D_KL, TC, H-L, R_phi)` on `P_2, P_3`, Move 3b crystals + FW `min TC` / `max \bar\alpha` on `P_3` |
| **`T1-C4-2`** | `S4 × S6 × S3` | `G_{27}` host-impossibility lemma `proved (written)`; `p*` & `Q_H` rank `open` | Move 6c near-uniform `P_6/P_7` restriction + untested `Q_H` `minrk` (`[3.5, 6.125]`) | Weighted `C_5` at extreme doublet `p*` (`k=2,3,4` + `minrk`) + `Q_H` `minrk_{F_2,F_3,F_7,R}` (`<= 5` kills $\Theta(Q_H)=\vartheta(Q_H)$!) |
