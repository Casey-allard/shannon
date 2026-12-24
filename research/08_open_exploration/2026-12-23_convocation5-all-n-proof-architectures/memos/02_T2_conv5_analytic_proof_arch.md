# Convocation 5 — Chair T2 (Analytic & Entropic): Move 10 Diagnosis, Critique of Chair T1, & All-$n$ Proof Architectures

**Date:** 2026-12-23 · **Chair:** T2 (Analytic & Entropic; 2 of 4 sequential)  
**Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (log-gap `0.0178903522`). **Both `<` and `=` remain OPEN.**  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.  
**Anti-loop compliance:** Zero re-proposals of `R_lin_avg`, `R_phi`, naive polymatroidal `TC(q_X)`, finite `C_5^n[T_P]` sweeps, `Q_H` linear `I+cA`/`F_2,F_3` rank-5, `exp206/211` lifts, `deg1=0`, `T1-C3-L`, `T1-C3-U`, `S_lt1` sweeps, `q/|q|`, or closed Buckets 1–50.

---

## 1. Honest Technical Critique of Chair T1 (`01_T1_conv5_algebraic_proof_arch.md`)

1. **Exact constant correction verified (`proved (written)`):** `rho* = ln(F_0)/ln(vbar) = 0.606193906098` (`F_0 = 1.572416528431`, `vbar = 2.109916264175`) and `eta_max = (1 - 2/c_vt)*ln(2)/ln(7) = 0.08285286` are exact.
2. **Major prior-art / direction catch on Architecture 1 (`Open Lemma T4-DenseV`):**
   - **Partly superseded by Stage 41 Move 4 (`M4_DENSEV_FMAX6_AND_U_DUAL.md`, not cited by T1!):** Stage 41 already built and verified the exact Bochner zero-gap quotient-lifting dual (`S41-10` / `Thm M4-2`, incl. the exact `+c(delta_0 - |L|^{-1} 1_L)` gauge symmetry!) and **found the $r=6$ dense rank-1 shear `th_219`** ($t_0 = 0$, `BUT = 0` in all 4 views, `3×[1,1,2]` weight-3 orbits), driving **2-block** $\vartheta(G(M))/F_0^6$ to `0.9871` (**`0.99784^6`** — effectively dead!) and **2-block** $\vartheta'(G(M))/F_0^6$ monotonically up **`0.9238 -> 0.9734 -> >= 0.97874`**!
   - **Aimed at the wrong cut (`Thm M4-3`):** Stage 41 proved that the 2-block `T4-DenseV` explosion is a **bad-cut basis artifact** of `[I_r | M | B_3]`. Including the 3rd block $B_3$ (or Edmonds re-pairing) collapses `th_219` straight back from `0.8816 F_0^6` to **`0.6214 F_0^6 = 0.9238^6`** (`k=2` lifted $\vartheta'$, zero climb above $r=2$!), and exact $\mathbb{F}_7$ Nullstellensatz certifies `m_3 <= 3` with zero LP. Thus **any** live linear architecture should target **3-block `[I_r | M | B_3]`** `U`-sensitive cuts — NOT 2-block `G(M)`!
   - **Scope reality check:** Even a complete proof of `Theta_lin(C_7) < vartheta(C_7)` + `NL-1` (`eta < 0.082853`) does **not** move unrestricted nonlinear $\Theta(C_7)$.
3. **Architecture 2 (`Q_H` `45v` `d=1` Gröbner) — clean, honest, narrow:** Properly scoped as `Q_H`-only (cannot bound $\Theta(C_7)$ below $\vartheta$). Main practical risk is biclique explosion across `216` zero-pairs on `W_{41}`; even `[1]` leaves fractional $\mathcal{H}_f^{\mathbb{F}}(Q_H) \in [4.5826, 6.125]$ open.
4. **`F14-C1` (`T_{d(n)}^{tr}` growing-degree tracial SOS):** Correctly identified by T1 as genuinely unsealed outside Buckets 16 + 38 + 39 (not a multiplicative Vrana point), though unresolvable by any fixed-`n` computation.

---

## 2. Brutal Diagnosis of Move 10 & the `4.1×` `Delta_n` Plunge (`proved (written)`)

1. **Exact crossing upper bound (no mystery in Move 10's plunges):** For **any** independent set $I_n \subseteq C_7^{\boxtimes n}$ with rate $|I_n|^{1/n} = \vartheta(C_7)\,e^{-\varepsilon_n}$ ($\varepsilon_n \ge 0$), testing $p = \mathrm{Unif}(I_n)$ yields $p^\top W_s^{\otimes n} p = |I_n|^{-1}$ for all $s \in [u_1, 1]$, hence $L_n^*(s) \le \varepsilon_n$. Meanwhile, on `[u_1, 1.02 u_1]`, the `p_2*` bulk curve satisfies $\Lambda_2^*(s) \ge \lambda_0 = 0.17279$ (`0.18850` at `r=1.005`), so $L_{\mathrm{bulk}}(s) \ge \lambda_0 \ln(s/u_1)$. Therefore **every** code $I_n$ **necessarily** crosses below `p_2*` at:
   $$\ln\!\frac{s_{\mathrm{cross}}(n)}{u_1} \;\le\; \frac{\varepsilon_n}{\lambda_0} \qquad (\lambda_0 \in [0.17279,\, 0.18850]).$$
   Exact match to Move 10:
   - **`I_367` (`d=5`, $\varepsilon_5 = 0.01819$):** predicts `r <= 1.1013..1.1110`; observed **`(1.0600, 1.0812)`** (`s in (0.588, 0.600)`).
   - **`I_1120` (`d=6`, $\varepsilon_6 = 0.02908$):** predicts `r <= 1.1668..1.1833`; observed **`(1.0812, 1.1200)`** (`s in (0.600, 0.622)`).
2. **Why `Delta_n` and `Renyi2_D` plunged `3.7×–4.1×`:** Because $\Delta_n(s) \le F_s(\Lambda_n^*(s)) = h_2(\Lambda_n^*) + \Lambda_n^* \ln(2s)$, dropping $\Lambda_n^*$ across the crossing (`I_367: 0.164 -> 0.055`, `I_1120: 0.150 -> 0.052`) **automatically forces** $\Delta_n(s)$ to plunge (`0.180 -> 0.044 -> 0.019` on `I_367`; `0.182 -> 0.049` on `I_1120`). Notice also an **exact identity** matching all 3 decimal places of Move 10's printout:
   $$\mathrm{R\acute{e}nyi2}_D(s) := -\frac{1}{n}\ln\frac{\|p_s^*\|_2^2}{m_n^*(s)} = -\frac{1}{n}\ln\mathbb{E}_q[q_{\mathrm{stay}}] \qquad \big(\text{since } q_{\mathrm{stay}}(X) = p_X / m_n^*(s) \text{ on } \operatorname{supp}(p_s^*)!\big)$$
   Verify: `I_367 r=1.06: e^{-5*0.1418}=0.492`, `r=1.081: e^{-5*0.0283}=0.868`, `r=1.12: e^{-5*0.0126}=0.939`; `I_1120 r=1.081: e^{-6*0.1416}=0.427`, `r=1.12: e^{-6*0.0382}=0.795`!
3. **Unvarnished logical verdict:** **No property of the fixed-`d=2` `p_2*` bulk curve alone can protect ANY fixed interval $[s_1, s_2] \subset (u_1, 1)$ against a hypothetical $\varepsilon_n \to 0^+$ sequence of codes.** If $\Theta(C_7) = \vartheta(C_7)$, then $\varepsilon_n \to 0^+$ drives $s_{\mathrm{cross}}(n) \to u_1^+$ and $\Delta_n(s) \to 0$ for every fixed $s > u_1$. Therefore **closing `S1` requires an independent obstruction against $\varepsilon_n \to 0^+$** — directly at $s_0 = u_1$ or inside a shrinking window $s_0 = u_1 + O(\varepsilon_n)$.

---

## 3. Two Concrete All-$n$ Analytic Proof Architectures (`S1` — Non-Banned)

### Architecture 1 (`T2-C5-1`, Seam `S1`) — Twisted-Section Phase-Locking (`\gamma_k`) Proof of `Lemma A33-1` Stability $(\mathrm{S}_{u_1})$ Directly Against $\varepsilon_n \to 0^+$

**Closed Bucket(s) & Assumption(s) Broken (1 sentence):** Breaks **Bucket 45** (`R_2, R_J, R_{\mathrm{full}}`, `R_lin_avg`, `R_phi` collision relaxations) and **Move 10's fixed-`d=2` `p_2*` bulk argument** by attacking exact log-convex stability $(\mathrm{S}_{u_1})$ directly through the zero-loss complex $\omega^3$-twisted section $\gamma_k(x) = \vartheta^{n-1}\langle y_k, W_{u_1}^{\otimes(n-1)} y_k\rangle$ (sensitive to inter-slice phase decoherence, not marginal `|y_k|`).

- **Dual prior-art lookup citations:**
  - `atlas_query.py --search "linear"` & `--search "isoperimetric"` $\to$ Buckets 20, 26, 36, 39, 45, 47 (`0` isoperimetric buckets/seams).
  - `archive_search.py "twisted section OR A33-1 OR marginal rigidity OR omega^{-3t}" --all` $\to$ 8 hits: `stage33/00_ADVERSARIAL_DIRECTION_AUDIT.md` §4.2–4.3 (`Lemma A33-1` `[PROVED]`, `y_k` formula), `BEAT1_T33_A_CONFLICT_PHASE_DUAL.md`, `S33_A_CONFLICT_FRONTIER_G8.md` (**confirming Stage 33 never measured $\gamma_k(I_n)$ phase coherence across `d=2..5` champion codes or proved the exact `C_5` vs `C_7` `u`-cap!**).
- **Exact Theorem & Lemma Chain (`Theta(C_7) < vartheta(C_7)`):**
  - **Lemma 1 (`proved (written)` — `Lemma A33-1`):** Fix $u_1 \le s_0 < s_1 \le 1$ and $c, \varepsilon > 0$. If $F_x(s_0) \le e^{\varepsilon n} m_n(s_0) \implies \kappa_x(s_0) \ge cn$ for all $n, x$, then $\Theta(C_7) \le \vartheta(C_7) e^{-\min(\varepsilon, c\ln(s_1/s_0))} < \vartheta(C_7)$.
  - **Lemma 2 (`proved (written)`, verified `<= 3.89e-16` in `0.2 s`):** For every $x \in \mathcal{P}_n(C_q)$ ($q \in \{5, 7\}$, $m = (q-1)/2$, $\omega = e^{-2\pi i m/q}$), define the $\omega^m$-twisted section $y_k(z) := \sum_{t\in\mathbb{Z}_q} \omega^{-mt} x(z; x_k=t)$ and $\gamma_k(x) := \vartheta_q^{n-1}\langle y_k, W_{u_q}^{\otimes(n-1)} y_k\rangle$. Then:
    $$\Lambda_n(u_q^+) \;=\; \frac{2}{\bar\vartheta_q}\!\left(u_q - \frac{1}{n}\sum_{k=1}^n \gamma_k(x)\right) \;\ge\; 0 \quad\implies\quad \frac{1}{n}\sum_{k=1}^n \gamma_k(x) \;\le\; u_q.$$
    **Exact controls verified (`0.2 s` Python):**
    - **`C_5^2 I_5`:** `Lam = 0.000000`, `mean_gamma = 0.618034 == u_5` (`|y_k| = x_{-k}`, `coh = u_5 = 0.618034` — exact root of $1 + 2u_5\cos(4\pi/5) = 0$!).
    - **`C_7^1 p_1`:** `Lam = 0.234113`, `mean_gamma = 0.307979 == u_1^2` (`coh = 1.000000`, 100% marginal!).
    - **`C_7^3 n3_base`:** `Lam = 0.254749`, `mean_gamma = 0.286208` (`coh = 0.286208`, **even though `|y_k| = x_{-k}` holds with zero loss!**).
  - **Lemma 3 (WEAKEST LEMMA — Phase-Decoherence Cap Against $\varepsilon_n \to 0^+$, `conjecture`):** There exists $c > 0$ such that for all $n \ge 1$ and all $x \in \Delta(\mathbb{Z}_7^n)$ with $F_x(u_1) \le e^{\varepsilon n}\vartheta^{-n}$ (in particular, $x = \mathrm{Unif}(I_n)$ for any $|I_n| \ge \vartheta^n e^{-\varepsilon n}$):
    $$\frac{1}{n}\sum_{k=1}^n \gamma_k(x) \;\le\; u_1 - c + O(\varepsilon)!$$
    *(Key distinction from Stage 33 §4.3: Stage 33 blamed marginal rigidity resisting `|y_k| = x_{-k}`, **but `n3_base` already satisfies `|y_k| = x_{-k}` identically and still loses `0.2688` below `u_1` purely through inter-slice phase decoherence $\operatorname{Re}(y_k(z)\overline{y_k(z')})$ across adjacent $z \sim z'$!** On $C_7$, $\cos(6\pi d / 7) \in \{-0.9010, -0.2225, +0.6235\}$ lacks the exact $C_5$ single-shift cancellation `1 + 2u_5 cos(4pi/5) = 0`.)*
- **Exact `< 60 s` Weakest-Lemma Falsifier (`matrix-free`, `< 40 MB` RAM):**
  Evaluate `mean_gamma`, `coh_k = gamma_k / gamma_k^{abs}`, `gamma_k^{marg} = |xhat_k(m)|^2`, and `gamma_k^{nonmarg}` (plus the exact `B_0(n)` deficit `F_x(u_1)\vartheta^n - 1` for off-face $I_n$!) on:
  - Controls: **`C_5^2 I_5`** (`mean_gamma = u_5 = 0.618034`), **`C_5^4` keyed-flat `I_25`** (`mean_gamma = u_5` exact!).
  - Exact `u_1`-face minimizers `n = 1, 2, 3` (`p_1`, `p_2*`, `P_3 min Lambda`).
  - True champion codes **`I_10 (d=2)`, `I_33 (d=3, orb 0/503/928)`, `I_108 (d=4)`, `I_367 (d=5)`** (matrix-free Kronecker matvec!).
  **Decisive fork:** If `mean_gamma` (minus `B_0` excess) on `I_10 -> I_33 -> I_108 -> I_367` climbs steadily toward `u_1 = 0.554958` (matching `C_5^4`), **phase-decoherence cap fails** and $(\mathrm{S}_{u_1})$ has no known hook at `u_1`; if it stays capped far below `u_1` (e.g. `<= 0.35`, with `coh` dropping) **while** `|I_n|^{1/n}` jumps `3.162 -> 3.258`, it pins down the exact **twisted-section operator inequality** to prove!

---

### Architecture 2 (`T2-C5-2`, Seam `S1`) — Exact `q_stay` / Isolated-Core Expansion Dichotomy (`\mathbb{E}[q_{\mathrm{stay}}] = e^{-n \cdot \mathrm{R\acute{e}nyi2}_D}`)

**Closed Bucket(s) & Assumption(s) Broken (1 sentence):** Breaks **Bucket 45** (all lossy collision bounds `R_2, R_J, R_{\mathrm{full}}`) and **Move 10's descriptive readout** by converting the exact identity $\mathbb{E}_q[q_{\mathrm{stay}}] = e^{-n\cdot\mathrm{R\acute{e}nyi2}_D(s)}$ into a **zero-loss isolated-core $\mathcal{C}_n(s_0)$ stability contradiction** valid on any fixed $s_0 \in (u_1, 1)$.

- **Dual prior-art lookup citations:**
  - `archive_search.py "q_stay OR Renyi2_D OR ln q_X OR p_2* bulk" --all` $\to$ 0 prior hits using `q_stay(X) = p_X / m_n*(s)` and core $\mathcal{C}_n(s_0)$!
  - `archive_search.py "eps -> 0 AND Theta = vartheta OR near-optimal codes AND W_{u_1}" --all` $\to$ 8 hits (`A33-1`, `r0_bounds.py`, `R32-4` — none links Move 10's `E[q_stay] = e^{-n Renyi2_D}` to the isolated-core threshold $\mathcal{C}_n(s_0)$!).
- **Exact Theorem & Lemma Chain (`Theta(C_7) < vartheta(C_7)`):**
  - **Lemma 1 (`proved (written)` — Exact `q_stay` identity):** At any KKT global minimizer $p_s^*$ of $m_n(s) = \min_{p\in\Delta} p^\top W_s^{\otimes n} p$, $q_{\mathrm{stay}}(X) = p_X^* / m_n^*(s) \in [0, 1]$ identically on $\operatorname{supp}(p_s^*)$. Hence:
    $$\Delta_n(s) \;\ge\; \mathrm{R\acute{e}nyi2}_D(s) \;=\; -\frac{1}{n}\ln\mathbb{E}_{X\sim p_s^*}[q_{\mathrm{stay}}(X)], \qquad \text{so } \mathbb{E}_q[q_{\mathrm{stay}}] \le e^{-cn} \;\Longrightarrow\; \Theta(C_7) \le \vartheta e^{-c} < \vartheta.$$
  - **Lemma 2 (`proved (written)` — Isolated-core forcing):** For any $\tau \in (0, 1)$, let $\mathcal{C}_n(s_0; \tau) := \{x \in \operatorname{supp}(p_{s_0}^*) : p_x^* \ge \tau\, m_n^*(s_0)\}$ (vertices where at least fraction $\tau$ of KKT energy is self-weight, so neighbor weight is $\le (1-\tau) m_n^*(s_0)$!). By Markov on $1 - q_{\mathrm{stay}}$:
    $$\Delta_n(s_0) \le \varepsilon \;\Longrightarrow\; \mathbb{E}[q_{\mathrm{stay}}] \ge e^{-\varepsilon n} \;\Longrightarrow\; p_{s_0}^*\!\big(\mathcal{C}_n(s_0; \tau)\big) \;\ge\; 1 - \frac{1 - e^{-\varepsilon n}}{1 - \tau}.$$
    On $\mathcal{C}_n(s_0; \tau)$ (with $\tau = 1/2$), every vertex obeys **$p_x^* \ge \frac{1}{2} m_n^*(s_0)$** — so **at most `2/m_n^*(s_0)`** vertices can sit in $\mathcal{C}_n$ AND every pair $x, y \in \mathcal{C}_n$ with $x \sim y$ satisfies $s_0^{d_H(x,y)} \le 2(1-\tau) = 1$ (and for $\tau = 1 - \eta$ near $1$, **forbids all edges of Hamming weight $d_H(x,y) < \frac{\ln(1/(2\eta))}{\ln(1/s_0)}$** — turning $\mathcal{C}_n$ into an almost-independent set whose **exterior** $p$-weighted boundary density is $\le 2\eta$!).
  - **Lemma 3 (WEAKEST LEMMA — No `e^{-\varepsilon n}` Low-Boundary Core in $C_7^{\boxtimes n}$ at $s_0 > u_1$, `conjecture`):** At fixed $s_0 \in (u_1, 0.65)$ (where $s_0 < 0.65$ keeps $O(1)$-cluster surgery non-optimal!), **no** global minimizer $p_{s_0}^*$ of $m_n^*(s_0)$ satisfies $\mathbb{E}[q_{\mathrm{stay}}] \ge e^{-\varepsilon n}$ (equivalently, the `1`-step move probability $p_{\mathrm{move}} = 1 - \mathbb{E}[q_{\mathrm{stay}}]$ cannot remain exponentially small in $n$ without violating $m_n^*(s_0) \le \vartheta^{-n} e^{n L_n^*(s_0)}$).
- **Calibration Quartet Check:** On `C_5^2 I_5` and `C_5^4` keyed-flat, $q_{\mathrm{stay}} \equiv 1$, $\mathcal{C}_n = I$, $p^*(\mathcal{C}_n) = 1$ identically (`0` overkill). On `G_27` (`alpha=6 < 9`), `m_1(s) = 1/6` for `s >= 0.70` has `q_stay = 1` (**confirming** Lemma 3 MUST be restricted to `s_0 < s_{\mathrm{surg}}(G)` — on `G_27`, `s_0 in [u_1, 0.70)`!).
- **Exact `< 60 s` Weakest-Lemma Falsifier (`matrix-free`, `< 40 MB` RAM):**
  On Move 10's exact global minimizers (`d = 2..6`: `I_10, I_33, I_108, I_367, I_1120`) at `r = 1.04, 1.06, 1.081, 1.12`, measure:
  1. The core fraction $p^*(\mathcal{C}_n(s; \tau))$ at $\tau = 0.5, 0.9$,
  2. The **exact** conditional move weight $\mathbb{E}_q[a \mid a \ge 1]$ (checking whether the core $\mathcal{C}_n$ is blocked by low-`d_H` edges or high-`d_H` `a ≈ n` edges as $d$ grows `2 -> 6`!),
  3. The **exact** `p_move` ratio `(1 - E[q_stay]) / (n * Lambda_n*)` and whether `|I_n|`'s `S_lt1` edge-deficit forces $p^*(\mathcal{C}_n(s; 0.9))$ to drop strictly below `1` even when `I_n` is an exact optimal code (`I_367` at `r=1.081` already has `E[q_stay] = 0.868`, `p_move = 0.132` — check **`d=7 I_{3686}`** if needed on `wick`!).
  *(Honest limit: Lemma 3 faces the exact same `eps_n -> 0` barrier as `T2-C5-1` unless an independent combinatorial bound rules out low-boundary $\mathcal{C}_n$ cores near $s_0 = u_1 + o(1)$!)*

---

## Summary Table for Chairs T3 & T4

| ID | Target | Status | Closed Wall Broken | `< 60 s` Weakest-Lemma Falsifier |
|---|---|---|---|---|
| **T1 Audit** | `T4-DenseV` | `Stage 41 M4` already drove 2-block `th_219` to `0.99784^6` ($\vartheta$) & `0.97874^6` ($\vartheta'$); `Thm M4-3` collapsed it at 3-block | Re-aim linear endgame to **3-block** `[I_r\|M\|B_3]`, not 2-block `G(M)` | — |
| **Move 10 Audit** | `p_2*` vs `I_n` | Exact bound `ln(s_cross/u_1) <= eps_n / 0.1885`; `p_2*` alone cannot defend any `[s_1, s_2]` against `eps_n -> 0` | Retires fixed-`d=2` bulk-only arguments | — |
| **`T2-C5-1`** | `S1` (all-$n$) | `Lemma A33-1` + exact $\gamma_k(x)$ identity `proved (written)`; phase-decoherence cap `conjecture` | Bucket 45 + Stage 33 `|y_k|=x_{-k}` focus (`n3_base` loses purely via phase!) | `gamma_k, coh_k, B_0` deficit on `C_5^4` + `I_10..I_367` (`d=2..5`, matrix-free) |
| **`T2-C5-2`** | `S1` (all-$n$) | Exact `q_stay` / `Renyi2_D` / isolated-core $\mathcal{C}_n(\tau)$ lemma `proved (written)`; no-core-at-`s_0` `conjecture` | Bucket 45 lossy bounds (zero-loss `q_stay` core) | `p*(C_n(tau))`, `E_q[a\|a>=1]`, `p_move/(n*Lam)` on Move 10 `d=2..6` |
