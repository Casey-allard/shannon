# Convocation 2 — Chair T2 Memo: Post-Move-5 Unvarnished `S1` Audit, Analytic Inventions, & Critique of Chair T1

**Date:** 2026-12-23 · **Chair:** T2 (Theoretical Mathematician — Analytic & Entropic)  
**Corridor (unchanged):** `3.2588407547461085` (`computer-assisted (exact)`, `C23 d=700`; Cycle24A local `3.2588407547489267`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`proved (Lean)`).  
**Honesty tags:** `proved (Lean)` · `proved (written)` · `computer-assisted (exact)` · `numerical` · `refuted/closed` · `conjecture`.

**Direct acknowledgment of Convocation 1 limits:** Convocation 1 left `S2` open pending a `d=3` dual check and `G_2/G_3/G_4` audit, and left `R_\varphi` vulnerable to single-order diagnostics; Move 2 settled `S2_COLLAPSE` (`Z_b, Y_2, Y_3, Y_4 <= 4.0e-9`, `core == 6blk`, `r_{2->3} = 0.414179 < 3/7`), and Move 3b proved `R_2 < 0` at `n=12` was a pure coordinate-ordering artifact (`R_2_avg = +0.472..+0.488`).

---

## (a) Unvarnished Distance Audit on `S1` & the Analytic Frontier

Moves 1–4 turned `S1` from a black-box numerical scan into a razor-sharp inequality:
$$H(p) - L_n \;\ge\; R_\varphi^{\mathrm{avg}}(p) \;\ge\; R_{\mathrm{conv}}^{\mathrm{avg}}(p) \;\ge\; R_{\mathrm{lin}}^{(2\ln 2),\mathrm{avg}}(p) \;=\; 2\ln 2 \sum_{k=0}^{n-1} f_p(k) - \ln(1/u_1)\,\mathbb{E}_q[a],$$
requiring $\rho_{\mathrm{avg}}(p) := \frac{\sum_{k=0}^{n-1} f_p(k)}{\mathbb{E}_q[a]} \ge \rho_{\mathrm{crit}}(u_1) := \frac{\ln(1/u_1)}{2\ln 2} = 0.424774595 + c$ uniformly on $\mathcal{P}_n$ (or on global minimizers $p_s$ over a fixed interval $[s_1, s_2] \subset (u_1, 1)$).

### Why `w_eff = 0.333..0.352` and `rho_avg >= 0.508` Refused to Drop — Two Honest Reasons
1. **Linear hitting-plane crystals are structurally trapped far above $\vartheta(C_7)$ (`proved (written)`):** By the ramified-prime ideal factorization $(7) = (1+2u_1)^3$ (`Gen 4-5 Thm G13/G15`, `exp16`, verified in Move 3c), every linear hitting subspace $K \le \mathbb{F}_7^n$ satisfies $r = \dim K \le \lfloor n/3 \rfloor$. Hence:
   $$|K^\perp| = 7^{n-r} \ge 7^{2n/3} = 3.659306^n \;\implies\; \frac{H(p) - L_n}{n} \ge \ln\!\frac{7^{2/3}}{\vartheta(C_7)} = 0.098012 \quad \forall K.$$
   On `n=12, r=4` crystals, revealing $k$ coordinates yields a factor-graph unit-propagation / 2-core transition with check-to-variable ratio $r/n \le 1/3$. On `n3_base` (`r=1`), revealing $1$ coordinate uniquely resolves $2\delta_2 + 3\delta_3 = -\delta_1 \in \{-1,0,1\}$ (hence $f(0)=1, f(1)=f(2)=0$, exact `w_eff = 1/3`). On `n=12`, the 4 coupled equations stay undetermined until `k/n ≈ 0.29`, giving the S-curve (`gamma ≈ 2.74..3.98`) with `w_eff = 0.3465..0.3518` and `rho_avg = 0.5077..0.5153`. **Notice the erosion already visible per coordinate:** `R_lin_avg / n` drifts `0.04044 (n3_base) -> 0.04006 (n12_A) -> 0.03963 (n12_sa_best)` — and Move 3b did **not** compute the $S_n$-average on the `n24` `F_2`-mixed record (only default order `0.03675/c`). Thus **crystal scans CANNOT test the near-$\vartheta$ boundary** because linear crystals are banned from dropping below `3.6593^n`!
2. **Non-crystal extreme points at `n = 2, 3` are too small — and `k_3(\xi) = 1` is blind to $C_5$ vs. $C_7$ (`proved (written)`):**
   - At $n=2, 3$, `P_2` and `P_3` have zero near-codes ($\alpha(C_7^3) = 33$, $\mu^*(I_{33}) = 0.6576$), so `w_eff` stays huge (`0.703..0.830` on projections, `0.333` on `n3_base`).
   - **Critical reality check on `k_3(\xi) = 1`:** The exact Fourier marginal identity
     $$\mathbb{E}_q[\alpha_i] = \frac{2u_1}{1+2u_1} - \frac{1}{1+2u_1} B_{1,i}(p) \qquad (C_7: 0.526048;\;\; C_5: 0.552786)$$
     **holds verbatim on $C_5$**, where the exact keyed-flat code $p_C \in \mathcal{P}_4(C_5)$ saturates **$B_1(p_C) = 2u_1(C_5) n$, $\Lambda = 0$, $w_{\mathrm{eff}} = 0$, and $R_{\mathrm{lin}}^{\mathrm{avg}} = 0$ identically!**
   - Furthermore, the exact KKT equality on $\mathcal{P}_n(C_7)$, $W_{u_1}^{\otimes n} p = \vartheta^{-n} \mathbf{1}$, forces any $\Lambda(p) = 0$ witness to satisfy $p_x \equiv \vartheta(C_7)^{-n}$ on its entire support, i.e., $|\operatorname{supp}(p)| = \vartheta(C_7)^n \in \mathbb{Z}$ — forbidden for every finite $n \ge 1$ by `CubicBounds.lean`, **yet providing zero uniform-in-$n$ quantitative lower bound** (because `CubicBounds.lean` only forbids exact zero, not exponentially small $\Lambda_{\min}(n) = e^{-cn}$!).

### Bottom-Line Distance Estimate for `S1`
`S1` is **NOT** a dead end — `R_lin_avg > 0` is the cleanest surviving upper-bound target in the entire repository — **but it is currently missing the one ingredient separating $C_7$ from $C_5$ at the `u_1`-face.** Because (i) 2-point `Q_n` gives $\Lambda_{\min} = 0$ identically (`1.39e-17`), (ii) pairwise `k=0->1` tangents overshoot S-curves by `15.6–25.7%`, (iii) crystal `E_1/nonDC` and `B_1/E_1` collapse (`0.059/0.022` at `n=12`), and (iv) generic `B_0 = 0` + `k_3 = 1` are saturated by $C_5$, **no proof of `S1` can come from generic `B_0 = 0` or crystal averages alone.** It must inject either (1) off-face $s \to 1^-$ Motzkin–Straus/shadow-defect rigidity specific to $C_7$, OR (2) a genuinely asymmetric non-uniform graph where exact codes are excluded (such as Track W weighted $C_5$).

---

## (b) Two Genuinely Novel Analytic / Entropic Mechanisms

### Candidate 1 (`T2-C2-1`, Seam `S1` / Upper `<`) — Off-Face `s = 1 - \varepsilon` Single-Slope 2-Replica Collision & Exact `C_7` Diagonal-Pair / Shadow-Defect Regime
- **Status:** `conjecture` (exploits Move 4's off-face asymptotic tightness `R_lin_avg / R_phi_avg -> 0.998` and `rho / crit: 1.270 -> 9.475`).
- **Exact mathematical definition:**
  For $s = 1 - \varepsilon \in [0.65, 1)$ and any global minimizer $p_s \in \arg\min_{p \in \Delta(\mathbb{Z}_7^n)} p^\top W_s^{\otimes n} p$ ($W_s = I + s A(C_7)$), apply the exact $S_n$-averaged single-slope 2-replica collision bound:
  $$\Delta_n(s) \;=\; \frac{H(p_s) + \ln m_n(s)}{n} \;\ge\; \frac{2\ln 2}{n}\sum_{k=0}^{n-1} f_{p_s, s}(k) - \ln(1/s)\,\Lambda_n(s),$$
  where $\Lambda_n(s) = \mathbb{E}_{q_s}[a]/n$ and $f_{p_s, s}(k) = \mathbb{E}_{|S|=k,\, i\notin S}\big[\Pr_{q_s}(Y_i^{(1)} \ne Y_i^{(2)} \mid X, Y_S^{(1)} = Y_S^{(2)})\big]$.
  As $\varepsilon = 1 - s \to 0^+$, the critical threshold **collapses linearly to zero**:
  $$\rho_{\mathrm{crit}}(1-\varepsilon) \;=\; \frac{\ln\frac{1}{1-\varepsilon}}{2\ln 2} \;=\; \frac{\varepsilon}{2\ln 2} + O(\varepsilon^2) \qquad \big(0.3107 \text{ at } s=0.65,\;\; 0.0760 \text{ at } s=0.90,\;\; 0.0370 \text{ at } s=0.95\big),$$
  while **every** global minimizer $p_{1-\varepsilon}$ obeys the Motzkin–Straus KKT balance $(W_{1-\varepsilon}^{\otimes n} p)_x = m_n(1-\varepsilon)$ on $\operatorname{supp}(p)$ and $\ge m_n(1-\varepsilon)$ off-support.
  **Exact structural dichotomy being targeted:** By R30-1, $\frac{1}{n}\ln\alpha_n = \ln\vartheta - \int_{u_1}^1 \Lambda_n(s)\frac{ds}{s}$, and $\Delta_n(s) \le F_s(\Lambda_n(s))$. Hence proving on **any** fixed interval $[s_1, s_2] \subset [0.65, 0.99]$ that
  $$\frac{1}{n}\sum_{k=0}^{n-1} f_{p_s, s}(k) \;\ge\; \Big(\frac{\ln(1/s)}{2\ln 2} + c\Big)\,\Lambda_n(s) \qquad (c > 0)$$
  (or equivalently: **no** global minimizer $p_s$ at $s = 1 - \varepsilon$ can concentrate its edge mass $\Lambda_n(s)$ on **full-diagonal $a = n$ adjacent pairs** where conditioning on 1 coordinate collapses $f_{p_s, s}(k)$ to $O(1/n)$!) **unconditionally implies $\Theta(C_7) < \vartheta(C_7)$** — bypassing the `u_1`-face `w_eff` problem completely!
  *Why this distinguishes $C_7$ from $C_5$:* On $C_5^{\boxtimes 2m}$, $p_s \equiv p_C$ (exact code, $\Lambda = 0$) satisfies exact Lovász-shadow tiling $r_{p_C} \equiv 1$ (`c_5 + c_5^2 = 1`, `Var(r) = 0`). On $C_7^{\boxtimes n}$, `c_7 + c_7^2 = 0.862936 < 1` forces strictly positive shadow fluctuation (`Var(r_I) > 0`), and any off-IS mass $z$ added to a near-code $I$ with $O(1)$ neighbors in $I$ yields `a = 1`, giving `w_eff -> 0.5`, `f_0 / bar_alpha -> 2.0`, and **`rho_avg -> 1.0000 >> 0.0760`**! The **only** geometric adversary that could collapse $\rho_{\mathrm{avg}}(p_{1-\varepsilon}; 1-\varepsilon)$ below `0.0760` is a **full-Hamming-weight `a ≈ n` diagonal-pair cluster** (two disjoint near-IS sets mutually adjacent in all $n$ coordinates, carrying weight $(1-\varepsilon)^n$!).

- **Closed Bucket(s) & Hidden Assumption(s) Broken (one sentence):**
  Breaks **Bucket 45** (`R_2, R_J, R_{\mathrm{full}}`, Gibbs-CE, SDPI, and pairwise tangents — replaces log-based/pointwise bounds on `u_1` with the 99.8%-tight single-slope `S_n`-averaged collision ratio at $s = 1 - \varepsilon$ where $\rho_{\mathrm{crit}} = O(\varepsilon)$) and **Bucket 09** (avoids uniform-mode $T_\rho$ by evaluating directly on KKT global minimizers $p_{1-\varepsilon}$).

- **Dual Prior-Art Citations:**
  - `atlas_query.py --search "transfer"` $\to$ Bucket 46 (0 hits on off-face `R_lin_avg`).
  - `archive_search.py "1-epsilon OR near s=1 OR Motzkin perturbation OR s -> 1" --all` $\to$ 8 hits (`04_A2`, `02_T2`, `cycle34`, `stage11`, `stage12`, `wave5`) — **0 hits** testing the `s = 1 - \varepsilon` diagonal-pair adversary on `f_{p_s, s}(k)`!
  - `archive_search.py "f_{p,s} OR off-face R_lin OR diagonal pair s=0.9 OR s=1-epsilon" --all` $\to$ 0 hits on this exact mechanism (prior `move4` only swept `C_7^{1,2,3}` to `s = 0.90`).
  - `archive_search.py "Balog-Szemeredi OR BSG OR additive energy AND u1 OR P_n" --all` $\to$ confirmed BSG sketches in `stage25` did not use off-face `f_{p_s, s}(k)`.

- **Calibration Quartet Check:**
  - **`C_5` & keyed-flat `C_5^4`:** **PASS** (`p_s = p_C` gives $\Delta = \Lambda = f_{p,s}(k) = 0$ identically for all $s \in [u_1(C_5), 1]$).
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694`:** `N/A` as a standalone graph functional (implies $\Theta(C_7) < \vartheta(C_7)$ directly via R30-1 + $F_s^{-1}$).
  - **`G0` ghost/null separation:** Separates exact codes (`0`) from random sets (`R_lin_avg > 0` strongly).
  - **`G_27` positive control:** On $G_{27}$ ($\Theta \le 7 < 9$), global minimizers for $s \in [u_1(G_{27}), 1)$ must satisfy $\Delta_n(s) > 0$ — test `rho_avg / rho_crit(s)` on $G_{27}$ at $s = 0.65, 0.80, 0.90$!

- **Exact `< 60 s` Numerical Falsifier:**
  1. **Adversarial diagonal-pair / twin-code test (`C_7^{2, 3, 4}`, `< 15 s`):** Take two disjoint optimal IS sets $I, I'$ at Hamming distance $a \in \{1, \dots, n\}$ (in particular, `I' = I + (1,1,...,1)` — exact `a = n` diagonal shift!), form $p_t = (1-t)\mathrm{Unif}(I) + t\,\mathrm{Unif}(I')$ at $s = 0.70, 0.80, 0.90, 0.95$ (plus **exact global minimizers** of $m_3(s)$ and $m_4(s)$ / `n=6, 12` hitting-plane crystals lifted to $s = 0.70, 0.90$!), and measure **`w_eff(p; s)`**, **`f_0 / bar_alpha`**, and **`rho_avg / rho_crit(s)`**.
  2. **Decisive fork:** On `I' = I + (1,...,1)`, check if `rho_avg` drops **below** `rho_crit(s)` (at $s = 0.90$, `0.0760`) — AND if it does, check whether that mixture can satisfy the **global KKT optimality condition** $(W_s^{\otimes n} p)_x = m_n(s)$ on $I \cup I'$ and $\ge m_n(s)$ outside! (Also run the `G_27` `n=1` `s = 0.70, 0.90` positive control.)

---

### Candidate 2 (`T2-C2-2`, Seam `S6 × S1` / Cross-Domain Upper `<`) — Track W Weighted $C_5$ Marton–Lovász Face $\mathcal{P}_n(C_5, P)$ + `R_\varphi` / `R_{\mathrm{lin}}^{(2\ln 2)}` Collision Entropy Engine
- **Status:** `conjecture` (brand-new fusion of Seam `S1`'s surviving `R_lin_avg / R_\varphi` engine with Seam `S6` Track W's exact reduction `C(C_5, P) < lambda(C_5, P) => Theta(C_7) < vartheta(C_7)`).
- **Exact mathematical definition:**
  Let $P \in \Delta(V(C_5))$ be any non-uniform full-support rational probability vector on $C_5 = \mathbb{Z}_5$ (e.g., $P_6 = (2,1,1,1,1)/6$, $P_7 = (2,2,1,1,1)/7$, or rational approximations to Step 19's $P^* = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235)$). Let $(u_i, c)$ be the optimal orthonormal representation of $C_5$ attaining Marton's $\lambda(C_5, P) = \sum_i P_i \ln \frac{1}{\langle u_i, c\rangle^2}$, and form the positive-semidefinite Marton–Lovász kernel:
  $$W^*(P)_{ij} \;:=\; \frac{\langle u_i, u_j\rangle}{\langle u_i, c\rangle \langle u_j, c\rangle} \qquad \big(W^* \succeq 0,\;\; W^*_{ii} = x_i^{-1},\;\; W^*_{ij} = 0 \text{ on non-edges of } C_5\big).$$
  *(If any edge entry $W^*_{ij} < 0$, substitute the entrywise-nonnegative Marton dual $Z^* \succeq 0, Z^*_{ij} \ge 0$ attaining $\lambda(C_5, P)$.)*
  Define the **fixed-type `s`-tilted kernel** $W_s^*(P)_{ii} = W^*_{ii}$, $W_s^*(P)_{ij} = s\,W^*_{ij}$ on $C_5$-edges ($s \ge 1$), and $m_n(s; P) := \min_{p \in \Delta(T_P^n)} p^\top W_s^*(P)^{\otimes n} p$. At $s = 1$, Cauchy–Schwarz with $c^{\otimes n}$ proves **$m_n(1; P) \ge 1$** identically (defining the exact Marton–Lovász face $\mathcal{P}_n(C_5, P) := \{p \in \Delta(T_P^n) : p^\top W^*(P)^{\otimes n} p = 1\}$), while at $s \to \infty$, $m_n(s; P) \to e^{n\lambda(C_5, P)}/\alpha(C_5^{\boxtimes n}[T_P^n])$.

  At **any** KKT minimizer $p^*$ of $m_n(s; P)$ on $\Delta(T_P^n)$, $(W_s^* p^*)_x = m_n(s; P)$ on $\operatorname{supp}(p^*)$, so the tilted pair law $q(x, y) := p^*_x p^*_y W_s^*(P)^{\otimes n}(x,y)/m_n(s; P)$ has exact $X$-marginal $p^*$ — hence **exact** coordinate frequency $P$ and $\sum_{i=1}^n \mathbb{E}_q[\ln W^*_{X_i, X_i}] = n\lambda(C_5, P)$ identically! The exact chain rule gives:
  $$H(p^*) + \ln m_n(s; P) - n\lambda(C_5, P) \;=\; \sum_{i=1}^n \mathbb{E}_q[H(q_i)] - \sum_{i=1}^n \mathbb{E}_q\!\Big[\ln\!\frac{s^{-1} W^*_{X_i, X_i}}{W^*_{X_i, Y_i}}\,\mathbf{1}_{Y_i \ne X_i}\Big]$$
  $$\;\ge\; R_\varphi^{\mathrm{avg}}(p^*; P, s) \;\ge\; R_{\mathrm{lin}}^{(2\ln 2),\mathrm{avg}}(p^*; P, s) \;=\; 2\ln 2 \sum_{k=0}^{n-1} f_{p^*, s}(k) - \sum_{i=1}^n \mathbb{E}_q\!\Big[\ln\!\frac{s^{-1} W^*_{X_i, X_i}}{W^*_{X_i, Y_i}}\,\mathbf{1}_{Y_i \ne X_i}\Big].$$
  **Why this is a genuinely new cross-domain breakthrough lever:**
  1. **Alphabet shrinks from $7 \to 5$, cubic Galois root $\to$ simple rational/quadratic weights**, and **no exact $\lambda(C_5, P)$-attaining code exists** for non-uniform $P$ (for `P_6 = (2,1,1,1,1)/6`, even $\vartheta(T_{P_6}) = 45 \ll 108 = e^{6\lambda}$!).
  2. **Asymmetric edge penalties break uniform $C_5$'s exact saturation:** Unlike uniform $C_5$ (where $P = U$ has $Z^* = \sqrt{5}(I + u_1(C_5)A)$ and $I_5^{\otimes k} \in \mathcal{P}_{2k}$ hits $0$ identically), a non-uniform $P$ assigns **different** edge costs $\ln\frac{W^*_{aa}}{W^*_{ab}}$ across the 5 edges of $C_5$ while constraining every codeword to the exact $T_P^n$ frequency manifold!
  3. **One-line reduction to $\Theta(C_7) < \vartheta(C_7)$:** Proving $H(p^*) + \ln m_n(s; P) - n\lambda(C_5, P) \ge c n$ uniformly in $n$ on any fixed interval $[s_1, s_2] \subset (1, \infty)$ for **even one** non-uniform full-support $P$ gives $C(C_5, P) < \lambda(C_5, P)$ via Danskin (`R30-1`), which by Step 19 `Thm D2` **unconditionally implies $\Theta(C_7) < \vartheta(C_7)$!**

- **Closed Bucket(s) & Hidden Assumption(s) Broken (one sentence):**
  Breaks **Bucket 03/27** and [`2026-12-18_trackw-smalltype-lp`](../../2026-12-18_trackw-smalltype-lp/README.md) (which tested only Lovász $\vartheta(T_P) \to e^{\lambda(C_5, P)}$ by Vrana Prop. 3.4 and the $P$-blind naive type-margin Delsarte LP), and breaks **uniform-$C_5$ degeneracy** of `S1` (replaces unweighted $C_7$ with Marton-weighted fixed-type $C_5$).

- **Dual Prior-Art Citations:**
  - `atlas_query.py --search "weighted C5"` $\to$ 0 buckets, 0 seams; `atlas_query.py --search "Marton"` $\to$ Seam `S6` only.
  - `archive_search.py "R_phi weighted C_5 OR R_phi T_P OR fixed-type entropy face OR Marton Z R_phi" --all` $\to$ 8 hits (`trackw-smalltype-lp`, `weighted-c5-type-adaptive`, `H22-015 x H22-001` endpoint test) — **0 hits** applying `R_\varphi` or `R_{\mathrm{lin}}^{(2\ln 2),\mathrm{avg}}` on $\mathcal{P}_n(C_5, P)$!
  - `archive_search.py "C_5 weighted Z_ij u_1-face OR weighted Motzkin-Straus C_5" --all` $\to$ confirmed untried.
  - `archive_search.py "R_lin_avg OR w_eff AND C_5" --all` $\to$ 0 hits combining `R_lin_avg` / `w_eff` with non-uniform $C_5$ types.

- **Calibration Quartet Check:**
  - **`C_5` uniform (`P = U`) & keyed-flat `C_5^4`:** **PASS** ($W^*(U) = \sqrt{5}(I + u_1(C_5)A(C_5))$, exact codes $I_5^{\otimes k}$ and keyed-flat $I_{25} \in \mathcal{P}_4(C_5, U)$ give $H + \ln m - n\lambda = R_\varphi = R_{\mathrm{lin}}^{\mathrm{avg}} = 0$ identically!).
  - **`W32.3` / `P_6 = 3` / `H_8 = 3.301694`:** `N/A` as a standalone graph functional (implies $\Theta(C_7) < \vartheta(C_7)$ via Step 19 `Thm D2`).
  - **`G0` ghost/null separation:** Exact zero-conflict codes in $T_P^n$ have $\Lambda = 0, R_{\mathrm{lin}} = 0$; flat uniform $\mathrm{Unif}(T_P^n)$ has strongly positive $R_{\mathrm{lin}}^{\mathrm{avg}}$.
  - **`G_27` positive control:** Same exact formula applies to non-uniform types on $G_{27}$ (and non-uniform $C_5[q]$ at $q=(359,19,8,8,348)$ where $\alpha_w = 367 < 367.5886 = \vartheta_w$).

- **Exact `< 60 s` Numerical Falsifier:**
  1. Solve Marton's 5-vertex SDP (`CLARABEL`, `< 0.1 s`) for $P_6 = (2,1,1,1,1)/6$, $P_7 = (2,2,1,1,1)/7$, and $P^* = (0.700903, 0.013184, 0.010228, 0.008450, 0.267235)$ (verify $W^*(P)_{ij} \ge 0$ on all 5 edges!).
  2. On $P_6$ (`|T_{P_6}| = 360` — dense `360×360` is `< 1.1 MB` RAM, or `P_5 = (2,1,1,1,0)/5` `|T_P| = 60` first!), minimize $p^\top W_s^*(P)^{\otimes 6} p$ over $\Delta(T_{P_6})$ at $s = 1.0, 1.05, 1.20, 1.40, 1.618$ (Frank–Wolfe / SLSQP, `< 15 s`), and compute **`Delta_n(s)`, `Lambda_n(s)`, `R_phi_avg`, `R_lin_avg`, and `rho_avg / rho_crit(s)`**!
  3. **Decisive check:** Compare the per-coordinate `R_lin_avg / n` curve on $P_6$ vs. uniform $P = (1,1,1,1,1)/5$ (`n=4, 6`, exact `0.0000`!). Also test whether **`P_6`'s Marton face $\mathcal{P}_6(C_5, P_6)$ is strictly smaller/cleaner** than $C_7$'s $\mathcal{P}_3(C_7)$ (`|T_{P_6}| = 360` vs `343`), checking if $W^*(P_6)$ has **any** zero modes in the $S_n$-orbital algebra! *(Note: even on $P_6$, verify $m_6(1; P_6) \ge 1$ — in fact, since $\vartheta(T_{P_6}) = 45 < 108$, check whether $m_6(1; P_6) > 1$ strictly, which would explain finite-size `45 vs 108` immediately!)*

---

## (c) Direct Technical Critique of Chair T1's Proposals (`T1-C2-U` and `T1-C2-L`)

### Critique 1 — `T1-C2-U` ($\Lambda^2(\mathbb{C}^{m_{01}+1})$-Anchored Class #1 `2+2` Partition Rank on $C_5^2, \overline{C_7}^2, C_7^2$)

**Verdict: `ALIVE & HIGH-UPSIDE — WITH 3 MANDATORY TECHNICAL REPAIRS`.**

1. **Connected-vs-disconnected verification (`PASS`):** `archive_search.py` surfaced [`gen2_proposal.md`](../../../research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/spectrum/gen2_proposal.md) `Theorem 10`, which collapses **both** $\operatorname{pr}_{\overline{\mathbb{F}}}(T)$ and $\underline{\operatorname{pr}}_{\overline{\mathbb{F}}}(T)$ to $\operatorname{minrk}_{\overline{\mathbb{F}}}(G)$ / $\mathcal{H}_f^{\overline{\mathbb{F}}}(G)$ ($= 7/2 = 3.5$ on $C_7$) for **every connected** mask $\mathcal{T}$ on $[s]$. Class #1 (`(01; 23)`) is **disconnected** ($K_2 \sqcup K_2$), so it **legitimately escapes `Theorem 10`**.
2. **Repair 1 — Unproved soundness of *border* partition rank $\underline{\operatorname{pr}}_{\mathbb{C}}$ on Class #1 (`CRITICAL`):** T1 asserts that if *border* $\underline{\operatorname{pr}}_{\mathbb{C}}$ drops below `6` on $C_5^{\boxtimes 2}$, *"that immediately breaks Bucket 16's `minrk = 6` Haemers floor."* **Soundness is unproved!** Naslund's linear-subspace-killing induction proves **exact** $\operatorname{pr}_{\mathbb{F}}(T) \ge \alpha(G)$ for Class #1, **NOT** $\underline{\operatorname{pr}}_{\mathbb{C}}(\langle m \rangle_4) = m$ for $s = 4$ (taking a Zariski limit $T_\varepsilon \to T_0$ can collapse the chosen linear subspace $W_\ell$!). Before investing compute in `eps`-border degenerations as an *upper bound*, prove whether $\underline{\operatorname{pr}}_{\mathbb{C}}(\langle m \rangle_4) = m$ holds — otherwise a border `pr <= 5` on $C_5^2$ could simply be a border artifact, not a valid $\alpha(G)$ bound! *(Exact `pr = 5` on $C_5^2$ and `pr = 11` on $C_7^2$ ARE 100% sound!)*
3. **Repair 2 — Exact `S41-6` parameter arithmetic (`m_{01} = 2` is tighter than T1 wrote!):** From `Stage 41 Lemma S41-6`, $\operatorname{minrk} \le \mu + \dim\operatorname{Ref}_{\mathrm{gen}}(\tilde{B}) + m_2 + m_3$ (where $\mu = k - m_{01}$). For $\operatorname{Ref}_{\mathrm{gen}} \cong \Lambda^2(\mathbb{C}^{m_{01}+1})$ ($\dim = \binom{m_{01}+1}{2}$):
   $$\operatorname{minrk} \;\le\; (k - m_{01}) + \binom{m_{01}+1}{2} + (m_2 + m_3) \;=\; k + \binom{m_{01}}{2} + (m_2 + m_3).$$
   - On **$C_5^{\boxtimes 2}$** (`minrk = 6, k = 5`): $m_{01} = 2$ gives $5 + 1 = 6$ (tight even with $m_2 = m_3 = 0$!).
   - On **$C_7^{\boxtimes 2}$** (`minrk >= 13`, since $\mathcal{H}_f(C_7)^2 = 12.25$, `k = 11`): $m_{01} = 2$ gives $11 + 1 + (m_2 + m_3) = 12 + (m_2 + m_3)$, so **`m_{01} = 2` requires `m_2 + m_3 >= 1`** (otherwise `S41-6` immediately rules out `k = 11`!). Testing `m_{01} = 3` (`11 + 3 = 14 >= 13`, `dim = 6`) avoids that razor edge.
4. **Repair 3 — `sqrt(11)` exactness & `W32.3` check (`PASS`):** $\sqrt{11} = 3.31662479 < 3.31766721 = \vartheta(C_7)$ is genuinely strict (gap `0.001042`), and $7/\sqrt{11} = 2.11057941 \in (2.10991626, \sqrt{5}]$. Co-homomorphism monotonicity preserves Class #1's `(C1)–(C5)`, so `P_6 = 3` and `H_8 <= C_7` hold automatically (and `G_27 <= 7 < 9`). **One subtlety:** exact `pr` on $C_7^{\boxtimes 2}$ at `k = 11` only gives `3.316625` (leaving `0.0578` to `C23`); still, beating $\vartheta(C_7)$ by `0.001042` would be a landmark breakthrough!

### Critique 2 — `T1-C2-L` (`G_{C5}` Switching Wall Audit & `C_5 ⊠ C_5bar ⊠ Q_H` / `H_8 ⊠ Hbar_8 ⊠ C_7`)

**Verdict: `ALIVE FOR G_{C5} & Q_H — WITH 1 CONCRETE C_5-CALIBRATION BUG TO FIX IN TEST A`.**

1. **Concrete calibration bug in `T1-C2-L`'s `Test A` polytope LP (`refuted` on `C_5` control!):**
   Chair T1 proposes upper-bounding `JSR(M_all(C_5; C_7))` over the LP polytope `M_{u,v} in {0..3}, M_{u,v} + M_{u,v+2} <= 3, M_{u,v} + M_{u+1,v} <= 3` plus edge-pair inequalities of $C_5 \boxtimes \overline{C_5}$ (every $2\times 2$ clique sums to $\le \alpha(B)$), claiming *"verify exact `C_5`-control `JSR <= sqrt(5)` on that LP first."*
   **Check `B = C_5` ($\alpha(C_5) = 2$, $\Theta(C_5) = \sqrt{5} = 2.236068$) with the constant matrix $M_{u,v} \equiv 0.5$:**
   - Every $2\times 2$ clique sums to $4 \times 0.5 = 2 \le \alpha(C_5)$.
   - Every row sum and col sum is $5 \times 0.5 = 2.5 \le 5 = \alpha(C_5^2)$.
   - Yet **$\rho(M) = 2.5 > \sqrt{5} = 2.236068$!!**
   Even after adding the global bound $\sum_{u,v} M_{u,v} \le \alpha(C_5 \boxtimes \overline{C_5} \boxtimes C_5) \le 11$ (which cuts the uniform matrix to `11/25 = 0.44`, $\rho = 2.20 < \sqrt{5}$), an **LP-relaxed** asymmetric matrix pair in the polytope is **not** forced to respect multi-step $B^{\boxtimes L}$ conflicts, so `global_LP_ub` will almost certainly stay far above `3.258841` (just as Move 5's `lp1_ub = 4.0` and `global_LP_ub = 7.0` did!). **Fix:** Test A must separate (i) valid `lyap_ub` over harvested valid `M_all` matrices (which **can** soundly certify a finite-pool wall if `< 3.258841`), and (ii) tight integer-clique polytope LP **after** adding `sum(M) <= alpha(C_5 ⊠ C_5bar ⊠ B)` (`11` for $C_5$, `<= 16` for $C_7$) and passing the exact `B = C_5` `JSR <= sqrt(5)` gate!
2. **Twisted-transpose symmetry `P_2 M^T P_2^{-1}` (`PASS`, verified!):** Because $\sigma(u) = 2u \pmod 5$ swaps $\{\pm 1\} \leftrightarrow \{\pm 2\}$, $(u,v) \mapsto (2v, 2u)$ is indeed an exact automorphism of $C_5 \boxtimes \overline{C_5}$ — free asymmetric switching pairs `(M, P_2 M^T P_2^{-1})` with zero extra search.
3. **Fiber ceiling check on `C_5 ⊠ C_5bar ⊠ C_7` (`k=1`), `C_5 ⊠ C_5bar ⊠ Q_H`, and `H_8 ⊠ Hbar_8 ⊠ C_7`:**
   - **`C_5 ⊠ C_5bar ⊠ C_7`:** Diagonal `{(u,u)}` is an IS of size 5 in $C_5 \boxtimes \overline{C_5}$, giving `sum_u M_{u,u} <= 15` (single-matrix diagonal cap `3.0`). Row/col sums satisfy $\sum_v M_{u,v} \le \alpha(C_5 \boxtimes C_7) = 7$ (note $\sqrt{5}\vartheta(C_7) = 7.4185$). No hidden fiber ceiling below $\Theta(C_7)$ is proved — `L=2 = sqrt(10) = 3.162278` merely recovers $\alpha(C_7^2)^{1/2}$, so testing `L=3 -> 3.20753` and `L=4 -> 3.22371` is the right diagnostic before escalating to `k=2` on `wick`.
   - **`C_5 ⊠ C_5bar ⊠ Q_H`:** **Highest-leverage lower-bound variant** — beating `4.944147 = 3.2588408^3/7` (vs. single-power `4`, `L=2` target `sqrt(21) = 4.582576`) simultaneously advances `Q_H` and `C_7` with zero `(\Sigma_7, \sep)` ceiling. *(Same hidden risk: 2.32-bit `C_5` boundary memory may choke `Q_H`'s `49`-vertex fibers before reaching `4.9441`!)*
   - **`H_8 ⊠ Hbar_8 ⊠ C_7`:** Valid idea (`alpha(H_8 ⊠ Hbar_8) = 9 > 8`!), **caveat:** `H_8` is not self-complementary (`|V|=8`, `P_6 ≡ Hbar_8`), so it lacks the twisted-transpose symmetry of $C_5$, and note `H_8` co-homomorphically maps into $C_7$ (`H_8 <= C_7`) — so `H_8 ⊠ Hbar_8 ⊠ C_7` must be checked directly for valid $C_7^{\boxtimes L}$ lifting (it lifts whenever consecutive slices couple through $H_8 \boxtimes \overline{H_8}$, since $\operatorname{Aut}$-invariant pairs preserve zero conflicts!).

---

## Summary Table for Chairs T3 & T4

| ID | Seam | Core Idea / Broken Wall | Verdict / Status | `< 60 s` Decisive Test |
|---|---|---|---|---|
| **`T2-C2-1`** | `S1` (Upper `<`) | Off-face $s = 1 - \varepsilon$ `R_lin_avg^{(2\ln 2)}` where $\rho_{\mathrm{crit}} = O(\varepsilon)$ & `R_lin/R_phi -> 0.998`; breaks Buckets 09 & 45 | `conjecture` | Diagonal-pair `a = n` adversary at $s = 0.70, 0.80, 0.90, 0.95$ + exact KKT check + `G_27` control |
| **`T2-C2-2`** | `S6 × S1` (Upper `<`) | Track W Marton–Lovász face $\mathcal{P}_n(C_5, P)$ + `R_\varphi` / `R_lin_avg` (`C(C_5,P)<\lambda \implies \Theta(C_7)<\vartheta`); breaks Track W's $\vartheta$-limit & uniform-$C_5$ degeneracy | `conjecture` | `P_6 = (2,1,1,1,1)/6` (`\|T\|=360`) `s = 1.0..1.618` sweep vs. uniform $P = U$ (`0.0000`) |
| **`T1-C2-U`** | `S3` (Upper `<`) | $\Lambda^2$-anchored Class #1 `2+2` `pr` at $d \ge 2$ (`C_5^2 k=5, C_7^2 k=11`); escapes `Gen2 Thm 10` | **Alive (3 repairs):** prove border soundness, use `m_{01}=3` (or `m_2+m_3>=1`), keep `sqrt(11)` exact | Exact $\Lambda^2(\mathbb{C}^3)$ on `C_5^2 (k=5)` + `C_7^2 (k=11)` |
| **`T1-C2-L`** | `S4` (Lower / `=`) | Twisted-transpose `G_{C5}` + `C_5; Q_H` + `H_8; C_7` switching; escapes `NonPerronBarrier` & `R170` | **Alive (1 LP fix):** add `sum(M)<=alpha` (`M=0.5` breaks `C_5` control `2.5>sqrt(5)`!) | `G_{C5}` `L=3,4` + `lyap_ub` + `C_5; Q_H` `L=2` (`> 4.0`) |
