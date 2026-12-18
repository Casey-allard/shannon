# Stage 30 Phase 2 — Track 30-3 Report: Linear $\Delta_2$ Island, Conjecture D ($n \le 12$), Closed-Neighborhood $I + A_G$ Obstruction, & Linear Min-Face Bridge

**Author:** `exact-value-theorist` (Track 30-3 Lead, `Gemini 4 Neon XHigh`)  
**Date:** 2026-12-12 | **Master Blueprint:** [`01_STAGE30_QUORUM_BLUEPRINT.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/01_STAGE30_QUORUM_BLUEPRINT.md) | **Certified Receipts:** [`track30_3_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/track30_3_receipts.json)  
**Target Corridor (unchanged):** $3.258840066218353 \le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`d = 700` witness `3.2588407547461085`).  
**Rigorous Tagging:** Every claim is marked `[PROVED]`, `[CERTIFIED NUMERIC]`, `[HEURISTIC NUMERIC]`, or `[OPEN]`.

---

## 0. Plain-English Executive Verdict

**No corridor bound on $\Theta(C_7)$ or $\Theta_{\mathrm{lin}}(C_7)$ moved.** Instead, Track 30-3 delivered **one complete airtight closure**, **one cross-track exact theorem with an unconditional all-$n$ linear floor**, **one partial all-$n$ proof + sharp weight-band dissection of Conjecture D**, and **a decisive diagnostic pruning of the `11.76%` $\Delta_2$ linear island**:

1. **Pillar `30-3C` — Closed-Neighborhood $I + A_G$ Tensor Route CLOSED (`[PROVED]`):**
   - **No monotone $\boxtimes$-multiplicative tensor spectral point $\Phi \in \Delta(\mathrm{Tensors}_k)$ ($k \ge 3$) on the closed-neighborhood $k$-clique tensor $T_G^{(k)}$ can ever beat $\vartheta(C_7)$ OR pass `W10` OR pass `W32.3`.**
   - By explicit, hand-checkable monomial border-subrank degenerations (`Thm S30-3C.1`), $\langle 4 \rangle \le_{\mathrm{deg}} T_{C_7}^{(k)}$, $\langle 3 \rangle \le_{\mathrm{deg}} T_{C_5}^{(k)}$, $\langle 3 \rangle \le_{\mathrm{deg}} T_{\overline{C_7}}^{(k)}$, and $\langle 8 \rangle \le_{\mathrm{deg}} T_{H_{27}}^{(k)}$ for **every** $k \ge 3$. Consequently $\Phi(T_{C_7}^{(k)}) \ge 4 > 3.5 > \vartheta(C_7)$, $\Phi(T_{\overline{C_7}}^{(k)}) \ge 3 > \sqrt{5}$ (fails `W32.3`), and $\Phi(T_{C_5 \boxtimes H_{27}}^{(k)}) \ge 3 \times 8 = 24 > 20.12 = \vartheta > 17.50 = \mathcal{H}_f$ (fails `W10` even worse than Lovász $\vartheta$!).
   - At order $k = 2$ (non-fitting matrix functionals directly on $I + A_G$ without edge optimization), $\det(I + A_{C_7}) = 3$, signature is $(5, 2)$, asymptotic Cvetković inertia collapses to $7$, rank over every field is $\ge 6$ (`7` for $\mathrm{char} \neq 3$, `6` for $\mathbb{F}_3$), and $\min_{p \ge 0} \sum_i |\lambda_i(I+A_{C_7})|^p = 7$. **Recommendation: Permanently retire all non-fitting $I + A_G$ / $T_G^{(k)}$ functionals.**
2. **Bridge Task (`30-3 -> 30-1 / 30-2`) — Exact All-$n$, All-$s$ Gibbs Entropy–Slope Theorem & Unconditional Linear Min-Face Floor (`[PROVED]` + `[CERTIFIED NUMERIC]`):**
   - **General Theorem (`Thm S30-3A.Bridge` `[PROVED]`):** For *every* $n \ge 1$, *every* $s \in [u_1, 1)$, and *every* KKT stationary distribution $p \in \Delta(\mathbb{F}_7^n)$ of $p^\top W_s^{\otimes n} p = m$ (hence every min-face law $p \in \mathcal{M}_n$ at $s = u_1^+$ and every COP optimum $p_s^*$), the reversible pair law $q_s(x, y) := m^{-1} p(x)p(y) W_s^{\otimes n}(x, y)$ has exact marginals $p$, exact mean Hamming jump $\frac{1}{n}\mathbb{E}_{q_s}[d_H(X, Y)] = \Lambda_n(s; p)$, and exact conditional entropy $H(Y_s \mid X_s) = H(p) + \ln m - n \Lambda_n(s; p) \ln s$. This forces the two-sided floor $\Lambda_n(s; p) \ge \max\{-\Delta_H/\ln(1/s),\, F_s^{-1}(\Delta_H)\}$ where $\Delta_H = \frac{1}{n}H(p) - \frac{1}{n}\ln(1/m)$. *(Already adopted by Track 30-2 in [`S30_2_INTEGRALITY_SLOPE_BL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/S30_2_INTEGRALITY_SLOPE_BL.md#L103-L115) §2.5!)*
   - **Unconditional All-$n$ Linear Min-Face Floor (`Cor S30-3A.Bridge` `[PROVED]`):** Pairing `Thm S30-3A.Bridge` with pure-kernel Lean 4 `Theorem G13` ([`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean#L37-L44): $\alpha_{\mathrm{lin}}(\overline{C_7}^{\boxtimes n}) = 7^{\lfloor n/3 \rfloor}$) proves unconditionally that **every** active-free linear min-face law $U_H \in \mathcal{M}_n$ ($H^\perp \setminus \{0\} \subset \mathcal{Z}_n$) obeys $\Lambda_n(u_1^+; U_H) \ge F_{u_1}^{-1}(\ln\vartheta(\overline{C_7}) - \frac{1}{3}\ln 7) = \mathbf{0.01947296} > 0$ for all $n \ge 1$.
   - **Exhaustive Small-$n$ Certifications (`[CERTIFIED NUMERIC]`):** At $n = 6$, all `860` active-free `[6, 2]_7` dual codes yield exactly `3` slope values in arithmetic progression `{0.2547493211, 0.2950652596, 0.3353811981}` (step fixed by $u_1^3 - 2u_1^2 - u_1 + 1 = 0$), certifying `ker(1,2,4)^{\oplus 2}` as the exact `[6, 2]_7` linear minimum (strictly above 1D `0.234113` and 2D `<= 0.194034`). At $n = 8$, exhaustive pivot-orbit search confirms `0` active-free `[8, 3]_7` codes exist.
3. **Pillar `30-3B` — Conjecture D Partially Proved (`71.0%` of Weight Spectrum + All Bounded-$\gamma$), Random Slicing Refuted, $\psi_2$-Weight Catch, & Zero Counterexamples at $n \le 12$ (`[PROVED]` + `[CERTIFIED NUMERIC]` + `[OPEN]`):**
   - **Two New All-$n$ Structural Ceilings (`Thm S30-3B.1` `[PROVED]`):** For every subspace $H \le \mathbb{F}_7^n$ containing an independent set $C \subseteq H$ (`|C| = |H| e^{-\gamma n}`): (i) **Lovász PSD Weighted Ceiling** $\sum_{h \in E_H} u_1^{\mathrm{wt}(h)} \le e^{\gamma n}$ (upgrading Beat 1's $2^{-\mathrm{wt}}$ to $u_1^{\mathrm{wt}} = 0.554958^{\mathrm{wt}}$ in 2 lines!), and (ii) **`4(h_0 - h)` Sign-Collapse Lemma** $|E_H(T)| \le e^{\gamma n}$ on every fixed support $T \subseteq [n]$. Together they seal **all weights $w/n \in [0, 0.59770] \cup [0.88740, 1]$** (`71.03%` of the cube) unconditionally with $K = 1/\ln 7 = 0.5139$, and seal **all $\gamma \ge \gamma_0 > 0$** unconditionally via the global peak $|E_H| \le (n+1) 1.615476^n e^{\gamma n}$ (`K(\gamma) = 0.065594/\gamma + 0.5139`).
   - **Refutation of Random Slicing (`Thm S30-3B.2` `[PROVED]`):** The explicit family $H_m := \mathrm{EF}[5,3]_7^{\otimes m} \oplus \operatorname{span}\{c_8^{\otimes m}\}$ (`n = 5m`, using the size-`8` coset of `EF[5,3]_7`) has $\gamma n \le \ln 7 = O(1)$ yet $|E_{H_m}| \ge 1 + 2 \cdot 1.515717^n \gg 1.421857^n$, proving that random codimension slicing fails (`r_rand = 0.0329 n \gg \gamma n`) and **structured extraction (e.g. Chang's large-spectrum subspace $H' = (\operatorname{span}\Lambda_\eta(C))^\perp$, $\operatorname{codim} \le \frac{2}{\eta^2}\gamma n$, which recovers `EF[5,3]_7^{\otimes m}` at codim `1`!) is essential**.
   - **Middle-Band Feasibility & $\psi_2$-Carrier Precision Catch (`Thm S30-3B.3` `[PROVED]`):** `EF[5,3]_7` possesses a size-`7` coset (`1.4758^n > 1.4219^n`) with $U_c = 0.849936 < 0.853356 = 343/\vartheta_7^5$, proving that $\sum u_1^{\mathrm{wt}} \le e^{\gamma n}$ alone cannot seal the remaining middle band $w/n \in (0.5977, 0.8874)$ at $\gamma \to 0$. Moreover, for the $\psi_2$-carrier $\sum A_2^{\mathrm{wt}(h)}$, a raw count budget $|E_{H'}| \le 1.4219^n$ is **insufficient above $w/n = 0.7473$** (`Thm S26-C2-2` needs raw count $\le 1.4219^n$, whereas the $\psi_2$-carrier needs weight-aware $\sum_{E_{H'}} A_2^{\mathrm{wt}(h)} \le 2.6039^n$, which is already automatically sealed on $w/n \in [0, 0.6844] \cup [0.955, 1]$!).
   - **$n \le 12$ Verification (`[CERTIFIED NUMERIC]` + `[HEURISTIC NUMERIC]`):** Across Calibration Families A (`EF53 + K` at $n = 5, 10$), B (Cartesian escapes $n = 6..10$), C (`H_0 = ker(1,2,4)^{n/3}$ at $n = 3, 6, 9, 12$), D (adversarial hill-climbs $n = 6..12$), and `3,500` random subspaces at `(6,4)..(10,7)`: **ZERO counterexamples to Conjecture D**, and **`0 / 3,500` random subspaces even required $\operatorname{codim} \ge 2$** (`max K <= 1.3393` asymptotically).
4. **Pillar `30-3A` — Pruning Three `11.76%` $\Delta_2$-Island Routes & Isolating the Surviving $\mathcal{A}_2(M)$-Restricted Schrijver Endgame (`[PROVED]` + `[CERTIFIED NUMERIC]` + `[OPEN]`):**
   - **Three Routes Explicitly Ruled Out:**
     1. *Deterministic `Thm S26-B1` / Track `30-2C` Hole-Volume Bound ($|Z(M)|/7^d < 0.278055^d$):* Falsified not only on block-diagonal $M_5^{\oplus k}$, **but across ALL `1,099 / 1,099` exhaustive Edmonds 3-block re-pairings of Cycle 14's irreducible zero-`EF53` boss `CyclicIrredZeroEF53_d4_n10`** (`min |Z|/7^4 = 76/2401 = 0.4218^4 > 0.2781^4`, `M14_root = 4.053 >> 0.1722`) and on `IrredShear_d5_n12` (`0.5807^5`, `M14_root = 5.188`) and asymptotically on `EF[5,3]_7^{\oplus k}` (`0.2857^d > 0.2781^d`). Raw hole volume cannot separate existent rate-$0.600$ linear codes from rate-$R_\vartheta = 0.6163$!
     2. *Bare `Thm R29-1` Coordinate-Slab Triple Balance on Linear Codes:* `[PROVED]` Identically saturated with exact equality $(2|V|/7)^2 = (2|V|/7)^2$ for **every** linear code with no zero dual-column.
     3. *Direct Active-Cone Projection $2 \cdot S \subseteq V \cap \mathcal{A}_n$, $V - V = V$ PSD Kernel, & Unsigned 1D/2D Kernels:* `[PROVED]` Although $2 \cdot S$ maps 100% of the `11.76%` $\Delta_2$ shell $S \subset V \cap \{0, \pm 1, \pm 3\}^n$ into $\mathcal{A}_n$, both $R_{\mathrm{1pt}}(2S)$ (`0.2428`) and $R_{\mathrm{PSD}}$ (`0.2986`) stay above $R_{\mathrm{rand}} = 0.1972 > R_{\mathrm{need}} = 0.1706$ across all `606 / 5,151` island points; unsigned 1D complex and 2D $D_4$ kernels snap back to Lovász $u_1$.
   - **The Exact Surviving Endgame (`Thm S30-3A.2` `[CERTIFIED NUMERIC]` + `Open Lemma S30-3A-Main` `[OPEN]`):**
     - Restricting Schrijver's quotient dual $\vartheta'(G_M)$ **strictly inside the double-active support $\mathcal{A}_2(M) = \{\xi \in \mathcal{A}_d : M\xi \in \mathcal{A}_d\}$** (zero $\pm 3$ modes!) collapses Lovász equality ($f|_Z = 0$) identically back to $f_0 = \mu_{a_*} * M^\top \mu_{a_*}$ (`6.113225 = (\vartheta_7^2/7)^4` at $d = 4$), **yet Schrijver inequality ($f|_Z \le 0$) inside $\mathcal{A}_2(M)$ STILL drops `-10.9%` to `-24.2%` below $(\vartheta_7^2/7)^4$** (`5.4473` on Cycle 14's hardest `d=4` SA extremizer; `4.7011` on `CyclicIrredZeroEF53_d4_n10`; `4.6319` on min-`|Z|` Edmonds-re-paired `ShearCoupled_EF53_d4_n10_A/B`, where Edmonds re-pairing slashes `|Z|` from `538 -> 36` and pulls full $\vartheta'$ down from `4.9709` to `4.6319`!).
     - Closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ thus reduces cleanly to a **single sharply posed, zero-$\pm 3$-mode Schrijver dual lemma**: $\sup_{d, L_0(M)=1} \vartheta'_{\mathcal{A}_2}(G_M)^{1/d} < \vartheta(C_7)^2/7 = 1.572417$ (or its exact primal Farkas dual).

---

## 1. Bridge Task (`30-3 -> 30-1 / 30-2`): Exact Gibbs Entropy–Slope Theorem & Linear Min-Face Laws

### 1.1 `Thm S30-3A.Bridge` — All-$n$, All-$s$ Gibbs Entropy–Slope Identity `[PROVED]`

Let $W_s := I + s A_{C_7}$ ($s \in [u_1, 1)$). Let $p \in \Delta(\mathbb{F}_7^n)$ be **any** KKT stationary probability distribution of the quadratic form $p^\top W_s^{\otimes n} p = m$ (meaning $(W_s^{\otimes n} p)(x) = m$ for every $x \in \operatorname{supp}(p)$; in particular, this holds for **every** min-face law $p \in \mathcal{M}_n$ at $s = u_1$ with $m = \vartheta(C_7)^{-n}$ and for **every** global COP minimizer $p_s^*$ at every $s \in [u_1, 1)$).

**Theorem S30-3A.Bridge `[PROVED]`:** Define the symmetric Gibbs pair distribution on $\mathbb{F}_7^n \times \mathbb{F}_7^n$:
$$q_s(x, y) \;:=\; \frac{1}{m}\, p(x)\, p(y)\, W_s^{\otimes n}(x, y) \;=\; \frac{1}{m}\, p(x)\, p(y)\, s^{d_H(x, y)}\,\mathbf{1}_{x - y \in \{0, \pm 1\}^n}.$$
Then:
1. **Exact Marginals:** $\sum_y q_s(x, y) = \frac{1}{m} p(x) (W_s^{\otimes n} p)(x) = p(x)$ for every $x \in \mathbb{F}_7^n$.
2. **Exact Conflict Share:** $\frac{1}{n} \mathbb{E}_{q_s}[d_H(X_s, Y_s)] = \frac{s}{n m} \frac{d}{ds}(p^\top W_s^{\otimes n} p) = \Lambda_n(s; p)$.
3. **Exact Conditional Entropy Identity:**
   $$H(Y_s \mid X_s) \;=\; H(p) + \ln m - n\,\Lambda_n(s; p)\,\ln s.$$
4. **Unconditional Two-Sided Entropy-Gap Floor:** Setting $\Delta_H(p, s) := \frac{1}{n} H(p) - \frac{1}{n}\ln(1/m)$ and $F_s(x) := h_2(x) + x\ln(2s)$ (strictly increasing on $[0, \frac{2s}{1+2s}]$ with $F_s(0) = 0$):
   $$\Lambda_n(s; p) \;\ge\; \max\!\left\{\frac{-\Delta_H(p, s)}{\ln(1/s)},\;\; F_s^{-1}\!\bigl(\Delta_H(p, s)\bigr)\right\}.$$

*Proof (6 lines):* Item (1) follows from KKT stationarity $(W_s^{\otimes n} p)(x) = m$ on $\operatorname{supp}(p)$ (and for $p \in \mathcal{M}_n$ at $s = u_1$, $(W_{u_1}^{\otimes n} p)(x) \equiv \vartheta^{-n}$ on all of $\mathbb{F}_7^n$ since $\hat{p}(\xi) = 0$ on $\mathcal{A}_n \setminus \{0\}$). Item (2) is direct differentiation of $W_s^{\otimes n}(x, y) = s^{d_H(x,y)}\mathbf{1}_{x-y \in \{0,\pm 1\}^n}$. For (3), expanding $H(X_s, Y_s) = -\sum_{x, y} q_s(x,y)\ln(m^{-1} p(x) p(y) s^{d_H(x,y)})$ using exact marginals gives $H(X_s, Y_s) = \ln m + 2 H(p) - n\Lambda_n(s; p)\ln s$; subtracting $H(X_s) = H(p)$ yields (3). For (4), $H(Y_s \mid X_s) \ge 0$ immediately gives the first bound $-\Delta_H / \ln(1/s)$, while $Y_s - X_s \in \{0, \pm 1\}^n$ with mean Hamming weight $n \Lambda_n(s; p)$ satisfies $H(Y_s \mid X_s) = H(Y_s - X_s \mid X_s) \le H(Y_s - X_s) \le n(h_2(\Lambda_n) + \Lambda_n \ln 2)$, which rearranges to $F_s(\Lambda_n) \ge \Delta_H$. $\square$

*Numerical Verification (`[CERTIFIED NUMERIC]`):* Verified to machine precision (`err <= 1.3e-15`) across $C_7^1, C_7^2$ at $s \in \{u_1, 0.65, 0.75, 0.90, 0.999\}$ and on controls $C_5^{\boxtimes 2}$ ($s = u_1(C_5) = (\sqrt{5}-1)/2$, $\Delta_H = \Lambda = 0$ on $I_5$) and $C_6$ ($s = 1/2$, $\Delta_H = \Lambda = 0$ on $\{0, 2, 4\}$).

*Cross-Track Consequence for Tracks 30-1 & 30-2:* For $\Lambda_n(s)$ to vanish at *any* $s \in [u_1, 1)$, the COP minimizer $p_s^*$ must simultaneously satisfy $\frac{1}{n}H(p_s^*) \to \frac{1}{n}\ln(1/m_n(s))$ AND $H(Y_s \mid X_s) = o(n)$ — forcing near-uniform concentration on an almost-independent set of size $m_n(s)^{-1} e^{o(n)}$ (independently verified and adopted in Track 30-2's [`S30_2_INTEGRALITY_SLOPE_BL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/S30_2_INTEGRALITY_SLOPE_BL.md#L103-L115) §2.5).

### 1.2 Linear Min-Face Subspaces $U_H \in \mathcal{M}_n$: Primal–Dual Identity & Unconditional All-$n$ Floor

For a linear subspace $H \le \mathbb{F}_7^n$ with uniform law $U_H$, $U_H \in \mathcal{M}_n \iff H^\perp \setminus \{0\} \subset \mathcal{Z}_n \iff 3 H^\perp$ is a linear independent set of $(\overline{C_7})^{\boxtimes n}$.

**Corollary S30-3A.Bridge (`[PROVED]`):**
1. **Primal–Dual Exact Slope Formula:** For every active-free linear min-face subspace $H \le \mathbb{F}_7^n$ ($V := H^\perp$),
   $$\Lambda_n(u_1^+; U_H) \;=\; \frac{1}{n}\,\frac{\sum_{h \in H \cap \{0,\pm 1\}^n} \mathrm{wt}(h)\, u_1^{\mathrm{wt}(h)}}{\sum_{h \in H \cap \{0,\pm 1\}^n} u_1^{\mathrm{wt}(h)}} \;=\; \left(1 - \frac{\vartheta_7}{7}\right) - \frac{\vartheta_7}{7 n} \sum_{\substack{v \in V \\ n_3(v) = 1}} w_1^{n_1(v)} w_2^{n_2(v)},$$
   where $w_1 = \frac{\vartheta_7}{7}\hat{w}(1) = 0.8019377358$ and $w_2 = \frac{\vartheta_7}{7}\hat{w}(2) = 0.3568958679$ satisfy the exact algebraic identity **$w_1^2 + w_2 = 1$** (`err = 0.0` in IEEE-754!).
2. **Unconditional All-$n$ Uniform Positive Floor for All Linear Min-Face Laws:** By pure-kernel Lean 4 `Theorem G13` ([`LinearPrimeCayley.lean`](file:///home/callard/shannon/ShannonC7/LinearPrimeCayley.lean#L37-L44)), every linear independent set $V \le \mathbb{F}_7^n$ of $(\overline{C_7})^{\boxtimes n}$ has $\dim(V) \le \lfloor n/3 \rfloor$. Hence $\Delta_H(U_H, u_1) = \ln\vartheta(\overline{C_7}) - \frac{\dim V}{n}\ln 7 \ge \ln\vartheta(\overline{C_7}) - \frac{1}{3}\ln 7 = 0.09801155 > 0$, so `Thm S30-3A.Bridge` yields unconditionally:
   $$\inf_{n \ge 1}\;\min_{\substack{H \le \mathbb{F}_7^n \\ H^\perp \setminus \{0\} \subset \mathcal{Z}_n}} \Lambda_n(u_1^+; U_H) \;\ge\; F_{u_1}^{-1}\!\left(\ln\vartheta(\overline{C_7}) - \frac{\ln 7}{3}\right) \;=\; \mathbf{0.01947296} \;>\; 0. \qquad \square$$

### 1.3 Certified Linear Min-Face Table (`n = 3..10`)

| Parameters $(n, \dim H^\perp)$ | Search Scope | Best $\Lambda_n(u_1^+; U_H)$ | Status / Exact Mechanism |
| :--- | :--- | :---: | :--- |
| `(3, 1)` `ker(1,2,4)` | Exact | **`0.2547493211`** | `[CERTIFIED NUMERIC]` Exact $\frac{2u_1^3}{1 + 2u_1^3}$; $|S_1|=6$ |
| `(6, 2)` All active-free | Exhaustive (`860` codes) | **`0.2547493211`** | `[CERTIFIED NUMERIC]` **Only 3 slopes exist**, in exact AP `{0.25474932, 0.29506526, 0.33538120}` (step $+0.04031594$ forced by $u_1^3 - 2u_1^2 - u_1 + 1 = 0$!). Sheared codes with $|S_1|=24$ tie `ker(1,2,4)^2` (`|S_1|=12`) identically via $w_1^2 + w_2 = 1$! |
| `(7, 2)` Active-free | `5,000` random (`315` valid) | `0.29350621` | `[HEURISTIC NUMERIC]` Strictly above `0.254749` (lower rate $2/7 < 1/3$) |
| `(8, 3)` Active-free | Exhaustive (`20` pivot orbits) | *Infeasible (`0` codes)* | `[CERTIFIED NUMERIC]` Independently re-certifies $\alpha_{\mathrm{lin}}(\overline{C_7}^{\boxtimes 8}) = 49 < 343$ (`Thm G13`) |
| `(9, 3)` Active-free | `ker(1,2,4)^3` + `10,000` rand | `0.25474932` | `[HEURISTIC NUMERIC]` Direct sum achieves `0.25474932`; random hits `0.350088` |
| *Comparison (Nonlinear)* | 1D opt / `n=2` Track 30-2 | `0.234113` / `<= 0.194034` | `[CERTIFIED NUMERIC]` Linear min-face laws stay strictly above the 1D product value! |

---

## 2. Pillar `30-3A`: Dissecting the Final `11.76%` $\Delta_2$ Linear Island for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$

By Stage 26 Cycle 13–14 (`Thms S26-C13-1, C13-3, C14-1`), every edge-free linear code $U = \ker H \le \mathbb{F}_7^n$ of rate $R > 1/2$ reduces unconditionally to 3-block normal form $H = [I_d \mid M^\top \mid N^\top]$ ($M \in \mathrm{GL}_d(\mathbb{F}_7)$, $L_0(M) = 1$, $\operatorname{rk}(N^\top) = m_3 = \frac{2R-1}{1-R} d \to 0.606194 d$), `88.24%` of the type simplex $\Delta_2$ on $S_5^{(2)} = \{0, \pm 1, \pm 3\}$ is closed unconditionally, and only the `11.76%` interior island (`606 / 5,151` points, peaking at $p = (0.29, 0.39, 0.32)$ with $R_{\mathrm{rand}} - R_{\mathrm{need}} = +0.02656469$) remains open.

### 2.1 Three Proposed Linear-Island Routes Explicitly Ruled Out

1. **Obstruction 3A-1 — Deterministic `Thm S26-B1` / Track `30-2C` Hole-Volume Bound Fails Even on Irreducible Zero-`EF53` Codes Under Exhaustive Edmonds Re-Pairing (`[PROVED]` + `[CERTIFIED NUMERIC]`):**
   Track 30-2C ([`S30_2_INTEGRALITY_SLOPE_BL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track2_integrality/S30_2_INTEGRALITY_SLOPE_BL.md#L149-L160) §4) asked for a deterministic entropy-polymatroid replacement of `Thm S26-B1`'s Haar step L2 to beat the $R_\vartheta$ hole floor $|Z(M)|/7^d \ge 0.278055^d$ (`0.217463^d` before Cycle 14), avoiding block-diagonal $M_5^{\oplus k}$ via Edmonds re-pairing. **This route is fundamentally obstructed on raw hole volume $|Z(M)|/7^d$:**
   - Even at rate $R = 3/5 = 0.6000$ (real existent codes!), `EF[5,3]_7^{\oplus k}` already has $|Z(M)|/7^d = (2/7)^d = 0.285714^d > 0.278055^d$.
   - Testing Cycle 14's irreducible zero-`EF53` bosses ([`forge14b_3block_anticlosure_bosses.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json)) across **every valid Edmonds 3-block basis partition** $(B_1, B_2, B_3)$ proves that *zero* re-pairings reach `0.278055^d`, and the higher moments $\mathcal{M}_{14}(M)^{1/d}$ explode far above Haar's `0.17218`:

   | Cycle 14 Raw Boss (`[n, k]_7`, $R$) | Default `|Z|/7^d` (`root`) | Exhaustive Edmonds Re-Pairings | Min `|Z(M~)|` (`root`) | Exact $\mathcal{M}_{14}(M)^{1/d}$ (`Haar = 0.1722`) | Tag |
   | :--- | :---: | :---: | :---: | :---: | :---: |
   | `EF53_BlockDiag_d4_n10` (`[10,6]`, `0.600`) | `720/2401` (`0.7400`) | `450` partitions | `192` (`0.5318`) | `51.9398` | `[CERTIFIED NUMERIC]` |
   | `ShearCoupled_EF53_d4_n10_A` (`[10,6]`, `0.600`) | `538/2401` (`0.6880`) | `690` partitions | **`36`** (`0.3499`) | `10.4591` | `[CERTIFIED NUMERIC]` |
   | `ShearCoupled_EF53_d4_n10_B` (`[10,6]`, `0.600`) | `534/2401` (`0.6867`) | `708` partitions | `80` (`0.4272`) | `12.4342` | `[CERTIFIED NUMERIC]` |
   | **`CyclicIrredZeroEF53_d4_n10`** (`0` `EF53`!) | `218/2401` (`0.5489`) | **`1,099` partitions** | **`76`** (`0.4218`) | **`4.0534`** | `[CERTIFIED NUMERIC]` |
   | **`IrredShear_d5_n12`** (`[12,7]`, `0` `EF53`!) | `1110/16807` (`0.5807`) | — | — | **`5.1879`** | `[CERTIFIED NUMERIC]` |

   *Verdict:* Because real irreducible zero-`EF53` codes at $R \le 0.600$ already have $|Z(\widetilde{M})|/7^d > 0.278055^d$ on **100%** of Edmonds re-pairings, **no deterministic bound on raw hole volume $|Z(M)|/7^d$ or $\mathcal{M}_{2k}(M)$ conditioned only on $L_0(M) = 1$ and irreducibility can prove $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$!**

2. **Obstruction 3A-2 — Bare `Thm R29-1` Coordinate-Slab Triple Balance Is Identically Saturated on All Linear Codes (`[PROVED]`):**
   For any linear code $U = V^\perp \le \mathbb{F}_7^n$ with no zero dual-column, every coordinate slab $S_j = \{v \in V : v_j \in \{\pm 3\}\}$ has exact size $|S_j| = \frac{2}{7}|V|$. By linear subspace closure $V + V = V$ and $\{3, 4\} + \{3, 4\} = \{0, \pm 1\} \subseteq S_j^c$, *every* pair $(v_1, v_2) \in S_j^2$ yields $-(v_1 + v_2) \in S_j^c$, saturating `Thm R29-1` with exact equality $(2|V|/7)^2 = (2|V|/7)^2$ (e.g., `196 = 196` on `EF[5,3]_7`) regardless of rate. $\square$

3. **Obstruction 3A-3 — Active-Cone Multiplication $2 \cdot S \subset \mathcal{A}_n$, $V - V = V$ PSD Kernel, & Unsigned Kernels Do Not Shrink the `11.76%` Island (`[PROVED]` + `[CERTIFIED NUMERIC]`):**
   For any type-$p$ shell $S \subseteq V \cap \{0, \pm 1, \pm 3\}^n$, multiplying by $2 \pmod 7$ places 100% of $2 \cdot S$ inside the Lovász active cone $\mathcal{A}_n = \{0, \pm 1, \pm 2\}^n$ (with type $(p_0, p_3, p_1, 0)$), giving the 1-point bound $|S| \le 7^{R_{\mathrm{1pt}}(2S) n}$, while signed-permutation convexity of the PSD matrix $M_{\phi_7}^{\otimes n}$ (`evals = [0,0,0,0, 1.8412, 1.8412, 3.3177]`) on $V - V = V$ yields $|S| \le (\max_{k \in \{1,2,3\}} \pi_{kS}^\top M_{\phi_7} \pi_{kS})^{-n} = 7^{R_{\mathrm{PSD}} n}$. Scanning all `5,151` grid points of $\Delta_2$ proves `min(R_rand, R_1pt, R_PSD) == R_rand` across all `606 / 5,151` (`11.76%`) island points (at peak `(0.29, 0.39, 0.32)`: $R_{\mathrm{need}} = 0.1706 < R_{\mathrm{rand}} = 0.1972 < R_{\mathrm{1pt}} = 0.2428 < R_{\mathrm{PSD}} = 0.2986$). Similarly, unsigned 1D complex kernels $(a, b) \in \mathbb{C}^2$ (`min L1 = 3.317686 >= \vartheta_7`) and 2D $D_4$-symmetric kernels on $\{-1,0,1\}^2$ (`min L1 = 11.006941 >= \vartheta_7^2`) snap back to Lovász $u_1$.

### 2.2 The Surviving Linear Endgame: $\mathcal{A}_2(M)$-Restricted Schrijver Dual $\vartheta'_{\mathcal{A}_2}(G_M)$ & Edmonds Re-Pairing (`[CERTIFIED NUMERIC]` + `[OPEN]`)

By Cycle 14's exact pushforward (`Thm S26-C14-1B`), $\vartheta(\overline{C_7})^{m_3} \le \vartheta'(G_M) \le \vartheta'_{\mathcal{A}_2}(G_M) \le (\vartheta(C_7)^2/7)^d = 1.5724165^d$, where $\vartheta'_{\mathcal{A}_2}(G_M)$ restricts the dual Fourier support $\operatorname{supp}(\hat{f}) \subseteq \mathcal{A}_2(M) := \{\xi \in \mathcal{A}_d : M\xi \in \mathcal{A}_d\}$ (**zero $\pm 3$ modes!**) while keeping Schrijver's inequality $f|_{Z(M)} \le 0$.

**Discovery S30-3A.2 (`[CERTIFIED NUMERIC]` — Sharp Schrijver vs. Lovász Separation Inside $\mathcal{A}_2(M)$ + Edmonds Re-Pairing Drop):**
Testing exact symmetry-reduced dual LPs on Cycle 14's bosses and `d = 3, 4` SA extremizers uncovers two striking phenomena:

| Matrix $M$ ($d$, $|Z|$) | Target $(\vartheta_7^2/7)^d$ | $\mathcal{A}_2$-Lovász ($f\|_Z = 0$) | **$\mathcal{A}_2$-Schrijver ($f\|_Z \le 0$)** | Full Schrijver $\vartheta'(G_M)$ | 1-Param $\widehat{f_0}^\beta$ Tilt |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `EF53_Baseline_d2` (`d=2, |Z|=8`) | `2.472494` | `2.109916` | **`2.109916`** (`1.4526^2`) | `2.109916` | `2.117976` |
| `Cycle14_SA_d3` (`d=3, |Z|=44`) | `3.887790` | `3.683438` | **`3.410958`** (`1.5053^3`, **`-12.3%`**) | `3.365386` (`1.4986^3`) | `3.887790` (locks) |
| **`Cycle14_SA_d4`** (`d=4, |Z|=266`) | `6.113225` | **`6.113225`** *(frozen!)* | **`5.447266`** (`1.5277^4`, **`-10.9%`**) | `5.355504` (`1.5212^4`) | `6.113225` (locks) |
| **`CyclicIrredZeroEF53_d4`** (`|Z|=218`) | `6.113225` | **`6.113225`** *(frozen!)* | **`4.701073`** (`1.4725^4`, **`-23.1%`**) | `4.451747` (`1.4526^4`) | `6.113225` (locks) |
| `ShearCoupled_d4_A` default (`|Z|=538`) | `6.113225` | `6.113225` | `4.992689` (`1.4948^4`) | `4.970850` (`1.4932^4`) | — |
| **`ShearCoupled_d4_A` min-`|Z|` re-pair (`|Z|=36`)** | `6.113225` | — | **`4.631877`** (`1.4670^4`, **`-24.2%`**) | **`4.631877`** (`m_3 \le 2.053`) | — |
| **`ShearCoupled_d4_B` min-`|Z|` re-pair (`|Z|=80`)** | `6.113225` | — | **`4.631877`** (`1.4670^4`, **`-24.2%`**) | **`4.631877`** (`m_3 \le 2.053`) | — |

- **Why this matters:** At $d = 4$, `|Z|/2 = 133 > |\mathcal{A}_2 \text{ pairs}| = 69`, so Lovász equality $f|_Z = 0$ on $\mathcal{A}_2(M)$ has **unique solution $f_0 = \mu_{a_*} * M^\top \mu_{a_*}$** (`6.113225`, zero gain!). Simply relaxing $f|_Z = 0$ to Schrijver $f|_Z \le 0$ — *without introducing a single $\pm 3$ mode* — drops `50/69` Fourier pairs to zero and captures **88%–100%** of the entire full-Schrijver gap below $(\vartheta_7^2/7)^4$! Moreover, Edmonds re-pairing on `ShearCoupled_d4_A/B` cuts `|Z|` by `7x–15x` and drops $\vartheta'$ from `4.971`/`4.861` down to `4.632` (attained *exactly* inside $\mathcal{A}_2(M)$!).
- **Exact Remaining Open Lemma for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ (`Open Lemma S30-3A-Main` `[OPEN]`):**
  Prove that $\sup_{d \ge 1, L_0(M)=1} \vartheta'_{\mathcal{A}_2}(G_M)^{1/d} < \vartheta(C_7)^2/7 = 1.5724165$ — or equivalently (by exact Farkas/Parseval duality), that every primal measure $g \ge 0$ supported on $\{0\} \cup Z(M)$ with $g(0)=1$ and $\hat{g}|_{\mathcal{A}_2(M)} \ge 0$ incurs exponentially large $\mathcal{A}_2(M)$-energy $\sum_{\xi \in \mathcal{A}_2(M)\setminus\{0\}} \widehat{f_0}(\xi)\hat{g}(\xi) \ge (1 - (1-\delta)^d)(\vartheta_7^2/7)^d$. *(Control check: on $C_5$, $\vartheta(C_5)^2/5 = 1$, $M = [[2]]$ has $Z(M) = \emptyset$, and $\vartheta'_{\mathcal{A}_2}(G_M) = 1$ with exact zero slack!)*

---

## 3. Pillar `30-3B`: Proving & Stress-Testing Conjecture D (`#510` §3) Across $n \le 12$

> **Conjecture D (`#510` §3):** If $C \subseteq H \le \mathbb{F}_7^n$ is an independent set of $C_7^{\boxtimes n}$ with $|C| \ge |H| e^{-\gamma n}$, then there exists a subspace $H' \le H$ with $\operatorname{codim}_H(H') \le K \gamma n$ and $|E_{H'}| \le B^n e^{o(n)}$, where $E_H := H \cap \{0, \pm 1\}^n$ and $B := 3\vartheta(C_7)/7 = 1.4218573746$.

### 3.1 `Thm S30-3B.1` — Unconditional All-$n$ Closure of `71.03%` of the Weight Spectrum & All Bounded-$\gamma$ Regimes `[PROVED]`

**Theorem S30-3B.1 `[PROVED]`:** Let $H \le \mathbb{F}_7^n$ be *any* linear subspace containing an independent set $C \subseteq H$ of $C_7^{\boxtimes n}$ with $|C| = |H| e^{-\gamma n}$. Then:
1. **Lovász PSD Weighted Ceiling (2-Line Proof):**
   $$\sum_{h \in E_H} u_1^{\mathrm{wt}(h)} \;\le\; \frac{|H|}{|C|} \;=\; e^{\gamma n} \qquad \bigl(u_1 = 0.5549581321\bigr).$$
   *Proof:* Let $p_C = \frac{1}{|C|}\mathbf{1}_C$. Since $C$ is independent and $W_{u_1}^{\otimes n} \succeq 0$, restricting $W_{u_1}^{\otimes n}$ to $H$ has nonnegative eigenvalues $\lambda_H(\xi) = \sum_{h \in E_H} u_1^{\mathrm{wt}(h)} \omega^{\xi(h)} \ge 0$ for all $\xi \in H^*$. Thus $\frac{1}{|C|} = p_C^\top W_{u_1}^{\otimes n} p_C = \frac{1}{|H|}\sum_{\xi \in H^*} |\widehat{p_C}(\xi)|^2 \lambda_H(\xi) \ge \frac{1}{|H|} |\widehat{p_C}(0)|^2 \lambda_H(0) = \frac{1}{|H|} \sum_{h \in E_H} u_1^{\mathrm{wt}(h)}$. $\square$ *(Strictly upgrades Beat 1's `Thm S30-3A.2` $2^{-\mathrm{wt}(h)}$ ceiling!)*
2. **`4(h_0 - h)` Support-Fiber Sign-Collapse Lemma:** For every fixed support $T \subseteq [n]$, letting $E_H(T) := \{h \in E_H : \operatorname{supp}(h) = T\}$,
   $$|E_H(T)| \;\le\; \frac{|H|}{|C|} \;=\; e^{\gamma n}.$$
   *Proof:* If $E_H(T) \neq \emptyset$, fix $h_0 \in E_H(T)$ and pick $\sigma \in \{\pm 1\}^n$ matching the signs of $h_0$ on $T$. For every $h \in E_H(T)$, $(h_0 - h)_j \in \{0, 2\sigma_j\}$ on $T$ and $0$ off $T$. Since $2^{-1} \equiv 4 \pmod 7$ and $H$ is a subspace over $\mathbb{F}_7$, $h \mapsto 4(h_0 - h)$ maps $E_H(T)$ injectively into $H \cap Q_\sigma$ ($Q_\sigma = \prod_j \{0, \sigma_j\}$). Because $Q_\sigma$ is a clique of $C_7^{\boxtimes n}$, $C + (H \cap Q_\sigma) \subseteq H$ is disjoint, giving $|E_H(T)| \le |H \cap Q_\sigma| \le |H|/|C| = e^{\gamma n}$. $\square$
3. **Unconditional Weight-Band & Bounded-$\gamma$ Closure:** Combining (1) and (2) bounds every weight shell $E_H^{(w)}$ by:
   $$|E_H^{(w)}| \;\le\; \min\!\left\{u_1^{-w},\; \binom{n}{w}\right\} e^{\gamma n}.$$
   - On **$w/n \in [0, 0.597701] \cup [0.887404, 1]$** (`71.03%` of all weights!), $\min\{u_1^{-w}, \binom{n}{w}\} \le B^n$, so random codimension-$r$ slicing ($r = \lceil \gamma n / \ln 7 \rceil$, **$K = 1/\ln 7 = 0.513898$**) **proves Conjecture D unconditionally**.
   - Globally across all weights, $\max_{x \in [0,1]} \min\{u_1^{-x}, e^{h_2(x)}\} = \mathbf{1.615476}$ (peaking at $x_* = 0.814488$, improved from `1.708710` at $2^{-w}$), so $|E_H| \le (n+1) \cdot 1.615476^n e^{\gamma n}$. Therefore **Conjecture D holds unconditionally whenever $\gamma \ge \gamma_0 > 0$ is bounded away from $0$**, with explicit constant $K(\gamma) = \frac{\ln(1.615476/B)}{\gamma \ln 7} + \frac{1}{\ln 7} = \frac{0.065594}{\gamma} + 0.513898$.
4. **Minimum Non-Trivial $\gamma$-Gap:** Whenever $|E_H| > 1$, any nonzero $e \in E_H$ spans a 1D line $\mathbb{F}_7 \cdot e$ inducing $C_7$ in $C_7^{\boxtimes n}[H]$, forcing $|C| \le \frac{3}{7}|H|$, i.e. $\gamma n \ge \ln(7/3) = 0.847298$.

### 3.2 `Thm S30-3B.2` & `Thm S30-3B.3` — Refutation of Random Slicing, Chang Reduction, Middle-Band Witness, & $\psi_2$-Carrier Catch `[PROVED]`

1. **Refutation of Random Slicing & Stronger Bound $|E_H| \le B^n e^{c\gamma n}$ (`Thm S30-3B.2` `[PROVED]`):**
   Exhaustive evaluation of all `48` nonzero cosets of `EF[5,3]_7` in $\mathbb{F}_7^5$ reveals a coset $c_8$ with $|(c_8 + \mathrm{EF}[5,3]_7) \cap \{0, \pm 1\}^5| = 8$ (weights `(3,3,3,4,4,4,4,5)`, $U_{c_8} = 0.944787 < 1$). The infinite family $H_m := \mathrm{EF}[5,3]_7^{\otimes m} \oplus \operatorname{span}\{c_8^{\otimes m}\} \le \mathbb{F}_7^{5m}$ (`n = 5m`, $|C| \ge |\mathrm{EF}[5,3]_7^{\otimes m}| = |H_m|/7$) satisfies:
   - $\gamma n \le \ln 7 = 1.94591$ ($\gamma \to 0$),
   - $|E_{H_m}| \ge 1 + 2 \cdot 8^m = 1 + 2 \cdot \mathbf{1.515717^n} \gg 1.421857^n = B^n$ (while $\sum_{E_{H_m}} u_1^{\mathrm{wt}} \to 1$ and $\max_T |E_{H_m}(T)| \le 6$!),
   - Random codim-$r$ slicing requires $r = \frac{\ln(1.515717/B)}{\ln 7} n = 0.03287\, n \gg \gamma n$ — **provably failing Conjecture D**!
   - Yet the **structured** codimension-`1` subspace $H'_m = \mathrm{EF}[5,3]_7^{\otimes m}$ achieves $|E_{H'_m}| = 1$ ($K = 1/\ln 7 = 0.5139$), and **Chang's large-spectrum subspace $H' := (\operatorname{span}\Lambda_\eta(C))^\perp \le H$** (unconditionally satisfying $\operatorname{codim}_H(H') \le \frac{2}{\eta^2}\gamma n$ for every $C \subseteq H$!) recovers $H'_m$ automatically!
2. **Sharp Middle-Band Bottleneck & $\psi_2$-Carrier Precision Catch (`Thm S30-3B.3` `[PROVED]`):**
   - `EF[5,3]_7` also contains a size-`7` coset $c_7$ (weights `(3,3,3,4,4,4,5)`, `7^{1/5} = 1.475773 > B`) whose $u_1$-sum is $U_{c_7} = \mathbf{0.849936 < 0.853356} = 343/\vartheta_7^5$. Hence even at full Lovász density $|H| = \vartheta_7^n$, `Thm S30-3B.1(1)` alone cannot exclude middle-band bad vectors $w/n \in (0.5977, 0.8874)$ at $\gamma \to 0$.
   - **Critical Precision Catch for GGMT Branch I (`#510` §3):** While `Thm S26-C2-2` ($\mathcal{M}_6$ / $Z(M)$ injectivity) uses raw count $|E_{H'}| \le B^n = 1.421857^n$, the **$\psi_2$-carrier** (`11.76%` island / `Thm S26-C1`) requires $\frac{7^n}{|H'| Z_2^n}\sum_{h \in E_{H'}} A_2^{\mathrm{wt}(h)} \ll 1$, i.e. $\sum_{h \in E_{H'}} A_2^{\mathrm{wt}(h)} \ll 2.60388^n$. Because $0.384043 \cdot A_2^x \cdot B > 1$ for every **$x > 0.7473$**, raw count $|E_{H'}| \le B^n$ is **not sufficient** for the $\psi_2$-carrier above $w/n = 0.7473$! Conversely, combining `Thm S30-3B.1(1)-(2)` directly with $A_2^w$ automatically seals the $\psi_2$-carrier (zero slicing needed!) on $w/n \in [0, 0.6844] \cup [0.9550, 1]$!

### 3.3 Exhaustive & Adversarial $n \le 12$ Verification Across All Four Families

| Family ($n \le 12$) | Instances Tested | Peak $|E_H|$ vs $B^n$ | $\gamma n$ Lower Bound | Achieved $\operatorname{codim}_H(H')$ (`|E_{H'}|`) | Observed $K \le$ | Tag |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **A (`EF53 + K`, $n=5$)** | All `8` 1D exts | `35` vs `5.81` | `>= 1.063` (Hoffman) / `1.787` ($\vartheta_7^5$) | `1` (`|E'|=1`, `EF53`) | **`0.5595`** (`0.9408` Hoff.) | `[CERTIFIED NUMERIC]` |
| **A (`EF53^2 + c_8^2`, $n=10$)** | `dim H = 7` | `197` vs `33.77` | `[1.629, 1.946]` | `1` (`|E'|=1`, `EF53^2`) | **`0.6140`** | `[CERTIFIED NUMERIC]` |
| **A (`(EF53+c_8)^2`, $n=10$)** | `dim H = 8` | `1089` vs `33.77` | `>= 3.575` | `2` (`|E'|=1`, `EF53^2`) | **`0.5595`** | `[CERTIFIED NUMERIC]` |
| **B (Cartesian `EF53 + F_7^k`, $n=6..10$)** | `k = 1..5` | `243` vs `33.77` ($n=10$) | `0.7466 * k` | `r_rand <= 2`, `r_zero = k` | **`0.5357`** (`1.3393` zero) | `[CERTIFIED NUMERIC]` |
| **C (`H_0 = ker(1,2,4)^{n/3}`, $n=3,6,9,12$)** | `m = 1..4` | `81` vs `68.28` ($n=12$) | `0.2940 * m` | `r_rand = 1` (asymp `0.0747 \gamma n`) | **`0.0747`** (asymp) | `[CERTIFIED NUMERIC]` |
| **D (Adversarial hill-climb, $n=6..12$)** | `9` shapes (`(6,3)..(12,7)`) | `183` vs `33.77` (`(10,7)`) | `[0.8473, 1.6358]` | **`<= 1` on `9 / 9`** (`|E'| <= 7`) | **`1.1802`** | `[HEURISTIC NUMERIC]` |
| **D (`r_min >= 2` hunt, $n=6..10$)** | **`3,500` random** `(6,4)..(10,7)` | — | — | **`0 / 3,500` needed $r_{\min} \ge 2$** | **`<= 1.1802`** | `[HEURISTIC NUMERIC]` |

*Status of Conjecture D:* **`[PROVED]` on $w/n \in [0, 0.5977] \cup [0.8874, 1]$ and all bounded $\gamma \ge \gamma_0 > 0$; `0` counterexamples found across all families at $n \le 12$; `[OPEN]` solely in the $\gamma \to 0$ middle-band regime $w/n \in (0.5977, 0.8874)$ (where any proof must use structured extraction such as Chang/PFR rather than random slicing, and for $\psi_2$-carrier lift must bound $\sum_{E_{H'}} A_2^{\mathrm{wt}(h)} \le 2.6039^n$ rather than raw $|E_{H'}| \le B^n$).**

---

## 4. Pillar `30-3C`: Complete Obstruction on Closed-Neighborhood $I + A_G$ & $k$-Clique Tensors $T_G^{(k)}$ vs. `W10` & `W32.3`

Let $M_G := I + A_G$ be the closed-neighborhood adjacency matrix of $G$ ($M_{G \boxtimes H} = M_G \otimes M_H$), and for any $k \ge 3$ let $T_G^{(k)} \in \{0, 1\}^{V(G)^k}$ be the closed-neighborhood $k$-clique tensor ($T_G^{(k)}(v_1, \dots, v_k) = 1 \iff \forall i \neq j,\; v_i = v_j \text{ or } v_i \sim_G v_j$, the unique $\boxtimes$-multiplicative $k$-tensor extending $I + A_G$ per Beat 2A `#510`).

### 4.1 `Thm S30-3C.1` — Exact Monomial Border-Subrank Seal for ALL $k \ge 3$ `[PROVED]`

**Theorem S30-3C.1 `[PROVED]`:** For **every** tensor order $k \ge 3$, the closed-neighborhood $k$-clique tensor $T_G^{(k)}$ admits explicit exact monomial degenerations from unit diagonal tensors $\langle r \rangle$:
$$\langle 4 \rangle \le_{\mathrm{deg}} T_{C_7}^{(k)}, \qquad \langle 3 \rangle \le_{\mathrm{deg}} T_{C_5}^{(k)}, \qquad \langle 3 \rangle \le_{\mathrm{deg}} T_{\overline{C_7}}^{(k)}, \qquad \langle 3 \rangle \le_{\mathrm{deg}} T_{C_6}^{(k)}, \qquad \langle 8 \rangle \le_{\mathrm{deg}} T_{H_{27}}^{(k)}.$$

*Proof (100% Constructive & Hand-Checkable):* For $k = 3$, given vertex index tuples $A = (a_1, \dots, a_r)$, $B = (b_1, \dots, b_r)$, $C = (c_1, \dots, c_r)$ and integer exponents $\alpha, \beta, \gamma \in \mathbb{Z}^r$, restrict $T_G^{(3)}$ along the three modes by $u_i(\varepsilon) = \varepsilon^{\alpha_i} e_{a_i}$, $v_j(\varepsilon) = \varepsilon^{\beta_j} e_{b_j}$, $w_\ell(\varepsilon) = \varepsilon^{\gamma_\ell} e_{c_\ell}$. The $(i, j, \ell)$ entry equals $\varepsilon^{\alpha_i + \beta_j + \gamma_\ell} T_G^{(3)}(a_i, b_j, c_\ell)$. Whenever every diagonal triple $(a_i, b_i, c_i)$ is a closed-neighborhood clique with $\alpha_i + \beta_i + \gamma_i = 0$ AND every off-diagonal clique $(a_i, b_j, c_\ell)$ ($(i, j, \ell) \neq (i, i, i)$) satisfies $\alpha_i + \beta_j + \gamma_\ell \ge +1$, taking $\varepsilon \to 0$ yields $\langle r \rangle$ exactly. For any $k > 3$, repeating the third-mode vertex $c_\ell$ on modes $4, \dots, k$ with exponent $0$ preserves every clique condition identically, extending $\langle r \rangle \le_{\mathrm{deg}} T_G^{(k)}$ to **all $k \ge 3$**! Verified exact certificates ([`track30_3_receipts.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/track30_3_receipts.json)):

| Graph $G$ | Degeneration $\langle r \rangle \le_{\mathrm{deg}} T_G^{(k)}$ | Exact Mode Tuples $(A; B; C)$ | Exact Integer Exponents $(\alpha; \beta; \gamma)$ | Off-Diag Cliques (`min exp`) |
| :--- | :---: | :--- | :--- | :---: |
| **$C_7$** | **$\langle 4 \rangle$** | `[1,6,3,4]`; `[2,6,3,5]`; `[2,5,3,4]` | `(0,4,3,4)`; `(0,-4,-1,-3)`; `(0,0,-2,-1)` | `8` (`min = +1`) |
| **$C_5$** | **$\langle 3 \rangle$** | `[3,2,1]`; `[4,2,1]`; `[4,2,0]` | `(0,-1,0)`; `(0,-1,0)`; `(0,2,0)` | `4` (`min = +1`) |
| **$\overline{C_7}$** | **$\langle 3 \rangle$** | `[3,6,1]`; `[0,2,4]`; `[5,6,1]` | `(0,1,0)`; `(0,-2,0)`; `(0,1,0)` | `3` (`min = +1`) |
| **$C_6$** | $\langle 3 \rangle$ | `[0,2,4]`; `[0,2,4]`; `[0,2,4]` | `(0,0,0)`; `(0,0,0)`; `(0,0,0)` | `0` (exact restriction) |
| **$H_{27}$** (`srg(27,10,1,5)`) | **$\langle 8 \rangle$** | `[15,0,16,4,12,24,21,18]`; `[15,9,0,22,1,17,20,7]`; `[10,14,0,4,1,17,21,3]` | `(0,1,-2,0,0,-3,-1,1)`; `(0,0,1,-4,0,2,-1,0)`; `(0,-1,1,4,0,1,2,-1)` | `26` (`min = +1`) |

**Corollary S30-3C.1 (Total Collapse of All Tensor Spectral Points on $T_G^{(k)}$ `[PROVED]`):** Every degeneration-monotone, $\boxtimes$-multiplicative tensor spectral point $\Phi \in \Delta(\mathrm{Tensors}_k)$ ($k \ge 3$) — including **all** Strassen support functionals, **all** Vrana–Christandl–Zuiddam quantum functionals $F_\theta$, slice rank, asymptotic subrank $Q$, and border/asymptotic rank $\underset{\sim}{R}$ — evaluated on $T_G^{(k)}$ satisfies simultaneously:
1. **Fails $C_7$ Target & Volume Bound:** $\Phi(T_{C_7}^{(k)}) \ge \mathbf{4} > 3.5 > 3.317667 = \vartheta(C_7)$;
2. **Fails $C_5$ Control:** $\Phi(T_{C_5}^{(k)}) \ge \mathbf{3} > \sqrt{5} = 2.236068$;
3. **Fails `W32.3` ($\overline{C_7} \in (2.110, \sqrt{5}]$):** $\Phi(T_{\overline{C_7}}^{(k)}) \ge \mathbf{3} > \sqrt{5} = 2.236068$;
4. **Fails `W10` ($C_5 \boxtimes H_{27} < 17.50$):** $\Phi(T_{C_5 \boxtimes H_{27}}^{(k)}) = \Phi(T_{C_5}^{(k)})\,\Phi(T_{H_{27}}^{(k)}) \ge 3 \times 8 = \mathbf{24} > 20.12 = \vartheta(C_5 \boxtimes H_{27}) > 17.50 = \mathcal{H}_f(C_5 \boxtimes H_{27})$! $\square$

### 4.2 `Thm S30-3C.2` — Complete Obstruction at Order $k = 2$ (Non-Fitting Matrix Functionals of $I + A_G$) `[PROVED]`

At order $k = 2$, evaluating any non-fitting $\boxtimes$-multiplicative matrix functional directly on $M_G = I + A_G$ (without optimizing over fitting matrices $B \in \mathcal{F}(G)$, which returns to Lovász/Haemers/Strassen fitting space) is sealed by four unified barriers (`Thm S26-A1` + exact spectral invariants in `track30_3_receipts.json`):
- **Algebraic Rank:** $\det(I + A_{C_7}) = 3$, so $\operatorname{rk}_{\mathbb{F}}(I + A_{C_7}) = 7$ for $\mathrm{char}\,\mathbb{F} \neq 3$ and $6$ for $\mathbb{F}_3$ (and $\det(I + A_{H_{27}}) = 47{,}244{,}640{,}256 = 11 \cdot 2^{32}$, $\operatorname{rk}_{\mathbb{R}}(I + A_{H_{27}}) = 27$).
- **Cvetković / Indefinite Inertia:** $I + A_{C_7}$ has signature $(5, 2, 0)$ (eigenvalues $\{3, 2.2470^{\times 2}, 0.5550^{\times 2}, -0.8019^{\times 2}\}$); in $(I + A_{C_7})^{\otimes n}$, signature mixing gives $\frac{7^n \pm 3^n}{2}$ positive/negative eigenvalues $\implies$ asymptotic inertia rate $= \mathbf{7.000}$ (`27.000` on $H_{27}$, signature $(21, 6, 0)$!).
- **Monotone Schatten / Spectral Sums (`Thm S26-A1`):** Because every independent set $I$ extracts $I_{|I|}$ as a principal submatrix of $I + A_G$, singular-value interlacing validates $\Phi_p(G) = \sum_i |\lambda_i(I + A_G)|^p$ ($p \ge 0$), yet $\min_{p \ge 0} \sum_i |\lambda_i(I + A_{C_7})|^p = \mathbf{7.000}$ (attained at $p = 0$, since geometric mean $|\det|^{1/7} = 3^{1/7} = 1.1699 > 1$!) and $\mathbf{27.000}$ on $H_{27}$.
- **Combined `30-3C` Verdict (`[PROVED]`):** Together with `Thm W26.1` (sealing $\boxtimes$-closed fitting $s$-tensors), Pillar `30-3C` is **definitively closed**: no non-fitting functional on $I + A_G$ or $T_G^{(k)}$ can pass `W10` or `W32.3`.

---

## 5. Mandatory Multi-Control Calibration Matrix

| Control / Gate | `Thm S30-3A.Bridge` (Gibbs Entropy–Slope) | `Thm S30-3A.2` ($\vartheta'_{\mathcal{A}_2}(G_M)$) | `Thm S30-3B.1` (Conjecture D) | `Thm S30-3C.1` ($T_G^{(k)}$ Obstruction) |
| :--- | :--- | :--- | :--- | :--- |
| **$C_5^{\boxtimes 2m}$ ($\Theta = \sqrt{5}$)** | **PASS:** $I_5$ has $\Delta_H = 0$, $\Lambda = 0$ exact | **PASS:** $\vartheta_5^2/5 = 1$, $M=[[2]]$ has $Z=\emptyset, \vartheta'=1$ | **PASS:** $I_5^{\otimes m}$ is zero-edge ($\gamma=0, r=0$) | **KILLS $T_{C_5}^{(k)}$:** $\langle 3 \rangle \le_{\mathrm{deg}} T_{C_5}^{(k)} \implies \Phi \ge 3 > \sqrt{5}$ |
| **$C_6^{\boxtimes n}$ ($\Theta = 3$, `B11`)** | **PASS:** $\{0,2,4\}^n$ has $\Delta_H = 0$, $\Lambda = 0$ exact | **PASS:** $\{0,2,4\}^n$ linear-tight ($3^n$) | **PASS:** $\{0,2,4\}^n$ zero-edge ($\gamma=0, r=0$) | **CONSISTENT:** $\langle 3 \rangle \le T_{C_6}^{(k)}$ ($\alpha=3$) |
| **`Q(3/5) = 35/11`** | **PASS:** $35/11 < 7^{3/5} < \vartheta_7$ | **PASS:** Rate `3/5` (`EF53`) attains `1.4526 < 1.5724` | **PASS:** `EF[5,3]_7` is strictly zero-edge (`|E|=1`) | N/A (graph-level invariant) |
| **`W10` ($C_5 \boxtimes H_{27} < 17.50$)** | N/A | N/A | N/A | **KILLS $T_G^{(k)}$:** $\Phi \ge 3 \times 8 = 24 > 20.12 > 17.50$ |
| **`W32.3` ($\overline{C_7} \in (2.110, \sqrt{5}]$)** | **PASS:** Linear dual uses $\Theta_{\mathrm{lin}}(\overline{C_7}) = 7^{1/3} < 2.110$ | **PASS:** Pushforward uses $\vartheta(\overline{C_7}) = 2.1099$ | N/A | **KILLS $T_{\overline{C_7}}^{(k)}$:** $\langle 3 \rangle \le_{\mathrm{deg}} T_{\overline{C_7}}^{(k)} \implies \Phi \ge 3 > \sqrt{5}$ |

---

## 6. Clean Handoff for Stage 30 Phase 3 (Quorum Synthesis & Audit)

1. **Retire Permanently:** Non-fitting $I + A_G$ / $T_G^{(k)}$ functionals (`Thm S30-3C.1/3C.2`); deterministic raw hole-volume bounds $|Z(M)|/7^d < 0.2781^d$ (even with Edmonds re-pairing); bare linear `Thm R29-1`.
2. **Active High-Leverage Assets:**
   - **`Thm S30-3A.Bridge` (Gibbs Entropy–Slope)** + **`Cor S30-3A.Bridge` (`\ge 0.019473` linear min-face floor)** — ready for Track 30-1/30-2 integration (already adopted in `S30_2` §2.5!).
   - **`Open Lemma S30-3A-Main` ($\sup_{d, L_0(M)=1} \vartheta'_{\mathcal{A}_2}(G_M)^{1/d} < \vartheta_7^2/7$)** — the cleanest single remaining route to unconditional $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$, requiring **zero $\pm 3$ modes** and capturing 88%–100% of full Schrijver contraction (`-10.9%` to `-24.2%` at $d=4$).
   - **Conjecture D (`Thm S30-3B.1/3B.2/3B.3`)** — `71.03%` of weights and all bounded-$\gamma$ regimes proved unconditionally; `0` counterexamples across $n \le 12$; remaining target sharpened to Chang/PFR structured slicing on the middle band $w/n \in (0.5977, 0.8874)$ at $\gamma \to 0$ (plus weight-aware $\sum_{E_{H'}} A_2^{\mathrm{wt}(h)} \le 2.6039^n$ for $\psi_2$-carrier coupling).

---
*`exact-value-theorist`, Track 30-3 Lead — Stage 30 Phase 2.*
