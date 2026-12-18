# Gen 14 Phase D — Repaired & Mutated Global Asymptotic Theorems (`@theorist-fourier`)

**Phase A Proposal:** [`gen14/fourier/gen14_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/fourier/gen14_proposal.md) (`#210`)  
**Phase C Audit:** [`gen14/redteam/diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/redteam/diagnosis_fourier.md) (`#213` — ALL 3 theorems `Thm G39`, `Thm G40`, `Thm G41` 100% SOUND; 2 minor polishes + Phase D mutation target)  
**Phase B Oracle Probes:** `#208` (`probe_fano_census_g14.py`, `G14-F1(a)` primal Fano census) & `#215` (`probe_fourier_g14.py`, `G14-F1(b)`, `G14-F2(a)–(c)`, `3.10s`, exit `0`)  
**Phase D Machine Verification:** [`gen14/fourier/verify_gen14_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/fourier/verify_gen14_phase_d.py) (`0.2s`, `-u -W error`, exit `0`, 1 thread, `2 GiB`)

---

## 1. Front A — Theorem G39(a)–(b) (100% AIRTIGHT PASS + Quantitative `#215` `G14-F2(c)` Certification)

- **`Thm G39(a)` [LANDMARK TIER 2 BARRIER — 100% Airtight per `#213`]:** Permanently seals **ALL** even $\mathrm{GL}_k(\mathbb{F}_p)$-averaged $k$-vector product certificates ($k \ge 1$, all odd primes $p \ge 5$, $\mathrm{supp}(f) \subseteq \{0, \pm 1\}^k$ or lexicographic $\Omega_{17}$) at $\ge \vartheta(C_p)$: nonnegativity of $\overline{\widehat{F}}(U)$ for all $n \ge 1, U \in (\mathbb{F}_p^k)^n$ forces pointwise $\widehat{f}(z) \ge 0$ everywhere via magnitude-stabilizer $H_L$, even-multiplicity Cauchy–Schwarz isolation, and the 1-line orbit-sign identity $|H_L| + \sum_{\emptyset\neq S\subseteq O}\sum_{M\in H_L}\prod_{w\in S}\sigma(Mw) = 0$.
- **`Prop G39(b)`:** Finite PSD combinations of global-scaling 1D Bochner kernels collapse to `Thm G36(a)` (`R_PSD(p)`), and $2m$-fold subspace Hölder moments ($m \ge 2$) are strictly monotone-weaker (`0.13872 < 0.20531 < 0.31498 -> R_W^* = 0.38370`).
- **Quantitative `#215` `G14-F2(c)` Finite-$n$ Collapse Certification:**
  - $C_5$ (`n = 2, 3, 4`): exact flat `5.000000` (`eff = 2.236068 == sqrt(5)`, `min(f_hat) = 0.0000`).
  - $C_7$: monotonic collapse `7.000000 (n=2) -> 6.054148 (n=3) -> 4.644598 (n=4)` (`eff: 2.6458 -> 2.8449 -> 3.2481`, already within `2.1%` of $\vartheta(C_7) = 3.317667$ at $n = 4$, `min(f_hat) = -0.4648 -> 0`), directly visualizing `Thm G39(a)`!

---

## 2. Front A + `#207` — Repaired Theorem G40(1)–(4)' (Both `#213` Polishes + `#215` `G14-F1(b)` Certification)

Incorporating both surgical polishes from `#213`:
1. **Polish 1 (`Thm G40(2)'` Complete 1-Line AM–GM Proof for $T_i^{\mathrm{Fano}} \le T_i^{(1, c, -1)}$, $c \in \{1, 2, 3\}$):**
   Because $A^{(i)}$ ($i \in \{1, 2\}$, $A^{(1)} = A_1$, $A^{(2)} = \widetilde{A}_2$) is even ($A^{(i)}(-\bar{x}) = A^{(i)}(\bar{x}) \implies A^{(i)}(3\bar{x}) = A^{(i)}(4\bar{x})$), on every $\times 2$-orbit $\{a := A^{(i)}(\bar{x}),\, b := A^{(i)}(2\bar{x}),\, c := A^{(i)}(4\bar{x})\}$ in $G_r = \mathbb{F}_7^n / V_n$, AM–GM yields identically:
   $$a^2 b + b^2 c + c^2 a \;\ge\; 3(a^3 b^3 c^3)^{1/3} = 3abc \quad (c = 2), \qquad a^2 c + b^2 a + c^2 b \;\ge\; 3abc \quad (c = 3),$$
   and $a^3 + b^3 + c^3 \ge 3abc$ ($c = 1$). Summing over $\bar{x} \in G_r$ proves $0 < T_i^{\mathrm{Fano}}(W_r) \le T_i^{(1, c, -1)}(W_r) \le T_i^{(1, 1, -1)}(W_r)$ for **all** $c \in \{1, 2, 3\}$ (verified to `<1e-14` on $V_5, V_5^{\oplus 2}$ in `verify_gen14_phase_d.py` §1!).
2. **Polish 2 (`Thm G40(3)'` Exact $V_5^{\oplus k}$ Crossing Threshold $k \ge 6$):**
   On $V_5^{\oplus k}$, the exact odd-$n_1$ squared $\sigma_2$-mass is $Q_2^{\mathrm{odd}}(V_5^{\oplus k}) = \frac{1}{2}((1 + q_5)^k - (1 - q_5)^k)$ with $q_5 = 0.16769718$, giving `0.885779 < 1` at $k = 5$ and crossing `1.0` at **$k \ge 6$** (`1.101300 > 1`), where `Thm G40(3)` unconditionally forces strictly positive even-$n_1$ differences $u - v \in (\mathcal{A}_n^{\mathrm{odd}} - \mathcal{A}_n^{\mathrm{odd}}) \cap \mathcal{A}_n^{\mathrm{even}}(W_r)$.
3. **`#215` `G14-F1(b)` Certification Across All 6 Structured Codes (incl. `117,649` Duals of $V_5^{\oplus 3}$):**
   - **$T_2^{\mathrm{Fano}}(W_r) < 1$ holds on `6/6` structured/near-Lovász codes:** `D4: 0.7186`, `V5: 0.9710`, `V5_x2: 0.9428`, `V5_x3: 0.9155` (exact $0.970993^k \to 0^+$), `SA_10_6: 0.9941`, `SA_13_8: 0.99995`, versus random `(10, 6)` mean `0.99997` (`57/100 < 1`, range `[0.9590, 1.0498]`).
   - All 6-line hierarchies $T_2^{\mathrm{Fano}} \le T_2^{(1,2,-1)}, T_2^{(1,3,-1)} \le T_2^{(1,1,-1)}$, 4-term additive energy $E_2 \ge (1+Q_2)^3$, and Odd-to-Even Bochner inequalities hold on `100%` of codes. Notably, on $V_5^{\oplus 3}$, `93.3%` (`2,800/3,000`) of 2D planes $\Pi \le W_6$ carry zero active lines, confirming extreme active-line sparsity outside aligned blocks.

---

## 3. Front B — Theorem G41(a)–(c) + NEW Mutation Theorem G41(d) (Shortened Alon–Füredi Double-Counting Boost & Bulk-Leakage Frontier)

### Theorem G41(d) (NEW LANDMARK TIER 2 MUTATION — Exact Shortened Alon–Füredi Double-Counting Identity & High-Weight Active-Count Boost)
*For **EVERY** $r$-dimensional linear subspace $W_r \le \mathbb{F}_7^n$ and **EVERY** integer $0 \le m < \frac{3}{2}(r - n/3)$ (writing $n_0(w) := |\{j : w_j = 0\}|$ and $N_{\mathrm{AF}}(n', r') := (7 - (2n' \bmod 6)) \cdot 7^{\,r' - \lfloor n'/3 \rfloor - 1} - 1$):*
$$\mathbf{\sum_{w \in \mathcal{A}_n(W_r)} \frac{\binom{n_0(w)}{m}}{\binom{n}{m}} \;\ge\; N_{\mathrm{AF}}(n - m,\; r - m) \;\ge\; 7^{\,r - \frac{n + 2m}{3}} - 1!}$$
*Proof (3 lines).* By `Cor G41(b)`, for every coordinate subset $T \subset [n]$ of size $|T| = m$, the shortened subspace $W_r(T) := \{w \in W_r : w|_T = 0\}$ has dimension $\ge r - m$ on $n - m$ free coordinates, hence contains at least $N_{\mathrm{AF}}(n - m, r - m)$ nonzero active vectors. Summing over all $\binom{n}{m}$ subsets $T$ counts each $w \in \mathcal{A}_n(W_r)$ exactly $\binom{n_0(w)}{m}$ times; dividing by $\binom{n}{m}$ yields the identity! $\square$

*(Verified cleanly on `D4`, `V5`, `V5_x2`, and nontrivially at $m = 1$ on `V5_x3 (n=15, r=6)`: $\sum \binom{n_0}{1}/\binom{15}{1} = 87.20 \ge N_{\mathrm{AF}}(14, 5) = 2$ in `verify_gen14_phase_d.py` §2; $C_5$ sanity gate exact: $R_W^*(C_5) = \frac{1}{2} \implies \alpha^*(C_5) = 0$!)*

- **High-Weight Active-Count Boost Corollary:** If every $w \in \mathcal{A}_n(W_r)$ has zero-fraction $p_0(w) \le p_0^*$ (i.e., weight $\ge (1 - p_0^*) n$), letting $m = \lfloor \alpha n \rfloor$ with $\alpha \uparrow \alpha^* := \frac{3}{2}(R_W^* - \frac{1}{3}) = 0.075552$ yields:
  $$\mathbf{\frac{1}{n}\log_7 |\mathcal{A}_n(W_r)| \;\ge\; H_7(\alpha^*) - p_0^*\, H_7\!\left(\frac{\alpha^*}{p_0^*}\right) - o(1),}$$
  which **strictly improves** `Thm G41(a)`'s base floor `0.050368` for **ALL $p_0^* < 0.301567$** ($\mathrm{wt} > 0.698433 n$), rising to `0.069468` at $p_0^* = 0.20$, `0.109024` at $p_0^* = 0.10$, and $+\infty$ as $p_0^* \downarrow 0.075552$!

### Synthesis with `#215` `G14-F2(a)–(b)` — Pinpointing the Exact Gen 15 Linear-Code Frontier
1. **`G14-F2(b)` Confirms Exact Coupled-LP Boundary:** Adding `Thm G41(a)` + `Thm G33(b)'` kills `G13-F2(a)`'s drifting $O(1)$-weight ghost and pins the minimal surviving coupled-LP ghost squarely onto `(0.75, 0.10, 0.15)` + `(0.75, 0.05, 0.20)` (`|A| = 220.3 == N_AF` exact at $n = 50$, `wt = 0.25`).
2. **`G14-F2(a)` Exposes Massive Subspace Bulk Leakage (`61.5%–75.0%`):** Across every actual linear subspace $W_r$ spanned by weight-$\le 0.30 n$ wedge bases (`(10,6)`, `(15,9)`, `(20,13)`, `(25,16)` — random, block, and SA-optimized), **`61.5%–75.0%`** of active dual vectors unavoidably leak into the high-weight bulk (`mean_wt ~ 0.71`, exceeding `N_AF` by `46x–2,690x`).
3. **Clean Gen 15 Target:** Because `Thm G41(a),(d)` do not yet use primal edge-freeness $V_n \cap \{0, \pm 1\}^n = \{0^n\}$ and `Thm G39(a)` seals single $\mathrm{GL}_k$-averaged products, the decisive next step for $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ is a **rigorous edge-free subspace bulk-leakage theorem** coupling `Thm G33(b)'` + `Thm G41(d)` + `Thm G40` to force active dual mass above `7^{0.1116 n}` (or into the bulk `wt ~ 0.71`)!
