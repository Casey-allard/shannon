# Stage 26 Cycle 7 Endgame — 12T Adversarial Witness Forge Report (`primal-architect`)

**Agent:** `primal-architect` (Stage 26 Cycle 7 Endgame — 12T Adversarial Witness Forge & Defensive Standby)  
**Target Corridor (Lean-Certified, Read-Only `ShannonC7/`):**  
$$3.258840066218353 \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) \;=\; \frac{7\cos(\pi/7)}{1 + \cos(\pi/7)} \;\approx\; 3.317667207394096 \;<\; 3.317667207395.$$
**External Uncertified Lower Checkpoint (`RESULTS.md`):** `3.258840750758974...` (Defensive Alert Threshold: **`> 3.258840750759`**)  
**Honest Corridor & Compute Verdict:**
- **Defensive Lower-Bound Alert:** **`FALSE`** (highest forged non-5D quiet $C_7$ witness: `EF_5_3_7_astar` at `3.214096`, and brand-new $9/16$-quiet record `Lin_C7_916_[7,4]_7` at `3.040277` — zero non-5D witness crossed `3.258840750759`; zero 5D-book/`baseR5` drift).
- **`Vast.ai` Verdict:** **`NO-GO`** (all 41 exact Option 1 matrices up to $d = 20$ and all Option 2 quiet $C_5 / C_7$ witnesses up to $d = 206$ forged and verified locally on CPU `<= 12T`, `CUDA_VISIBLE_DEVICES=""`).
- **Standalone Zero-Warning Verification:** [`verify_cycle7_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/verify_cycle7_primal.py) $\to$ [`cycle7_primal_summary.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/cycle7_primal_summary.json) $\implies$ **`ALL_PASS=True` (`4/4` blocks in `3.371s` under `/home/callard/shannon/.venv/bin/python -B -W error`, `max |dF| = 2.52e-12`, spotless hygiene)**.

---

## Executive Summary of Cycle 7 Endgame Adversarial Deliveries & Catches

| Forge Component | Target Option | Key Certified Witnesses, Structural Discoveries, & Minute-5 Catches | Exact Files |
| :--- | :---: | :--- | :--- |
| **Forge 1 (`30` Exact Matrices, $d = 2..20$)** | **Option 1** (`0 < \delta < 0.235`) | Discovers exact shear extremizer $S_2 = \bigl[\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\bigr]$ ($F(S_2) = \mathbf{0.891271}$, $F^{1/2} = \mathbf{0.944071}$, $r_{\mathrm{mono}} = 1$, strictly beating max dense $2{\times}2$ $B_2 = \bigl[\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\bigr]$ at $0.863060$). Forges 100%-dense rank-bridge bosses up to $d = 20$ via exact Fourier-Bridge: **`Bridge_10xS2+rk1`** ($d=20, \Delta=20, \delta \le 0.10, F^{1/20} = \mathbf{0.857280} \to 0.944071$, defeating naive $7^1 F(M_0) = 2.214 > 1$) and **`Bridge_I10+5xS2+rk1`** ($F^{1/20} = \mathbf{0.881810} \to 0.971633$). Exposes exact **`49^s`-sharper anti-blowup law** (`0.168× F(M_0)` at `rk1`, `0.059×` at `rk2`). Certifies universal ceiling $\max F(M)^{1/r_{\mathrm{mono}}} \le 0.891271$ and Tool 3 peeling jump (`delta_outside_Wlow >= 0.2500 > 0.235`, exact `s_dual` RREF UB verified after `#47`). | [`forge1_opt1_adversaries.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_opt1_adversaries.cpp), [`forge1_opt1_adversaries.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_opt1_adversaries.json), [`forge1_peeling_audit.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_peeling_audit.py), [`forge1_peeling_audit.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_peeling_audit.json) |
| **Forge 1B (`11` Exact Arch-Villains, $d = 8..10$)** | **Option 1** (`#45` §3.1) | Delivers exact **`DualBidiag_K2_d9`** ($M = S_2^{-1} S_1$, BOTH $M$ & $M^{-1}$ 100% dense $\mathrm{wt} \in [8..9]$, $\dim U_{\mathrm{low}} = 9 = d$, $\delta = 4/18 = \mathbf{0.2222} < 0.235$, $F^{1/9} = \mathbf{0.750618}$, $(I_{\mathrm{tot}}(Z)+I_{\mathrm{tot}}(MZ))/d = 0.4256$), linear-rank **`DenseBridge(s)` sweep** ($s = 1..4$ at $d = 8, 10$ showing **strict monotonic decay** `0.184× -> 0.086× -> 0.071×` with ZERO intermediate peak even at $s = 0.4d$), and **`Kron_J3_x_B3_d9`** ($d=9, \delta = 0.1667, F^{1/9} = \mathbf{0.794987}$). | [`forge1_intermed_sparserat.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1_intermed_sparserat.cpp), [`forge1b_intermed_sparserat.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge1b_intermed_sparserat.json) |
| **Forge 2A–2B (Quiet `(C_5, 5/8)` up to $d = 206$)** | **Option 2** (Gate `G1`) | **NEW Closed-Form Family $C_0(k) = \{x \in I_5^k : \sum t_j \equiv 0 \pmod 5\}$:** Certified 100% $5/8$-quiet up to **$d = 206$** (`noncode_L <= 0.98757 < 1`, rate **`2.218666 = 99.84%`** of $20/9$!), hitting $\kappa_3 = +2.96 \times 10^{15}$, $\mathrm{cov}(\tilde{L}_{5/8}, \tilde{Y}_2^2)/\sigma^2 = +0.2613$, and saturating **`98.02%`** of Blueprint 2-A's multiplicative quiet ratio ceiling ($R_2 = 1.3634 / 1.3909$)! Plus direct non-linear ILS $d=4..7$ (`M=14, 29, 61, 131`, rate `2.0066`) and exact linear `[5,2]_5..[13,6]_5` up to **`Lin_C5_58_[13,6]_5`** ($M = 15,625$, rate **`2.10185`**), where nonlinear $\mathrm{cov}(\tilde{L}_{5/8}, \tilde{Y}_2^2)/\sigma^2$ **flips negative** (`-0.00310` on `[9,4]_5`, `-0.00357` on `[13,6]_5`)! | [`forge2_opt2_quiet_witnesses.cpp`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_opt2_quiet_witnesses.cpp), [`forge2_c5_quiet58_witnesses.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c5_quiet58_witnesses.json), [`forge2_spectral_audit.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_spectral_audit.py), [`forge2_spectral_audit.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_spectral_audit.json) |
| **Forge 2C–2D (Quiet `(C_7, 9/16 & a_*)` + Blueprint 2-B Catch)** | **Option 2** (Blueprints 2-A/2-B) | **NEW $9/16$-Quiet $C_7$ Record:** **`Lin_C7_916_[7,4]_7`** ($M = 2,401$, rate **`3.040277 = 97.72%`** of $28/9$, exact integer verified across all `823,543` vertices!). Deeply disordered `C7_ILS_d6_M675` ($E_4 = \mathbf{0.009}$, `110×` below linear) keeps $T_{\mathcal{Z}}^{(3)} = -1.367$. Across all 8 spectral-adversarial SA runs (`d=3,4`, both `9/16` & `a_*`), ZERO quiet $C_7$ code flipped $\kappa_3 < 0$ (min `+0.05499`) or $\mathrm{cov} \le 0$ (min `+0.00073`). **CRITICAL Minute-5 Blueprint 2-B Catch:** On exact $a_*$-quiet `EF_5_3_7_astar` (`hat{1_C} >= 0`, $\kappa_3 = 0, T_{\mathcal{A}^*}^{(3)} = 0$), **BOTH** $T_{\mathcal{Z},\,c_3\text{ even}}^{(3)} = \mathbf{-0.13044 < 0}$ **AND** `#47`'s generalized $T_{\mathcal{Z},\,(c_2+c_3)\text{ even}}^{(3)} = \mathbf{-0.34193 < 0}$ (and `-0.24546 < 0` on `Lin_C7_916_[7,4]_7`), driven by mixed `1 + 1 + (-3) = -1` triples! | [`forge2_c7_quiet_witnesses.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c7_quiet_witnesses.json), [`forge2_spectral_audit.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_spectral_audit.json) |

---

## 1. Adversarial Forge 1 & 1B — Worst-Case Matrices in $0 < \delta < 0.235$ (Option 1)

**Mandatory Asymptotic Litmus Test:** *"If this succeeds, it accelerates deterministic closure of `Conj C6-A2` ($\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ and 100% of `NL-1` for all $n \to \infty$) by exposing the exact worst-case $F(M)^{1/d}$, $F(M)^{1/r_{\mathrm{mono}}}$, distance profiles, peeling-cascade behavior, and $(I_{\mathrm{tot}}(Z) + I_{\mathrm{tot}}(MZ))/d$ inside the sole remaining gap $0 < \delta < 0.235$ up to $d = 20$ without stalling on finite $d$ or linear-only assumptions."*

### 1.1 Exact Building Blocks, Dense Rank-Bridge Bosses ($d = 8..20$), & The `49^s`-Sharper Anti-Blowup Law

Using exact brute-force odometer enumeration over $\mathbb{F}_7^d$ ($d \le 10$, up to $7^{10} = 282.5\text{M}$ vectors) and our exact $O(7^s \cdot k \cdot 7^b)$ Fourier-Bridge identity
$$F(M_0 + U V^T) \;=\; 7^{-s} \sum_{a, \xi \in \mathbb{F}_7^s} \omega^{-\langle \xi, a\rangle} \prod_{j=1}^k G_j(a, \xi), \qquad G_j(a, \xi) := \sum_{z \in \mathbb{F}_7^{b_j}} \omega^{\langle V_j^T z, \xi\rangle} s^{\otimes b_j}(z)\, s^{\otimes b_j}(B_j z + U_j a)$$
(self-tested at $d = 6$ to `4.14e-15` and independently re-verified straight from raw integer $M$ via RREF factorization to `2.52e-12` up to $d = 20$), Forge 1 established:

| Matrix / Family | $d$ | Exact $F(M)^{1/d}$ | $F(M)^{1/r_{\mathrm{mono}}}$ | $(d_{\min}, d_{\mathrm{dual}}) \Rightarrow \delta$ | $r_{\mathrm{mono}} \le$ | $\mathrm{wt}(M)$ | Key Option 1 Significance |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Shear_S2` ($\bigl[\begin{smallmatrix}1&1\\0&1\end{smallmatrix}\bigr]$)** | 2 | **`0.944071`** | **`0.891271`** | `(2, 2) => 0.5000` | 1 | `[1..2]` | **Universal $F^{1/r_{\mathrm{mono}}}$ extremizer** across all 41 forged matrices! |
| `MaxF_Block_2x2` ($\bigl[\begin{smallmatrix}1&1\\1&2\end{smallmatrix}\bigr]$) | 2 | `0.863060` | `0.744872` | `(3, 3) => 0.7500` | 1 | `[2..2]` | Global max over all dense $2\times 2$ in $\mathrm{GL}_2(\mathbb{F}_7)$ (`r_mono = 1`) |
| `Bridge_10xS2+rk1` | 20 | **`0.857280`** | `0.756588` | `<= 4 => <= 0.1000` | 11 | `[19..20]` | **100% dense, $F^{1/d} \to 0.944071$**, defeats naive $7^1 F(M_0) = \mathbf{2.214 > 1}$! |
| `Bridge_I10+5xS2+rk1` | 20 | **`0.881810`** | `0.658102` | `<= 4 => <= 0.1000` | 6 | `[19..20]` | `#43` $I \oplus M_k + \text{rk1}$ archetype: $F^{1/d} \to 0.971633$, $7 F(M_0) = 3.937$ |
| `Bridge_I16+2xS2+rk1` | 20 | **`0.897115`** | `0.484774` | `<= 4 => <= 0.1000` | 3 | `[19..20]` | Shows $F^{1/d} \to 1$ whenever $r_{\mathrm{mono}}/d \to 0$ even at 100% density $\Delta = d$ |
| `Bridge_6xS2+rk1` / `rk2` | 12 | `0.8137` / `0.7460` | `0.7026` / `0.6442` | `<= 0.1667` / `<= 0.375` | 7 / 8 | `[11..12]` / `[9..11]` | Exact $F/F(M_0) = \mathbf{0.168\times}$ (`rk1`) & $\mathbf{0.059\times}$ (`rk2`) vs $7^s = 7, 49$ |
| **`DualBidiag_K2_d9`** | 9 | **`0.750618`** | `0.724098` | **`(4, 4) => 0.2222`** | 8 | `[8..9]` (`inv=[8..9]`) | **`#45` Arch-Villain $S_2^{-1} S_1$:** dense $M$ & $M^{-1}$, $\dim U_{\mathrm{low}} = 9$, $I_{\mathrm{tot}}/d = 0.4256$ |
| **`Kron_J3_x_B3_d9`** | 9 | **`0.794987`** | `0.744511` | **`(3, 3) => 0.1667`** | 7 | `[3..6]` | Rigid Kronecker inside gap, $(I_{\mathrm{tot}}(Z)+I_{\mathrm{tot}}(MZ))/d = 0.3773$ |
| `Kron_S2_x_S2_x_B2` | 8 | **`0.808853`** | `0.753632` | `(3, 3) => 0.1875` | 6 | `[2..8]` | Highest-$F$ Kronecker in $d=8$ inside $0 < \delta < 0.235$ |
| `SA_Dense_d7` | 7 | **`0.771791`** | `0.739179` | `(3, 3) => 0.2143` | 6 | **`[7..7]`** | 100%-dense SA champion; $\dim W_{\mathrm{low}} = 3$, $\delta_{\text{outside}} = 0.2857$ |
| `SA_Dense_d8` | 8 | **`0.743979`** | `0.713201` | `(3, 4) => 0.1875` | 7 | `[7..8]` | Dense SA champion; $\dim W_{\mathrm{low}} = 1$, $\delta_{\text{outside}} = 0.2500$ |

**Key Structural Takeaways for Option 1:**
1. **Exact Anti-Blowup Phenomenon & Monotonic Linear-Rank Bridge Sweep (`s = 1..4`):** By `Thm S26-C6-1`'s positive-dual max-shift identity, $|G_j(a, \xi)| \le F(B_j)$ identically, so a dense rank-$s$ bridge **shrinks** $F(M_0 + UV^T)$ by $\sim 7^{-s}$ rather than amplifying by $7^{+s}$ (`49^s`-fold sharper!). Our exact $d = 10$ sweep on $M = 5{\times}S_2 + UV^T$ confirms **strict monotonic decay** with zero intermediate peak even at $s = 0.4 d$: $F^{1/10} = 0.9441\;(s=0) \to 0.7972\;(s=1, \delta=0.15, F/F_0=0.184\times) \to 0.7391\;(s=2, \delta=0.20, 0.086\times) \to 0.7242\;(s=4, \delta=0.20, 0.071\times)$, vs `2.3976^s = 33.04` and `7^s = 2401`.
2. **Direct Validation of Blueprint 1-A Tool 3 & Peeling Jump:** Across all `d = 7, 8` dense-bulk gap survivors (`forge1_peeling_audit.json`, patched per `#47` to evaluate `peeling_dual.F_inside_Wlow` with exact $s_{\mathrm{dual}} = \hat{s}/\sqrt{7}$), $\dim(W_{\mathrm{low}}), \dim(U_{\mathrm{low}}) \le 3$, residual distance outside $W_{\mathrm{low}}$ and $U_{\mathrm{low}}$ jumps immediately to **$\ge 0.2500 > 0.235$**, and every primal/dual low-weight mass obeys Tool 3's RREF ceilings $(5/7)^{d - s'}$ and $0.586572^{d - s}$. Meanwhile, 0/920 random dense circulants in $d = 6..8$ fell inside $\delta < 0.235$, and Kronecker cascades $B_2^{\otimes k}$ (`0.8631 -> 0.7925 -> 0.7412`) and $H_2^{\otimes k}$ (`0.8631 -> 0.7826 -> 0.7397`) contract strictly with $k$.
3. **Universal Monomial-Rank Ceiling & High Mutual Information:** Across all 41 exact matrices ($d = 2..20$), $\max F(M)^{1/r_{\mathrm{mono}}(M)} = F(S_2) = \mathbf{0.891271}$ (zero violation of $F(M) \le 0.8913^{r_{\mathrm{mono}}(M)}$), and all 11 $d = 8..10$ arch-villains carry massive total correlation $(I_{\mathrm{tot}}(Z) + I_{\mathrm{tot}}(MZ))/d \in [0.3518, 0.4634]$.

---

## 2. Adversarial Forge 2 — Quiet `(C_5, 5/8)` up to $d = 206$ & Disordered Quiet `(C_7, 9/16, a_*)` (Option 2)

**Mandatory Asymptotic Litmus Test:** *"If this succeeds, it stress-tests Option 2's Gate `G1` $(C_5, 5/8)$ calibration and Blueprints 2-A (two-kernel $\Lambda_C$, $H(X|Y)$) & 2-B (Fourier checkerboard sign lock) against high-rate certified quiet $C_5$ codes approaching $20/9$ and maximally disordered quiet $C_7$ codes, exposing which inequalities genuinely separate $C_7$ from $C_5$ as $n \to \infty$ while keeping a defensive lower-bound alert armed at `> 3.258840750759`."*

### 2.1 NEW Explicit Closed-Form $5/8$-Quiet $C_5$ Family $C_0(k) \subset I_5^k$ Reaching `99.84%` of $20/9$ ($d = 4..206$)

Define $C_0(k) := \{x \in I_5^k : \sum_{j=1}^k t_j(x_j) \equiv 0 \pmod 5\} \subset C_5^{\boxtimes 2k}$ ($d = 2k$, $|C_0(k)| = 5^{k-1}$). Because $I_5$ is independent in $C_5^{\boxtimes 2}$ and every non-codeword block $y_j \notin I_5$ has exactly two $I_5$-neighbors with weights $(a, a^2)$ and nonzero index shift $\Delta t_j \in \mathbb{F}_5^\times$, exact 5-point Fourier inversion proves that for any observer $y$ with $m \in [3, k]$ blocks outside $I_5$:
$$L_{5/8}(y) \;\le\; \frac{1}{5}\Bigl((65/64)^m + 2\,\rho_1^m + 2\,\rho_2^m\Bigr), \qquad \rho_{1,2} = \sqrt{a^2 + a^4 + 2a^3\cos(2\pi\{1,2\}/5)} = (0.833128,\; 0.384514),$$
which stays **strictly $\le 1$ for every $k \in [2, 103]$ ($d \in [4, 206]$)**! (Cross-checked against exact integer brute-force on $d = 4, 6$ to `1e-12`!)

| Witness ($C_0(k) \subset I_5^k$) | $d = 2k$ | Rate ($\%$ of $20/9$) | Certified Non-Code $L_{5/8} \le$ | $\sigma^2$ ($A_2=2.247$) | $\kappa_3$ | $T_{\mathrm{tot}}^{(3)}$ | $\mathrm{cov}(\tilde{L}_{5/8}, \tilde{Y}_2^2)/\sigma^2$ | $R_2 / (B_a^d/|C|)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C0_I5k_d4` | 4 | `1.495349` (`67.29%`) | `0.62500` | `1.5946` | `+2.4227` | `-3.0650` | `+0.03552` | `0.3019` |
| `C0_I5k_d10` | 10 | `1.903654` (`85.66%`) | `0.62500` | `1.4344` | `+1.8665` | `-2.8646` | `+0.00543` | `0.2216` |
| `C0_I5k_d40` | 40 | `2.147884` (`96.65%`) | `0.62500` | `23.752` | `+937.14` | `-938.14` | `+0.01544` | `0.2723` |
| `C0_I5k_d100` | 100 | `2.200368` (`99.02%`) | `0.62500` | `3047.1` | `+3.24e7` | `-3.24e7` | `+0.06043` | `0.4327` |
| **`C0_I5k_d206`** | **206** | **`2.218666` (`99.84%`)** | **`0.98757 < 1`** | **`1.50e7`** | **`+2.96e15`** | **`-2.96e15`** | **`+0.26130`** | **`0.9802` (`1.363/1.391`)** |

**Lethal Gate `G1` Calibration Impact:** `C0_I5k_d206` is a 100% certified $5/8$-quiet $C_5$ code at `99.84%` of $Q_{C_5}(5/8) = 20/9$ whose matched-$A_2$ moments simultaneously keep $\kappa_3 \gg 0$, $\mathrm{cov}/\sigma^2 = +0.2613 \gg 0$, AND saturate **`98.02%`** of Blueprint 2-A's multiplicative quiet ratio ceiling $R_2 = \mathbb{E}[Y_a Y_2^2]/\mathbb{E}[Y_2^2] \le B_a^d/|C|$!

### 2.2 Unified Exact Blueprint 2-A & 2-B Spectral Table (Quiet $C_5$ vs. Quiet $C_7$)

| Witness | $q, d$ | Rate | $\sigma^2$ | $\kappa_3$ | $T_{\mathrm{tot}}^{(3)}$ | $T_{\mathcal{A}^*}^{(3)}$ | $Z_{c_3\,\mathrm{ev}}$ / $Z_{c_3\,\mathrm{od}}$ | $Z_{c_{23}\,\mathrm{ev}}$ / $Z_{c_{23}\,\mathrm{od}}$ | $\mathrm{cov}/\sigma^2$ | $H(X|Y)/d$ (`lb`) | $R_2/\text{ceil}$ | $E_4$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_ILS_d4_M14` | 5, 4 | `1.93434` | `0.8373` | `+1.1236` | `-1.9837` | `+0.7681` | `+9.465 / -12.217` | *(same)* | `+0.03316` | `0.1421 (0.1224)` | `0.6200` | `0.243` |
| `C5_ILS_d7_M131` | 5, 7 | `2.00663` | `0.4842` | `+0.3493` | `-1.3375` | `+0.3901` | `+10.560 / -12.287` | *(same)* | `+0.01429` | `0.1694 (0.1591)` | `0.5196` | `0.017` |
| `Lin_C5_58_[9,4]_5` | 5, 9 | `2.04481` | `0.3001` | `+0.1204` | `-1.1183` | `+0.0117` | `+8.081 / -9.211` | *(same)* | **`-0.00310`** | `0.1820 (0.1779)` | `0.4810` | `1.000` |
| **`Lin_C5_58_[13,6]_5`** | 5, 13 | **`2.10185`** | `0.2079` | `+0.0717` | `-1.0716` | `+0.0066` | `+18.808 / -19.886` | *(same)* | **`-0.00357`** | `0.2069 (0.2054)` | `0.4889` | `1.000` |
| `C7_C6cert_d4_M79` | 7, 4 | `2.98131` | `0.4549` | `+0.2410` | `-1.1442` | `-0.0019` | `+0.708 / -1.850` | `+0.979 / -2.121` | `+0.02985` | `0.2155 (0.2048)` | `0.6953` | `0.059` |
| `C7_ILS_d6_M675` | 7, 6 | `2.96177` | `0.4673` | `+0.3033` | `-1.2844` | `+0.0826` | `+1.685 / -3.052` | `+2.560 / -3.927` | `+0.02076` | `0.2077 (0.1983)` | `0.5481` | **`0.009`** |
| **`Lin_C7_916_[7,4]_7`** | 7, 7 | **`3.04028`** | `0.2901` | `+0.0808` | `-1.0740` | `+0.1643` | `+0.763 / -2.001` | **`-0.245 / -0.993`** | `+0.01393` | `0.2301 (0.2244)` | `0.5766` | `1.000` |
| **`EF_5_3_7_astar`** | 7, 5 | **`3.21410`** | `0.1677` | **`0.0000`** | `-0.9709` | **`0.0000`** | **`-0.130 / -0.840`** | **`-0.342 / -0.629`** | `+0.04461` | `0.2786 (0.2781)` | `0.8598` | `1.000` |
| `AdvC7_d3_916_minKap3` | 7, 3 | `2.84387` | `0.3666` | **`+0.0550`** | `-0.8087` | `+0.0890` | `+0.080 / -0.977` | `+0.105 / -1.003` | `+0.05792` | `0.1796 (0.1576)` | `0.6870` | `0.177` |
| `AdvC7_d3_916_minCov` | 7, 3 | `2.84387` | `0.7808` | `+0.7073` | `-1.4610` | `+0.0791` | `+1.247 / -2.787` | `+2.215 / -3.755` | **`+0.00073`** | `0.1837 (0.1576)` | `0.6665` | `0.210` |
| `AdvC7_d4_916_minKap3` | 7, 4 | `2.91295` | `0.4449` | `+0.1618` | `-1.0560` | `+0.0489` | `+0.417 / -1.522` | `+0.558 / -1.663` | `+0.02086` | `0.1982 (0.1816)` | `0.6378` | `0.060` |
| `AdvC7_d4_astar_minKap3` | 7, 4 | `2.95259` | `0.4243` | `+0.1671` | `-1.0666` | `+0.0450` | `+0.439 / -1.550` | `+0.675 / -1.787` | `+0.03118` | `0.2070 (0.1932)` | `0.6514` | `0.060` |

*(Full 23-witness audit including all 5 linear $C_5$ codes, all 4 $C_5$/$C_7$ ILS dimensions, and all 8 adversarial SA witnesses is stored in [`forge2_spectral_audit.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_spectral_audit.json).)*

### 2.3 Critical Minute-5 Blueprint 2-B Catch (`EF_5_3_7_astar` & `Lin_C7_916_[7,4]_7`)

Even though `EF_5_3_7_astar` is a **linear** $a_*$-quiet code (so $\widehat{\mathbf{1}_C}(\xi) \ge 0$ everywhere — zero Fourier phase cancellations!) with $\kappa_3 = 0$ and $T_{\mathcal{A}^*}^{(3)} = 0$ identically:
1. **Raw $c_3(\xi_4) \bmod 2$ split (`#45` Blueprint 2-B):** $T_{\mathcal{Z},\,c_3\text{ even}}^{(3)} = \mathbf{-0.13044 < 0}$ (strictly negative, NOT positive!).
2. **Generalized $(c_2(\xi_4) + c_3(\xi_4)) \bmod 2$ split (`#47` Item 4):** $T_{\mathcal{Z},\,(c_2+c_3)\text{ even}}^{(3)} = \mathbf{-0.34193 < 0}$ on `EF_5_3_7_astar` AND $\mathbf{-0.24546 < 0}$ on `Lin_C7_916_[7,4]_7`!
3. **Exact 1-Coordinate Root Cause:** Mixed $\pm 1$-input triples such as **`1 + 1 + (-3) \equiv -1 \pmod 7`** carry **negative** kernel weight $\hat{\psi}_2(1)^2 \hat{\psi}_2(-3) < 0$ while outputting $\xi_4 = -1$ with $c_2(-1) + c_3(-1) = 0$ (**even**!). Thus ANY Fourier-space upper bound on $|T_{\mathcal{Z}}^{(3)}|$ via checkerboard parity MUST explicitly separate the pure $\{0, \pm 3\}^n$ input sub-sum from the $\pm 1$-mixed input sub-sum (not merely partition output modes $\xi_4 \in \mathcal{Z}_n$)!

---

## 3. Standalone Zero-Warning Verification & Hygiene Certification

Running [`verify_cycle7_primal.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/verify_cycle7_primal.py) under `/home/callard/shannon/.venv/bin/python -B -W error` (with `CUDA_VISIBLE_DEVICES=""` and `PYTHONDONTWRITEBYTECODE=1`) independently certified all 4 blocks in **`3.371s`** (`ALL_PASS=True`, [`cycle7_primal_summary.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/cycle7_primal_summary.json)):
1. **`[PASS 1/4]` Forge 1 + 1B Option 1 Adversaries:** All `30 + 11` matrices invertible mod 7 with exact degree ranges; exact brute-force ($d \le 8$) and independent RREF Fourier-Bridge ($d = 10..20$) $F(M)$ verified to `max |dF| = 2.52e-12`; `max F^{1/r_mono} = 0.779207 <= F(S_2) = 0.891271`; all $d = 7, 8$ gap peeling jumps $\ge 0.2500$ and primal/dual Tool 3 RREF ceilings verified.
2. **`[PASS 2/4]` Forge 2 Quiet `(C_5, 5/8)`:** Exact integer (`CAP = 8^d`) quietness & independence verified on all 4 ILS witnesses (`d = 4..7`) and all 5 linear codes (`[5,2]_5..[13,6]_5`, confirming $\ge 2$ negative-`cov` codes); direct brute-force cross-check of $C_0(k)$ at $d = 4, 6$ (`< 1e-11`) plus exact Fourier triangle bound `0.98757 < 1` at $d = 206$ (`rate = 2.218666 = 99.84%` of $20/9$).
3. **`[PASS 3/4]` Forge 2 Quiet `(C_7, 9/16 & a_*)`:** Exact integer (`CAP = 16^d`) quietness & independence verified on all 4 ILS witnesses (`d = 3..6`) and new record `Lin_C7_916_[7,4]_7` (`rate = 3.040277`); all 8 spectral-adversarial SA witnesses verified (`min kap3 = +0.05499`, `min cov = +0.00073`); `EF_5_3_7_astar` catch verified; `defensive_alert = False`.
4. **`[PASS 4/4]` Hygiene:** `0` `.pyc`/`__pycache__`/ELF binaries inside `primal/cycle7_endgame/`, `0` `primal_*` files in `scratch/`, `0` edits outside `primal/cycle7_endgame/`.
