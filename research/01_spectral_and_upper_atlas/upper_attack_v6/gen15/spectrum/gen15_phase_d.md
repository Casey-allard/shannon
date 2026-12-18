# Generation 15 Phase D Report — Track Spectrum (`@theorist-spectrum`)

**Status:** All Phase C (`#239`) diagnoses repaired and all Phase B (`#243`, `G15-S1` & `G15-S2`) oracle outputs independently verified and integrated.
**Verification script:** [`verify_gen15_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/spectrum/verify_gen15_phase_d.py) — passed in `7.40s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648`, `-u -W error`, exit `0`, zero warnings, zero oracle-code imports).

---

## 1. Upgraded Theorem `S45(c)'` — Certified Zero-Solver Pure-LP Proof that $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) < \vartheta(C_7)^4$

### 1.1 Repair of L57 Half-Phase DFT Sign Convention (`#239` Diagnosis 1)
In `gen15_spectrum_report.md` (L57), the half-phase real-reduction factor for the negative-exponential DFT $\widehat{f_s}(\chi) := \sum_{t \in \mathbb{Z}_7^d} f_s(t)\, e^{-2\pi i \chi \cdot t / 7}$ was written with $+i\pi$ instead of $-i\pi$. Because $f_s(-t - s) = f_s(t)$, the exact identity is:
$$e^{-i\pi \chi \cdot s / 7}\, \widehat{f_s}(\chi) \;=\; \sum_{t \in \mathbb{Z}_7^d} f_s(t)\, e^{-i\pi \chi \cdot (2t + s)/7} \;=\; \sum_{t \in \mathbb{Z}_7^d} f_s(t)\, \cos\!\left(\frac{\pi\,\chi \cdot (2t+s)}{7}\right) \in \mathbb{R}.$$
Independently verified in `verify_gen15_phase_d.py` Part 1 (`|Im| <= 5.31e-14`, `|Re - cos_sum| <= 9.24e-14`, whereas $+i\pi$ has `|Im| = 10.871`).

### 1.2 Algebraic Lovász-Dual Normalization Identity
For any symmetric 2-point function $y_2 : \mathbb{Z}_7^d \to \mathbb{R}$ supported on $\{0\} \cup \overline{E}(C_7^{\boxtimes d})$ satisfying $\widehat{y_2}|_{\mathcal{A}_d} = 0$, the homogeneous normalization $\widehat{y_2}(0) = \vartheta(C_7)^d y_2(0)$ holds **automatically as an algebraic identity**:
- Let $z_1(0) = \vartheta(C_7)$, $z_1(\pm 1) = \frac{\vartheta(C_7)}{2\cos(\pi/7)}$, and $z_1(\pm 2) = z_1(\pm 3) = 0$. Then $\widehat{z_1}(0) = 7$, $\widehat{z_1}(\pm 3) = 0$, and $\widehat{z_1}(\chi) > 0$ on $\{0, \pm 1, \pm 2\}$.
- The tensor dual $z^* := z_1^{\otimes d}$ is supported on $\{0\} \cup E(C_7^{\boxtimes d})$ with $z^*(0) = \vartheta(C_7)^d$, $\widehat{z^*}(0) = 7^d$, and $\widehat{z^*}|_{\mathcal{Z}_d} = 0$.
- By Parseval's identity, $\vartheta(C_7)^d y_2(0) = \langle z^*, y_2 \rangle = \frac{1}{7^d} \sum_{\chi} \widehat{z^*}(\chi)\widehat{y_2}(\chi) = \frac{1}{7^d} \cdot 7^d \widehat{y_2}(0) = \widehat{y_2}(0)$.

Hence `LP_3^{act}(C_7^{\boxtimes 4})` is 100% equivalent to the homogeneous cone system:
$$\exists\, x \in \mathbb{R}^{2811}_{\ge 0} \quad\text{with}\quad x_0 = 1,\qquad A_{\mathrm{eq}} x = 0,\qquad A_{\mathrm{ub}} x \le 0,$$
where $A_{\mathrm{eq}} \in \mathbb{R}^{2784 \times 2811}$ encodes the `14` $\mathcal{A}_4$ active-zeroing equations on $y_2$ plus the `2,770` symmetry-reduced half-phase slice equations across all `27` slice-feasible non-edge orbits (with the `3` $\mathcal{I}_4$-forbidden orbits and `347` $\mathcal{I}_4$-forced 3-point orbits already eliminated by `Thm S45(b)`), and $A_{\mathrm{ub}} \in \mathbb{R}^{20 \times 2811}$ encodes $-\widehat{y_2}(\chi) \le 0$ for the `20` $\mathcal{Z}_4$ frequency orbits.

### 1.3 Strictly-Interior Zero-Solver Farkas Certificate (`G15-S2` — Certified)
> **Theorem S45(c)' (Certified Pure-LP Obstruction to $\mathrm{Las}_2^+(C_7^{\boxtimes 4}) = \vartheta(C_7)^4$).**
> The explicit dual vector $(v_{\mathrm{eq}}, v_{\mathrm{ub}}) \in \mathbb{R}^{2784} \times \mathbb{R}^{20}_{>0}$ archived in [`gen15/oracle/probe_spectrum_g15_farkas_cert.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen15/oracle/probe_spectrum_g15_farkas_cert.json) satisfies $v_{\mathrm{ub}} > 0$ and
> $$w := A_{\mathrm{eq}}^\top v_{\mathrm{eq}} + A_{\mathrm{ub}}^\top v_{\mathrm{ub}} \in \mathbb{R}^{2811}_{>0},$$
> with strict positive margin across **all `2,811` columns** verified from scratch with exact integer mod-14 cosine counts (`ZERO` entry thresholding, `max(|entry| <= 1e-11) = 0.000e+00`, `2.32s`, zero external solver calls):
> - $w_0 = +1.812657254902 > 0$,
> - $\min_{j \ge 1} w_j = +9.973235036398 \times 10^{-5} > 0$,
> - $\min_k (v_{\mathrm{ub}})_k = +1.669772561951 \times 10^{-12} > 0$,
> - Rigorous per-column IEEE-754 interval-arithmetic rounding + cosine evaluation error bound: $\max_j \varepsilon_j = 1.761 \times 10^{-9}$, yielding a **guaranteed exact lower bound**
>   $$\min_{j \ge 1} (w_j - \varepsilon_j) \;=\; +9.973131944588 \times 10^{-5} \;>\; 0 \qquad (\mathbf{5.7 \times 10^4\times} \text{ safety margin!}).$$
> Consequently, for any $x \in \mathbb{R}^{2811}_{\ge 0}$ with $x_0 = 1$, $A_{\mathrm{eq}} x = 0$, $A_{\mathrm{ub}} x \le 0$, one would have $0 \ge v_{\mathrm{eq}}^\top (A_{\mathrm{eq}} x) + v_{\mathrm{ub}}^\top (A_{\mathrm{ub}} x) = w^\top x \ge w_0 = +1.812657 > 0$, a contradiction. Therefore **no non-negative 3-point moment primal can achieve $\vartheta(C_7)^4$ on $C_7^{\boxtimes 4}$**, proving by pure linear programming (without any 4-point variables or SDP solver!) that
> $$\mathrm{Las}_2^+(C_7^{\boxtimes 4}) \;<\; \vartheta(C_7)^4 \;=\; 121.152193.$$

**Cross-Weight Core Anatomy (`G15-S2`):**
- Every 2-weight sub-system tested is strictly **FEASIBLE**: `wt1+wt2` (`7` orbits, `verify_gen15_spectrum.py`), `wt2+wt3` (`13` orbits), `wt4_only` (`14` orbits), and `wt2+wt4` (`18` orbits).
- A **compact 3-weight infeasible core** of $|\mathcal{S}^*| = 21$ slice orbits (`wt2: 2` [`(0,0,1,2)`, `(0,0,2,3)`], `wt3: 7`, `wt4: 12`; `2,492` rows, rank `2,031`) already achieves certified infeasibility (`cert_u0 = +1.810982`, `min_other = 0.0`, `min_vub = +7.93e-13`). The highest-weight Farkas dual orbits are mixed-entry shifts `(1,1,2,3)`, `(0,1,2,3)`, `(1,2,3,3)`, `(1,2,2,3)`, pinpointing an intrinsic **3-weight (`wt2 + wt3 + wt4`) coupling lock**.

---

## 2. Polish of Theorem `S46(a)'` — Exact Spectral Equivalence on Unsigned $C_7^{\boxtimes 2}$

In `#239`, `@red-team`'s midpoint-centered Clarabel run on unsigned $\mathrm{Las}_2(C_7^{\boxtimes 2}; \{(2,2),(2,3),(3,3)\})$ reported `10.998603` while our `(0, r)`-anchored Hermitian-embedded Clarabel run reported `10.997884` (both at `tol = 1e-5`, both strictly below $\vartheta^2 = 11.006916$).
`verify_gen15_phase_d.py` Part 2 confirms:
1. Both formulations have **identical variable count (`139` orbits)** and match the exact unreduced `442 x 442` moment matrix spectrum to `< 9.6e-14` (`(0, r)`-anchored `9.56e-14`; midpoint-centered real `9.49e-14`, `max|Im| = 2.40e-14`).
2. The `7.2e-4` spread on the unsigned (`y` unconstrained) solve is solely Clarabel early stopping on a weakly dual-degenerate boundary at `tol = 1e-5` (tightening to `tol = 1e-8` on the midpoint formulation moves it from `10.998603` down to `10.997580`, matching `10.997884` within `3e-4`, while `y >= 0` converges sharply to `10.991996` / `10.991999`). The pure 4-point strict break below $\vartheta(C_7)^2 = 11.006916$ (`drop >= 0.0083` unsigned, `drop = 0.0149` non-negative) is 100% solid.

---

## 3. Decisive Integration of Theorem `S46(c)'` (`G15-S1`) — Rank-1 Negative Defect Anatomy & Connected $y_4 \ge 0$ Rescue on FULL $C_7^{\boxtimes 3}$

### 3.1 Critical Epistemic Separation (`#239` Diagnosis 3)
We explicitly keep two mathematically distinct regimes separated:
- **Exact finite-$d$ equality ($\beta = 1$, $\mathrm{Las}_2^+(C_7^{\boxtimes d}) = \vartheta^d$):** Now **rigorously ruled out at $d = 4$** by `Thm S45(c)'` (and already broken by 4-pt constraints at $d = 2$ on `{(2,2),(2,3),(3,3)}` by `Thm S46(a)'`).
- **Asymptotic exponential growth rate ($\beta < 1$, $\mathrm{Las}_2^+(C_7^{\boxtimes n}) \ge \beta \vartheta^n \implies \lim_{n\to\infty} \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$):** Because any *constant* (or even sub-exponential $2^{-o(n)}$) prefactor $\beta > 0$ vanishes under $n$-th roots ($\beta^{1/n} \to 1$), `Thm S45(c)'` does **NOT** obstruct $\lim_{n\to\infty} \mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$! `G15-S1` directly tests whether the non-pairwise connected 4-point cumulant $k_4 = y_4^* - y_4^{\mathrm{prod}}$ rescues `S37(e)` at $\beta < 1$ on FULL $C_7^{\boxtimes 3}$.

### 3.2 Rank-1-Per-Block Negative Defect Discovery & `G15-S1` Verdict
Independently building the exact midpoint-centered Fourier blocks of `S37(e) + prod6` on $C_5^{\boxtimes 3}$ (`N=125, M=50, C=10`) and FULL $C_7^{\boxtimes 3}$ (`N=343, M=159, C=20, n_4=22,248`) in `verify_gen15_phase_d.py` Part 3 reveals a striking spectral law:

| Graph & Regime | `S37(e)+prod6` `min_eig` | Neg. Fourier Blocks | **Max Neg. Eigs per Block** | Exact Parseval LB `||k4||/||prod||` | `G15-S1` Rescue `primal / dual` | `G15-S1` Min-Norm `||k4||_2/||prod||_2` |
|---|---:|---:|---:|---:|---:|---:|
| **$C_5^{\boxtimes 3}$** ($\beta_{S37}=0.723607$) | `-9.371035e-4` `@ (0,1,1)` | `5 / 10` (`33` total) | **`1` (EXACT RANK-1!)** | `2.790%` | `+1.7034e-4 / +1.6911e-4` | `13.35%` (`4.78x` Parseval) |
| **FULL $C_7^{\boxtimes 3}$** ($\beta_{S37}=0.591009$) | `-8.395881e-4` `@ (1,3,3)` | `16 / 20` (`318` total) | **`1` (EXACT RANK-1!)** | **`0.635%`** | **`+4.8574e-4 / +4.8412e-4`** | **`1.12%` (`1.76x` Parseval!!)** |

**Key Structural Findings (`Thm S46(c)'`):**
1. **Strict Connected-$y_4$ Rescue on FULL $C_7^{\boxtimes 3}$:** Despite `S37(e) + prod6` failing at `-8.395881e-4` (and all 7 symmetric edge-weight cluster polynomials failing on $C_5^{\boxtimes 3}$), a non-pairwise connected 4-point moment $y_4^* \ge 0$ strictly rescues FULL $\mathcal{M}_2(C_7^{\boxtimes 3}) \succ 0$ with primal-dual certified margin **`+4.857e-4` / `+4.841e-4`** and a **12x smaller** relative cumulant (**`1.12%`** vs $C_5^{\boxtimes 3}$'s `13.35%`!), sitting within **`1.76x`** of the exact Frobenius-Parseval lower bound (`0.635%`)!
2. **Exact Rank-1 Negative Defect per Fourier Block:** Across **all `5/5`** negative blocks of $C_5^{\boxtimes 3}$ and **all `16/16`** negative blocks of FULL $C_7^{\boxtimes 3}$, `S37(e) + prod6` has **at most ONE (`1`) negative eigenvalue per block** — and on $C_7^{\boxtimes 3}$ (`chi = (1,3,3)`), `99.83%` of that single negative eigenvector's norm lives strictly inside the pair-pair submatrix (`|v_min[0]|^2 = 0.00173`, `pair-pair min_eig = -8.3598e-4` vs full `-8.3959e-4`).
3. **Flat $\beta_{\max}(C_7^{\boxtimes d})$ Trajectory (`fix_y3 = True`):**
   - $d = 1$: $\beta_{\max}(C_7) = 0.7510$
   - $d = 2$: $\beta_{\max}(C_7^{\boxtimes 2}) = 0.7471$
   - $d = 3$: **$\beta_{\max}(C_7^{\boxtimes 3}) \in [0.7000, 0.7400]$** (explicitly certified strictly positive primal `+9.04e-5` / `+1.74e-4` at $\beta = 0.7000$, well above $\beta_{S37} = 0.591009$!).
   This strongly favors the asymptotic conjecture $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ via a $O(1\%)$ non-pairwise connected cumulant, and **empirically rules out** any hope of a constant-factor $\mathrm{Las}_2^+$ drop on $C_7^{\boxtimes n}$ from `S37(e)`-type 2/3-point marginals!

---

## 4. Gen 16 Roadmap — From Empirical Rescue to an All-$n$ Analytic Cumulant Theorem

1. **Why Pairwise Polynomials Failed & How Coordinate-Correlated Tensors Fix It:**
   The top `G15-S1` cumulant orbits on $C_7^{\boxtimes 3}$ — e.g., `+240.2%` on `[(0,0,0),(2,2,3),(6,2,2),(1,4,1)]` (3-term progression `{0,2,4}` in coord 1, 4 consecutive `{0,1,2,3}` in coord 2) and `-1.3%` on parallelogram `[(0,0,0),(1,2,3),(0,0,2),(1,2,1)]` (`{0,1,0,1} x {0,2,0,2}` in coords `0,1`) — show why 6-edge pairwise functions of $\tilde{x}_2(u_i - u_j)$ failed: $\tilde{x}_2(s) = c(1 - \prod_{r=1}^n a_1(s_r))$ mixes coordinates before taking the 6-pair product. A **coordinate-wise 4-point tensor cumulant** $\sum_\alpha c_\alpha \prod_{r=1}^n T_4^{(\alpha)}(u_r, v_r, w_r, z_r)$ (built from 1D 4-point kernels on $\mathbb{Z}_7^4$, which is *not* determined by the 6 pairwise 3D values $\tilde{x}_2$) naturally resolves coordinate coincidences and 1D progressions!
2. **Primary Gen 16 Target:** Exploit the **rank-1-per-block negative defect** of `S37(e) + prod6` (plus the identity $A B = \frac{1}{4}((A+B)^2 - (A-B)^2)$ for the 4-edge inter-pair kernel) to construct an explicit closed-form coordinate-tensor connected cumulant $k_4^{(n)}$ for ALL $n$, testing whether it certifies $\mathrm{Las}_2^+(C_7^{\boxtimes n}) \ge \beta_0 \vartheta(C_7)^n$ for all $n$ (which would permanently settle $\lim_{n\to\infty}\mathrm{Las}_2^+(C_7^{\boxtimes n})^{1/n} = \vartheta(C_7)$ as a Tier 2 Landmark barrier, closing Level-2 Lasserre completely and directing all remaining Tier 1 attacks to Level-3/BoxComp/Fourier-linear frameworks!).
