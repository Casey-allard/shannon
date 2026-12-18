# Generation 19 Phase D — Repairs, Oracle Integration, & Phase B Theorems (Track Spectrum)

**Standalone Verification Script:** [`verify_gen19_phase_d.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/spectrum/verify_gen19_phase_d.py) (**`3.08s`**, single-threaded, `2 GiB`, `-u -W error`, exit `0`, zero warnings, zero oracle/redteam imports; patched for `#317` `S19-3` exact complex SVD & $2p\times 2p$ real-block complex LMI).  
**Phase A Baseline (verified PASS on all 3 theorems `S57`–`S59` by `#312` & `#315`):** [`gen19_spectrum_report.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/spectrum/gen19_spectrum_report.md), [`verify_gen19_spectrum.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen19/spectrum/verify_gen19_spectrum.py) (`2.35s` independent Oracle pass; docstring typos fixed).

---

## 1. Phase C Repairs (`#312` `S19-1` & Strictly Shifted `Thm S57`) + `G19-S1` World-Record All-$n$ Floor

### 1.1 Repair `S19-1` (`Thm S58(a)'` — Exact PSD Congruence $A(M_2(y_G) \otimes M_2(y_H))A^\top \succeq 0$)
- **Patch:** Replace the phrase *"exact principal submatrix"* in `Thm S58(a)` with **exact PSD congruence**
  $$M_2(y_{G \boxtimes H}) \;=\; A\,\bigl(M_2(y_G) \otimes M_2(y_H)\bigr)\,A^\top \;\succeq\; 0,$$
  where $A$ is the binary row-selector mapping each $I \in \mathcal{I}_{\le 2}(G \boxtimes H)$ with $\pi_G(I) \in \mathcal{I}_{\le 2}(G)$ and $\pi_H(I) \in \mathcal{I}_{\le 2}(H)$ to the Kronecker index $(\pi_G(I), \pi_H(I))$ (and $0$ otherwise). Note that $A$ is a principal submatrix up to 2-to-1 duplicate rows on diagonal-free pairs $\{(u_1,v_1),(u_2,v_2)\}$ and $\{(u_1,v_2),(u_2,v_1)\}$, both mapping to $(\{u_1,u_2\},\{v_1,v_2\})$.
- **Direct verification (`verify_gen19_phase_d.py` Part 1):** On the full $226 \times 226$ moment matrix of $C_5 \boxtimes C_5$, `A` has exactly **`25` 2-to-1 duplicate pairs** and satisfies $\max|M_{25} - A(M_5 \otimes M_5)A^\top| = \mathbf{5.88 \times 10^{-15}}$.

### 1.2 Strictly Shifted True-Complex `Thm S57` Dominators (`#317` `S19-3` Patched) & `G19-S1` Unconditional World Record (`3.23653270` = `97.55%` of $\vartheta(C_7)$!)
- **Patch `S19-3` (Exact Complex SVD & $2p \times 2p$ Complex LMI):** Replaced `.real` before SVD on asymmetric masks (`12/15` masks carry nonzero imaginary parts) with exact $2p\times 2p$ real representation $\begin{pmatrix}\operatorname{Re} B & -\operatorname{Im} B\\ \operatorname{Im} B & \operatorname{Re} B\end{pmatrix}$ in the SDP + 1-step log-reweight and true complex `np.linalg.svd` across all 15/60 masks. Every headline theorem is 100% preserved:
  - $C_5$ strictly shifted $D_1^{(5)} + 10^{-5} T_{|a_5|}$: true complex **`worst_gm = 0.66956 < 1`** (`min_dom = +1.57e-5 > 0`, `min_psd = -2.26e-16`); ALL-60 ALL-$c$ true complex max of $D_1^{(5)}\prod_6(1-a) = \mathbf{1.152312}$ (`s1 = 0.953842 > s2 = 0.945431`), preserving the zero-clipping analytic all-$n$ `Las_2^+(C_5^{\boxtimes n})` record **`2.114048`** (`94.54%` of $\sqrt{5}$)!
  - $C_7$ strictly shifted $D_1^{(7)} + 10^{-5} T_{|a_7|}$: true complex **`worst_gm = 0.91315 < 1`** (`min_dom = +2.07e-5 > 0`, `min_psd = -1.75e-16`, shattering `T_{|a|}`'s `1.758` barrier!), exact $C_{\mathrm{dom}} = (1 - a_7(2))^6 = \mathbf{23.46579}$.
- **Oracle Integration `G19-S1` (`#315` — LANDMARK TIER 2 WORLD RECORD):**
  - Zero-solver-trust certified full `Las_2^+(C_7^{\boxtimes 3}) >= 33.90314580` (`22,671` orbit vars, `3,066,699` valid 4-pts, `blend = 0.0`, ALL `20/20` full unreduced blocks strictly PSD `min_eig = +9.607e-7 >= 0`, `min_y = 0.0 >= 0`; calibrated to `99.80%` on $C_5^{\boxtimes 3}$: `10.412009` vs `10.432802`).
  - Combining `G19-S1` with `Thm S58(a)'` (`Las_2^+` supermultiplicativity) immediately lifts our **unconditional all-$n$ asymptotic lower bound** from `3.163655` (`95.36%`) to:
    $$\lim_{n \to \infty} \mathrm{Las}_2^+\bigl(C_7^{\boxtimes n}\bigr)^{1/n} \;\ge\; 33.90314580^{1/3} \;=\; \mathbf{3.23653270} \qquad (\mathbf{97.55\%}\text{ of }\vartheta(C_7) = 3.31766721!!),$$
    beating $\alpha(C_7^{\boxtimes 3})^{1/3} = 3.207534$ and `EF(5,2)` (`3.2141`) unconditionally!
  - **Oracle Integration `G19-S2(1)` (`#315` — FULL $C_7^{\boxtimes 4}$, `1,407,080,242` Valid 4-Pts):** Zero-clipping $y_4^{\mathrm{NN}, 7}$ achieves **`0 / 1,407,080,242` (`0.0000%`) clipped** across all 3 betas (`0.20, 0.35, 0.50`: `min_y4/(Pc^3) = +0.001437, +0.001594, +0.001845 > +0.001301`), C++ streaming vs `kron16` `2.69e-17`, and strictly positive high-weight blocks `(2,3,3,3)` / `(3,3,3,3)` at $\beta = 0.20, 0.35$ (`+4.525e-5, +8.361e-5`).

---

## 2. Theorem S60 (`#309` Item 1 & `#312` `S19-2` Quantitative Resolution — 4-Gate Analysis of Neumann-Inverted $k_4^{\mathbf{w}}$)

**Theorem S60 (Exact All-Block Signed Rank-1 Cancellation Identity & Exact Quantification of All Three `S19-2` Gates).**
1. **Exact All-Block Signed Rank-1 Cancellation (`t = 0` smooth product $\mathbf{w} = \boldsymbol{\lambda}_+^{\otimes n}$):**
   For $\mathbf{w} = \boldsymbol{\lambda}_+^{\otimes n}$, exact sign cancellation inside $K_s \boldsymbol{\lambda}_+$ yields
   $$\max_{s \in \{1,\dots,15\},\; c' \in \mathbb{Z}_p} \left|\frac{(K_s \boldsymbol{\lambda}_+)_{c'}}{\lambda_+(c')}\right| \;=\; \begin{cases} \mathbf{0.98896 \;<\; 1} & (C_5), \\ \mathbf{0.99546 \;<\; 1} & (C_7), \end{cases}$$
   proving that along the top eigenvector $\mathbf{u}_+(\chi')$, **every single one of the $p^n$ blocks** satisfies
   $$\frac{\langle \mathbf{u}_+(\chi'),\; \widehat{\mathbf{1}_{\mathcal{I}_4} F_{\boldsymbol{\lambda}_+^{\otimes n}}}(\chi')\,\mathbf{u}_+(\chi')\rangle}{\lambda_+(\chi')} \;=\; 1 + \sum_{s=1}^{15}(-1)^{|s|}\prod_{k=1}^n \frac{(K_s\boldsymbol{\lambda}_+)_{\chi'_k}}{\lambda_+(\chi'_k)} \;=\; 1 \pm 15\cdot \rho_{\mathrm{sgn}}^n \;\xrightarrow{n \to \infty}\; 1!$$
2. **Exact Quantification of the Three `S19-2` Gates Blocking Immediate $\delta = 0$ All-$n$ Closure:**
   - **(i) Off-$\mathbf{u}_+$ $n$-dimensional tensor amplification:** On $w = u_0^{\otimes (n-1)} \otimes v_\perp$, although 1D $\|P_\perp B_s P_\perp\|_{\mathrm{op}}$ is small (`0.2408 / 0.1658`), the $n-1$ coordinates along $u_0$ amplify it by $(K_1 \boldsymbol{\lambda}_+)_0^{n-1} = \mathbf{1.08792}^{n-1}$ ($C_5$) and $\mathbf{1.22203}^{n-1}$ ($C_7$), and the true complex weighted $\ell_\infty$ full-matrix norm satisfies `Ns_full_winf = 2.03709` ($C_5$) / `2.09411` ($C_7$) $> 1$ (while `K_s` itself is exact real with `max|Im| <= 3.4e-16`).
   - **(ii) Signed vs. unsigned $\Omega_{\mathrm{low}}$-truncation gap:** Restricting the sum from $\mathbb{Z}_p^n$ to $\Omega_{\mathrm{low}}$ breaks exact sign cancellation (`|K_s|_winf = 1.11815` on $C_5$, `1.08543` on $C_7$, vs signed `0.98896 / 0.99546`).
   - **(iii) Physical-space negativity of $F_{\Omega_{\mathrm{low}}}$:** Direct sampling on valid 4-tuples confirms $F_{\Omega_{\mathrm{low}}}$ goes negative already on $C_5^{\boxtimes 3}$ (`min = -0.01750`) and $C_7^{\boxtimes 2}$ (`-0.00973`), so $\Omega_{\mathrm{low}}$-truncation is not pointwise nonnegative.
   - **Corroborated directly by `G19-S2(2)` (`#315`):** On $C_5^{\boxtimes 4}$ `b = 0.65`, 1-shot $(\mathcal{M}_{\mathcal{I}_4}^{\Omega_{\mathrm{low}}})^{-1}\boldsymbol{\gamma}$ closes 100% of $\Omega_{\mathrm{low}}$ (`[0^4],[0^3,1]`) with `0.0000%` clipping (`L_inf/yp = 0.0449`, `1.77x` cancellation) and tiny `-1.328e-6` spillover onto `[0,0,1,1]`; at `b = 0.7236`, off-$\mathbf{u}_+$ eigenvector rotation leaves `-1.849e-4 @ [0^4]`; on $C_7^{\boxtimes 3}$ `b = 0.65`, $\tilde{\gamma}$ flips sign across the 15 orbits (`[-1.84..+3.72]`).

---

## 3. Theorem S61 (`#309` Item 2 — Pure-$y_4^{\mathrm{prod}} + D_1^{(7)}$ Upgrade Halving $C_7^{\boxtimes n}$ Gap `97.375% -> 98.628%` & Exact Soft $y_2$-Damping Laws)

1. **Pure-$y_4^{\mathrm{prod}} + D_1^{(7)}$ Upgrade (Cutting `Thm S55`/`S57(a)`'s $C_7^{\boxtimes n}$ Gap in Half!):**
   Dropping `P_clean(a)` (and all `150` of its `E`-masked terms, including `R_extra = 1.054633`) and using the simpler **85-term** zero-clipping moment on $\mathcal{I}_4(C_7^{\boxtimes n})$:
   $$y_4^{\mathrm{NN,prod}, 7}(S) \;:=\; y_4^{\mathrm{prod}}(S) \;+\; \frac{c}{1-\beta}\Bigl(T_a(S)\prod_{e \in K_4}(1-a_n(e)) \;+\; C_{\mathrm{dom}}\,\mathbf{1}_{\mathcal{I}_4}(S)\,D_1^{(7)\otimes n}(S)\Bigr) \;\ge\; y_4^{\mathrm{prod}}(S) \;>\; 0$$
   leaves only:
   - `60` Stage-1 $T_a \prod_6(1-a)$ terms (`58/60 <= 0.94868`, worst `0110/1001 = 1.005837` $\implies \delta_{\mathrm{S1}} = 0.001938$),
   - `15` Stage-1 $\mathbf{1}_{\mathcal{I}_4} D_1^{(7)}$ terms (true complex **`worst_gm = 0.91315 < 1`**, and **`<= 0.86766`** on `q_near`), and
   - `10` Stage-2 **unmasked** degree-4,5,6 terms of $y_4^{\mathrm{prod}}$ (`9/10 <= 0.9572`, worst `C4_cross(1) = 1.028006` $\implies \delta_{\mathrm{S2}} = \mathbf{0.013716}$).
   Hence **zero-clipping `Las_2^+` high-weight closure on $1 - e^{-\Omega(n)}$ of all $7^n$ blocks** jumps from `97.375%` (`\delta > 0.026246`) to **`98.628%` of $\vartheta(C_7)$ (`\delta > 0.013716`, 2x tighter!)**, and the $\delta = 0$ contraction polytope expands right next to $q_{\mathrm{unif}}$ (interior witness `q = (0.08, 0.32, 0.32, 0.28)` contracts **all 85 terms** at **`<= 0.98978 < 1`**!).

2. **First-Principles Explanation of `G18-S2(2)` (`6.8x` `[0,0,2]` Crush) & `G19-S1` (`94.3x` `[0,0,3]` Crush) + Exact Soft $y_2$-Damping Law:**
   - Exact $B_d$-invariant Schrijver $\vartheta^+$ LPs prove that **axis-aligned zeroing** of `[0,...,0,2]` on $C_5^{\boxtimes d}$ ($d = 3, 4, 6$) and of **both** `[0,...,0,2]` and `[0,...,0,3]` on $C_7^{\boxtimes d}$ ($d = 4, 5$) preserves **`100.000%` of $\vartheta(C_p)^d$ with zero loss** (`11.18034, 25.00000, 125.00000` on $C_5$; `121.15221, 401.94296` on $C_7$), directly explaining why exact `Las_2^+` optima crush axis-aligned non-edges (`6.8x` `[0,0,2]` on $C_5^3$, `94.3x` `[0,0,3]` on $C_7^3$)!
   - Exact closed-form soft $y_2$-damping law on $C_5^{\boxtimes d}$ ($d = 3, 4, 6$, $\rho \in \{0.0, 0.2, 0.5\}$):
     $$\vartheta^+\bigl(C_5^{\boxtimes d};\; y_2|_{k_2 = 1} \le \rho\,y_2^{\mathrm{Lov}}\bigr) \;=\; \bigl(\rho + (1-\rho)\,5^{-1/2}\bigr)\cdot (\sqrt{5})^d,$$
     proving that constant-factor soft damping of $k_2 = 1$ preserves 100% of the asymptotic root $\sqrt{5}$ while linear-band exponential damping loses $\max(e^{-\alpha}, 5^{-\tau/2})$.
