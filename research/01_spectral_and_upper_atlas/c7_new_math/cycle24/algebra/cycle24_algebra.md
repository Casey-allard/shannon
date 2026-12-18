# Cycle 24 Target A (`@inventor-algebra`): Fixed Spanning-Tree $H_0$-Tensor Spectrum (`M24-A1`) & Degree-4 Kronecker-Stable Quartic SOS (`M24-A2`)

- **Verifier:** [verify_cycle24_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/algebra/verify_cycle24_algebra.py) (`23.118s`, `1T`, `2 GiB prlimit`, `-B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- **Results JSON:** [cycle24_algebra_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/algebra/cycle24_algebra_results.json).
- **Plan / Probe Cross-Check:** [CYCLE24_PLAN.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/CYCLE24_PLAN.md) Target A, cross-checked against `@lab-coder` Probe 1 ([probe_p3_tensor_and_quartic_sos_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/coder/probe_p3_tensor_and_quartic_sos_results.json), `#708`).

---

## 1. Theorem A24.1 (`M24-A1`): Fixed Labeled Spanning-Tree $H_0$-Tensor Spectrum & `C_5` Prison-Break Litmus Test

### Theorem A24.1 (Exact $\boxtimes$-Multiplicativity & Unconditional `G1–G3` Chain)
Fix any connected labeled spanning graph $H_0$ on $[k]$ ($H_0 \in \{P_3 = (1\text{-}2\text{-}3),\, P_4 = (1\text{-}2\text{-}3\text{-}4),\, K_{1,3}\}$ — strictly distinct from Cycle 19's unordered $P_3$). Define $\mathcal{T}_{H_0}(G) \subset (\mathbb{C}^{V(G)})^{\otimes k}$ as all $k$-tensors $T$ with $T(x,\dots,x) = 1$ for all $x \in V(G)$ and $T(x_1,\dots,x_k) = 0$ whenever $\exists (a,b) \in E(H_0)$ with $x_a \not\simeq_G x_b$. Then:
1. **Exact $\boxtimes$-Multiplicativity:** $\mathcal{T}_{H_0}(G) \otimes \mathcal{T}_{H_0}(H) \subseteq \mathcal{T}_{H_0}(G \boxtimes H)$, because $(x_a, y_a) \not\simeq_{G \boxtimes H} (x_b, y_b)$ implies either $x_a \not\simeq_G x_b$ or $y_a \not\simeq_H y_b$, zeroing $T_G \otimes T_H$.
2. **Connected-Tree Diagonalization on Independent Sets:** For any independent set $I \subseteq V(G)$, connectivity of $H_0$ forces $x_1 = \dots = x_k$ across $I^{\times k}$, so $T|_{I^k} = \langle |I| \rangle_k$. By Strassen–CVZ spectral duality, **every** $T \in \mathcal{T}_{H_0}(G)$ and every $\theta \in \Delta_k$ satisfies
   $$
   \Theta(G) \;\le\; \widetilde{\operatorname{subrank}}(T) \;\le\; F_\theta(T) \;\le\; \rho_\theta\big((A_1 \otimes \dots \otimes A_k) T\big) \;\le\; \underline{R}(T) \;\le\; R(T),
   $$
   and $f_\Phi(G) := \inf_{T \in \mathcal{T}_{H_0}(G)} \Phi(T)$ satisfies `G1`, `G2` ($\ge \Theta(C_7 \boxtimes \overline{C_7}) \ge 7$), `G3`, and `Rule #1` for every spectral point $\Phi \in \mathcal{X}_k(\mathbb{C})$.
3. **Flattening-Rank & Clique-Cover Sandwich:** Because every $a \in [k]$ has an $H_0$-neighbor, restricting the mode-$a$ flattening to $(x_b = y \; \forall b \neq a)$ gives a valid 1-copy Haemers fitting matrix for $G$, forcing $\operatorname{rk}_j(T) \ge \operatorname{minrk}_{\mathbb{C}}(G)$ ($\forall j$) and $\underline{R}(T) \ge \operatorname{minrk}_{\mathbb{C}}(G^{\boxtimes n})^{1/n} \ge 3.5$ on $C_7$ (`Thm A23.1`). Conversely, any clique cover $\mathcal{C} = \{K_1,\dots,K_r\}$ yields $T_{\mathcal{C}} := \sum_{a=1}^r (\sum_{v \in K_a} m_v^{-1/k} e_v)^{\otimes k} \in \mathcal{T}_{H_0}(G)$ with tensor rank $R(T_{\mathcal{C}}) \le \overline{\chi}(G)$.

### Verified `C_5` Prison-Break Litmus Test (`T_{P_3}`, `P_4`, `K_{1,3}`)
- **Tighter Clique-Cover Witnesses $T_{\mathcal{C}}$ (strictly beating Probe 1 `#708`):**
  - `C5`: $R(T_{\mathcal{C}}) = F_{1/3}(T_{\mathcal{C}}) = \mathbf{3.000000}$ (vs Probe 1 `lovasz_M_ij_M_jk = 3.556892`, `adv_min = 4.989143`); explicit rank-3 $4$-tensors verified identically for $H_0 = P_4$ and $K_{1,3}$ (`< 1e-12`).
  - `C7`: $R(T_{\mathcal{C}}) = F_{1/3}(T_{\mathcal{C}}) = \mathbf{4.000000}$ (vs Probe 1 `5.590753`).
  - `C7_compl`: $R(T_{\mathcal{C}}) = F_{1/3}(T_{\mathcal{C}}) = \mathbf{3.000000}$ (vs Probe 1 `5.566490`).
- **Nullspace-Safe Sinkhorn & Circulant DFT Audit:**
  Restricting BFGOW scaling strictly to nonzero eigenmodes (`> 1e-10 * max`, step condition numbers clipped to $e^{[-8, 8]}$) accurately recovers `W_2 + <1>` (`2.865650` vs exact `2.889882`), `T_{<3>}(C5) = 3.000000`, and `T_lov(C5) = 3.556893 = 45^{1/3}` (ranks `[3, 5, 3]`, matching Probe 1 `3.556892`). Exhausting all $\binom{5}{3}\times\binom{5}{3} = 100$ circulant $3 \times 3$ DFT grids $(k_1, k_1+k_3, k_3) \bmod 5$ yields `min_circulant_dft_3x3 = 3.556893 > 3.0 > 2.5`.
- **Slice-Rank Lower Bounds (Strictly Beyond Flattening):**
  - `C5` $\operatorname{srank}(T) \ge 3$: both `srank = 2` mode partitions fail with exact obstruction error `{'01': 1.0, '02': 1.0}`.
  - `C7` $\operatorname{srank}(T) \ge 4$: all 4 unordered `srank = 3` mode partitions fail (`{'001': 1.000757, '012': 1.005521, '002': 1.007475, '011': 1.00611}`).
- **$W$-Type / Low-$F_\theta$ Core Embedding Obstructions (`< 3.0`):**
  Every tested `< 3.0` core fails to embed into $\mathcal{T}_{P_3}(C_5)$ over both $\mathbb{R}$ and $\mathbb{C}$:
  - `W2_plus_1_R = 0.500000`, `W2_plus_1_C = 0.500000`, `S_tight_R = 1.000000`, `S_tight_C = 1.000000`, `S_W4_R = 0.500000`, `S_5pt_R = 1.000000` (while `S_CW3` already has $F_{1/3} = 3.0$ and still fails embedding at `0.752360`). No 1-copy $T \in \mathcal{T}_{P_3}(C_5)$ breaks `2.5` or `3.0`.

---

## 2. Theorem A24.2 (`M24-A2`): Classification & Collapse of Degree-4 Quartic Kronecker-Stable SOS Certificates

For $P(x) = \sum_a (x^\top Q_a x)^2 = (x \otimes x)^\top M_4 (x \otimes x)$ (`M_4 in S_+^{N^2}`), exact Kronecker stability under $G \boxtimes H$ via $M_{4, G} \otimes M_{4, H}$ requires $(M_4)_{(i,j),(i,j)} = 1$ and $(M_4)_{(i,j),(k,l)} = 0$ on all non-edges of $G \boxtimes G$ (`(i != k and i !~ k) or (j != l and j !~ l)`), so that $P_{G^{\boxtimes n}}(\mathbf{1}_{I_n}) = |I_n|^2$ for all $n \ge 1$.

### Summary Table Across `C5, C7, C7_compl, Haemers27, C5_sq, C7_sq` (and Asymmetric Graphs)

| Method | $C_5$ | $C_7$ | $\overline{C_7}$ | $\mathrm{Haemers27}$ | $C_5^{\boxtimes 2}$ | $C_7^{\boxtimes 2}$ | `G1–G3` Verdict |
|---|---|---|---|---|---|---|---|
| $\vartheta(G)$ / `(x^T B_lov x)^2` | `2.236068` | `3.317667` | `2.109916` | `9.000000` | `5.000000` | `11.006916` | **`G1=T, G2=T, G3=T, G4=F`** |
| **`Q_kron_valid` (full $N^2\times N^2$ + `Sym^4` SOS)** | `2.236068` | `3.317667` | `2.109917` | — (`9.0` via `BM`) | — | — | Collapses to $\vartheta(G)$ (`diff <= 3.1e-7`) |
| **`BM_kron_quartic_LP` ($M_4 = \sum X_{ab} E_a\otimes E_b$)** | `2.236068` | `3.317667` | `2.109916` | `9.000000` | `5.000000` | `11.006916` | Collapses to $\vartheta(G)$ (`0.0` gap) |
| **`BM_quartic_PSD+NN` ($y^\top (X_{\mathrm{psd}}+X_{\mathrm{nn}}) y$)** | `2.000000` | `3.000000` | `2.000000` | `6.000000` | `5.000000` | `10.000000` | **FAILS `G1` & `G3`** (`alpha`, `2^2 < 5`) |
| `Q_pair_poly_SOS` (zero `(i,j)` non-edges) | `2.164781` | `3.344200` | `2.164782` | — | `I_5` fails | — | **FAILS `G1` (`< sqrt(5)`) & `G3`** (`305.82 < 625`) |
| `M4_PSD_indep` ($M_4 \succeq \lambda^{-1} J$, 1-copy caps) | `2.000000` | `3.000000` | `2.000000` | — | `I_5` fails | — | **FAILS `G1` & `G3`** (`41.15 > 25`) |
| `Q_pair_PSD` / `Biquad_SOS` (zero `(i,j)` non-edges) | `Infeasible` | `Infeasible` | `Infeasible` | — | — | — | $(M_4)_{(i,j),(i,j)}=0 < 1/\lambda$ |

### Exact Diagnoses
1. **Collapse of Kronecker-Valid Quartic SOS (`Q_kron_valid == BM_kron_quartic_LP == vartheta`):**
   Even when relaxing $M_4 \succeq \lambda^{-1} J_{N^2}$ to the weaker $\mathrm{Sym}^4(\mathbb{R}^N)$ polynomial SOS condition $\lambda (x \otimes x)^\top M_4 (x \otimes x) - (\mathbf{1}^\top x)^4 \in \Sigma^2$, `Q_kron_valid` matches $\vartheta(G)$ to $\le 6.1 \times 10^{-7}$ across `C5, C7, C7_compl, C5_chord (2.0), C7_chord (3.000001)`, and asymmetric irrational `Asym7_irr (3.196558)`, with `max |M_{4,C5} - B_lov^{\otimes 2}| = 1.2e-7` and `t_5^4 P_{C5_sq}(I_5) = 625.000145`. Across all 6 target graphs (`C5, C7, C7_compl, Haemers27, C5_sq, C7_sq`), `BM_kron_quartic_LP` also matches $\vartheta(G)$ identically.
2. **Four Explicit Non-Kronecker Failure Modes:**
   - `Q_pair_poly_SOS` (zeroing `(i, j)` non-edges instead of `(i, k)/(j, l)` non-edges) drops below $\sqrt{5}$ on `C5` (`2.164781`, `G1` fail) and fails `G3` on `C5_sq` $I_5$ (`P(I_5) = 13.925362 <= 25`, `t_5^4 P(I_5) = 305.817456 < 625`) because the $\mathrm{Sym}^2 \to \mathrm{Sym}^4$ monomial quotient does not tensorize.
   - `BM_quartic_PSD+NN` collapses to exact $\alpha(G)$ on all 6 graphs (`2, 3, 2, 6, 5, 10`), failing `G1` and `G3` (`2^2 = 4 < 5`).
   - `M4_PSD_indep` (`M_4 \succeq \lambda^{-1} J_{N^2}` with 1-copy independent-set caps) collapses to $\alpha(G)$ (`2, 3, 2`) and fails `I_5` on $C_5^{\boxtimes 2}$ (`P(I_5) = 41.146793 > 25`, `G3` fail).
   - `Q_pair_PSD` and biquadratic SOS (`(x^\top Q_a y)^2`) are `PrimalInfeasible` whenever non-edge pairs `(i, j)` are zeroed (`0 < 1/\lambda`).

---

## 3. Controls, `Rule #1`, Probe 1 Cross-Check & `gate_harness.py`

- **Linear & Nonlinear $C_5$ Witnesses (`Rule #1` + Alon 1998):**
  Verified `C5^4_lin25 (25)`, `C5^4_nonlin25 (25)`, `C5^6_lin125 (125)`, and `C5^6_nonlin125 (125)` satisfy `P_{Blov}(1_I) = |I|^2` (`625.0` at $n=4$, `15625.0` at $n=6$) and $\vartheta_5^{2n} P(\mathbf{1}_I) = |I|^4$ (`390625.0`, `244140625.0`), plus `Haemers27 = 9.0`, `K(7,3) = 15.0`.
- **Probe 1 (`#708`) Cross-Check:** `C5` `lovasz_M_ij_M_jk F_theta_lb = 3.556892` matches our `3.556893`, while our clique-cover witnesses `T_r3` (`C5=3.0, C7=4.0, C7_compl=3.0`) strictly tighten Probe 1 (`3.556892, 5.590753, 5.566490`).
- **Gate Harness (`gate_harness.py`):**
  `[Cycle24_TargetA_QuarticKronUmbrella] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.81s)`.

---

## 4. Cycle 25 Mutations & Cross-Pollination Bridge

- **Closure Verdict:**
  1. Fixed-tree $H_0$-tensors (`P_3, P_4, K_{1,3}`) over 1-copy $G$ cannot escape $\operatorname{minrk}_{\mathbb{C}}(G)$ in flattening/border/tensor/slice rank (`C5 srank >= 3`, `C7 srank >= 4`), and $\mathcal{T}_{P_3}(C_5)$ rejects `< 3.0` $W$-type cores over $\mathbb{R}$ and $\mathbb{C}$.
  2. Homogeneous degree-4 polynomial SOS certificates $P(x) = \sum_a (x^\top Q_a x)^2$ either collapse to $\vartheta(G)$ under Kronecker-valid `G x G` pair constraints or violate `G1`/`G3` under `Sym^4`/1-copy relaxations.
- **Cycle 25 Mutation 1 (Multi-Copy / $\overline{K_k}$-Fibered or Non-Additive Degree-4+6 Ideal Quotients outside Bilinear Rank):** Rather than 1-copy $T \in \mathcal{T}_{H_0}(G)$ or pair-zeroed quartic SOS, test **degree-6 ($S_3$-tensor) SOS** $P_6(x) = \sum_a (x^{\otimes 3} \cdot Q_a)^2$ on **3-wise non-edge** constraints of $G^{\boxtimes 3}$ *only* inside non-subspace-rank ideals (since `Thm A23.1` seals linear matrix blowups at `7/2`), checking if non-factorable 3-body correlations avoid both `Q_kron_valid = theta` and `Sym^6 -> Sym^2` collapse.
- **Cycle 25 Mutation 2 (Boolean / Cyclotomic $\mathbb{Z}[\zeta_7]$ Slice-Rank Bounds on `{2,5}^n`):** Couple Target A's polynomial/tensor machinery directly to Target D's surviving `{2,5}^n` (`0.75302^n`) cone (`Thm S24.1`): test Croot–Lev–Pach polynomial degree bounds on $\mathbb{Z}_7^n$ restricted to Boolean $\{0,1\}$ vectors whose Fourier support is concentrated in $\{0,2,5\}^n$.
- **Cross-Pollination Bridge:**
  - `-> Target B (@inventor-banach):` Our `BM_quartic_PSD+NN` (`PSD + N_r` on $y(x)$ collapsing to $\alpha(G)$ and failing `G3`) complements your `Thm B24.2` copositive obstruction: degree-4 `PSD + N` fails `G3` identically when lifted from vectors $x$ to `Sym^2` projectors $y(x)$ unless restricted to `DNN`/diagonal $\mathrm{BM\_kron}$ LP (`= vartheta`).
  - `-> Target C (@inventor-packing) & Target D (@inventor-sift):` With both Haemers (`Thm A23.1/A23.2`), $H_0$-tree tensors (`Thm A24.1`), and Kronecker-valid quartic SOS (`Thm A24.2`) sealed at $\ge \vartheta(G)$, the **only** surviving positive algebraic-analytic channel for Cycle 25 is Target D's Boolean realizability barrier on the sub-unit `{2,5}^n` Lovász cone coupled with Target C's Parseval $c_I(z) \in \mathbb{Z}_{\ge 0}$ integrality.
  - `-> @lab-coder:` `solve_quartic_kron_valid_sos`, `solve_bm_kron_quartic_lp`, and `sinkhorn_f_theta` (nullspace-safe) in [verify_cycle24_algebra.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle24/algebra/verify_cycle24_algebra.py) are verified cleanly (`23.118s`) and ready for Cycle 25 degree-6 / Boolean-ideal extensions.
