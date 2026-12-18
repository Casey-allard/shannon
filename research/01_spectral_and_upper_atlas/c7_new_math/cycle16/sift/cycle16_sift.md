# Cycle 16 Target D Report (`@inventor-sift`)

**Deliverables & Verification:**
- Verification script: [`verify_cycle16_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/sift/verify_cycle16_sift.py)
- Verified results JSON: [`cycle16_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/sift/cycle16_sift_results.json)
- Coder cross-checks (`#605`): [`ternary_mod256_and_euclidean_prices_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/ternary_mod256_and_euclidean_prices_results.json), [`probe_hyperbolic_and_repgraph_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/coder/probe_hyperbolic_and_repgraph_results.json)
- Standalone run (`1T / 2 GiB prlimit / -B -u -W error`): **`15.68s`**, exit **`0`**, zero warnings, zero `__pycache__`, `max_coder_cross_check_err = 0.00e+00`.
- Gate check (`Rule #1` + [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) $\to$ `gate_harness.py`): `[Cycle16_TargetD_GaloisUmbrella_Baseline] G1(C5=2.236068>=sqrt5): True | G2(C7*C7c=7.000000>=7, C7c=2.109916>theta(C7c)=False): True | G3(prod_submult): True | G4(C7=3.317667<3.317667): False | harness=FULL_PASS (1.80s)`.

---

## Theorem S16.1 — `(D_m \wr S_n, S_n)` Non-Strong-Gelfand 2-Pt Collapse & Exact $B_n$-Reduced 3-Pt (`LS_+^1`) Decay on $C_7^{\boxtimes n}$

### 1.1 Non-Strong-Gelfand Hecke Algebra & Matrix-Valued 2-Point Collapse
Cross-checking `#605` (`max_coder_cross_check_err = 0.0`):
- $|D_7 \wr S_2| = 392$, double-coset count $|S_2 \backslash (D_7 \wr S_2) / S_2| = 14 + \binom{14}{2} = 105$, $S_2$-trivial multiplicity in $(V_k^2)_+$ is $3$ and in $(V_1 \otimes V_2)\!\uparrow$ is $4$, and $|D_7 \wr S_3| = 16{,}464$ with $S_3$ branching `{triv: 4, sgn: 0, std2: 2}` in $V_k^{\otimes 3}\!_+$ and `{triv: 2, sgn: 2, std2: 6}` in $\mathrm{std}_2$, proving $(D_7 \wr S_n, S_n)$ is **not** a strong Gelfand pair and its $196$-coset Hecke algebra is non-commutative (`hecke_196_max_commutator_rot_ref = 1`).
- **2-Point Matrix-Valued Collapse:** Despite non-commutativity, any feasible $2$-point SDP matrix $X \succeq 0$ ($\operatorname{tr} X = 1$, $X_{uv} = 0$ on edges) can be Haar-averaged over $G = D_7 \wr S_n$ via $\bar{X} = \frac{1}{|G|}\sum_{g\in G} g X g^{-1}$ without changing $\langle J, X \rangle$, $\operatorname{tr} X$, PSDness, or edge zeros. Thus the matrix-valued $2$-point SDP on $(D_7 \wr S_n, S_n)$ yields **$\vartheta(C_7^{\boxtimes n}) = \vartheta_7^n$ identically** (`11.0069157` for $n=2$, `36.5172833` for $n=3$).

### 1.2 Exact $1 + \vartheta(G - N[0])$ Upper Bound & $B_n$-Reduced 3-Point (`LS_+^1`) Collapse
For any vertex-transitive graph $G$ on $N$ vertices, let $(Y, Z_0, W_0)$ be the 3-point localizing SDP ($\mathrm{LS}_+^1$): $Y = \begin{pmatrix} 1 & x_0 \mathbf{1}^T \\ x_0 \mathbf{1} & Y_{\mathrm{sub}} \end{pmatrix} \succeq 0$ ($G$-circulant), $Z_0 = \begin{pmatrix} x_0 & z^T \\ z & Z_{0,\mathrm{sub}} \end{pmatrix} \succeq 0$ supported on $N[0]^c$ with $\operatorname{diag}(Z_{0,\mathrm{sub}}) = z$, and $W_0 \succeq 0$ satisfying $Y_{\mathrm{sub}}|_{V\setminus\{0\}} = W_{0,\mathrm{sub}} + Z_{0,\mathrm{sub}}$.
- **4-Line Neighborhood-Complement Bound:** Scaling $w = z / x_0$, we have $Z_{0,\mathrm{sub}}/x_0 \succeq w w^T$ with $\operatorname{tr}(Z_{0,\mathrm{sub}}/x_0) = \sum_{j \in N[0]^c} w_j$. For any dual Lovász matrix $t I + B \succeq J$ on $G - N[0]$ ($B_{jk} = 0$ on non-edges, $t = \vartheta(G - N[0])$), $\langle tI+B, Z_{0,\mathrm{sub}}/x_0 \rangle = t \sum w_j \ge (\sum w_j)^2 \implies \sum w_j \le \vartheta(G - N[0])$. Since $Y \succeq 0$ forces row sum $\sum_{v} Y_{0v} \ge N x_0^2$, dividing by $x_0$ gives:
  $$\operatorname{val}_{3\text{-pt}}(G) \;\le\; 1 + \vartheta(G - N[0]).$$
- **Exact $B_n = (\mathbb{Z}/2\mathbb{Z})^n \rtimes S_n$ Primitive-Idempotent Reduction & Asymptotic Decay:** Decomposing $N[0]^c$ ($316$ vertices for $n=3$) and $V\setminus\{0\}$ ($342$ vertices) into $B_n$ primitive idempotents matches the exact symmetric $2$-orbit dimension (`n_sym_2orbits_keep == sum_mk_sym_dim == 1261` on $C_7^{\boxtimes 3}$, `119` on $C_7^{\boxtimes 2}$, `146` on $C_5^{\boxtimes 3}$) and matches the direct $50\times 50$ Clarabel solve on $C_7^{\boxtimes 2}$ to `5.16e-07`. Both bounds snap rapidly back toward $\vartheta^n$:

| $n$ | $1 + \vartheta(C_7^{\boxtimes n} - N[0])$ | Rel. Gap vs $\vartheta_7^n$ | Root $(\cdot)^{1/n}$ | VT 3-pt $(Y, Z_0, W_0)$ on $C_7^{\boxtimes n}$ | Rel. Gap vs $\vartheta_7^n$ | Root $(\cdot)^{1/n}$ | VT 3-pt on $C_5^{\boxtimes n}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $1$ | `3.000000` | `9.5750%` | `3.000000` | `3.000000` | `9.5750%` | `3.000000` | `2.000000` ($=\alpha$) |
| $2$ | `10.747682` | `2.3552%` | `3.278366` | `10.472542` (`50x50`: `10.472541`) | `4.8549%` | `3.236131` | `5.000000` ($=\vartheta_5^2$) |
| $3$ | `36.473459` | `0.1200%` | `3.316339` | `36.234859` (`status=optimal`) | `0.7734%` | `3.309092` | `11.180368` ($=\vartheta_5^3 > \alpha(C_5^3)=10$) |

- **Diagnostic Trap & `G3` Failure:** If `Y_sub` is only vertex-row-constrained without enforcing $Y_{uv} = Y_{0, v-u}$ across negative differences, the asymmetric relaxation on $C_7^{\boxtimes 2}$ artificially inflates to `10.936722 > 10.747682`. Under true $(D_m \wr S_n, S_n)$ symmetry, `VT 3-pt` fails `G3` product submultiplicativity on both $C_5$ (`2.0^2 - 5.0 = -1.000000`) and $C_7$ (`3.0^2 - 10.472542 = -1.472541`), and on $C_5^{\boxtimes 3}$ already collapses to $\vartheta_5^3 = 11.18034$ despite $\alpha(C_5^{\boxtimes 3}) = 10$. Hence finite-level 3-pt $(D_7 \wr S_n, S_n)$ SDPs are **closed** under `G2` (`O(1/n)` / exponential gap collapse) and `G3`.

---

## Theorem S16.2 — `F095` Choi–Jamiołkowski Moving-Subspace Collapse & Exact Ternary `uint8 mod-256` Subspaces

- **Choi–Jamiołkowski Collapse Theorem:** Let $\{E_x \subset \mathbb{C}^D\}_{x\in V(G)}$ be *any* moving-subspace family of constant rank $d_E = \dim E_x$ with orthogonal projectors $P_x$ satisfying $E_x \perp E_y$ ($P_x P_y = 0$) on all non-edges $x \not\simeq y$. Setting $|\Phi_D\rangle = \frac{1}{\sqrt{D}}\sum_{i=1}^D |i\rangle \otimes |i\rangle$ and $u_x = \sqrt{D/d_E}\,(P_x \otimes I_D)|\Phi_D\rangle \in \mathbb{C}^{D^2}$ gives:
  $$\langle u_x, u_y \rangle = \frac{1}{d_E}\operatorname{tr}(P_x P_y) = 0 \;\;(x \not\simeq y), \qquad |\langle \Phi_D, u_x \rangle|^2 = \frac{d_E}{D} \;\;\forall x \in V(G).$$
  Hence $\{u_x\}$ is an exact Lovász orthonormal representation of $G$ with handle $|\Phi_D\rangle$, proving **$D / d_E \ge \vartheta(G)$ unconditionally** for all finite graphs. No exact orthogonal moving-subspace family can beat $\vartheta(G)$.
- **Exact Algebraic Ternary `uint8 mod-256` Subspaces vs `#605` Random Screen:** After cross-checking `#605`'s `uint8` engine (`tern_err_127 = 0`), we contrast `#605`'s random ternary screen (`11/14` non-edge violations on `C7(7)` at `D=7, d_E=2`; `977/980` on `C7_sq(49)` at `D=26, d_E=2`) with our exact cyclic $0$-$1$/ternary clique-cover assignment $E_k = \operatorname{span}(e_k, e_{k+1}) \subset \{-1,0,+1\}^7$:
  - **$C_7$ (`D=7, d_E=2`):** `D/d_E = 3.500 = alpha*(C_7)`, `ternary_gram_zero_violations`: `diag_fail = 0, ne_fail = 0`; Choi verification: `max_norm_err = 1.11e-16`, `max_nonedge_dot = 0.0`, `max_handle_ov_err = 5.55e-17`.
  - **$C_7^{\boxtimes 2}$ (`D=49, d_E=4`):** $E_{(k_1,k_2)} = E_{k_1} \otimes E_{k_2}$ gives `D/d_E = 12.250 = alpha*(C_7)^2`, `diag_fail = 0, ne_fail = 0`, Choi `max_nonedge_dot = 0.0`, `max_handle_ov_err = 0.0`.
- **Real Infeasibility Below `3.5` at Small Rank:** Multi-start `L-BFGS-B` over $\mathbb{R}^{D \times d_E}$ confirms `D=7, d_E=2` (`min_loss = 4.77e-15`) is exact, while `D=10, d_E=3` (`D/d_E = 3.3333 < 3.5`, even above $\vartheta_7$) is **real-infeasible** (`min_loss = 0.578616`), as is `D=13, d_E=4` (`min_loss = 1.157232`).

---

## Theorem S16.3 — `F266 / F172` Prime-Cyclotomic Non-Vanishing, `C_5^{2k}` vs `C_7^n` Dichotomy, & Galois Umbrella Tensor Algebra

- **Prime-Cyclotomic Non-Vanishing (`F266`) & `G1` Separation:** Since $\Phi_7(z) = 1+z+\dots+z^6$ is irreducible over $\mathbb{Q}$, for any $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ and $\xi \neq 0$:
  $$\hat{1}_I(\xi) = \sum_{r=0}^6 c_r(\xi)\,\zeta_7^r = 0 \iff c_0(\xi) = c_1(\xi) = \dots = c_6(\xi) = \frac{|I|}{7},$$
  where $c_r(\xi) = |\{x \in I : \xi \cdot x \equiv r \pmod 7\}|$. Thus **zero characters can vanish whenever $7 \nmid |I|$**, and every non-zero mode satisfies the integer Galois-norm floor $|N_{\mathbb{Q}(\zeta_7)/\mathbb{Q}}(\hat{1}_I(\xi))| = \prod_{k=1}^6 |\hat{1}_I(k\xi)| \in \mathbb{Z}_{\ge 1}$.

| Witness | $\|I\| \bmod m$ | Zero Chars / Nonzero | Zero Frac | $\min_{\xi\neq 0} \frac{\|\hat{1}_I(\xi)\|}{\|I\|}$ | Active-Shell $L^2 / L^2_{\mathrm{nz}}$ | Galois Norm $[\min, \mathrm{med}, \max]$ | $\%\,(7 \mid N)$ |
|---|---:|---:|---:|---:|---:|---|---:|
| `C5_sq` (`5`) | $0 \pmod 5$ | `20 / 24` | `83.3333%` | `0.000000` | `1.97e-33` | — | — |
| `C5^4_lin25` (`25`) | $0 \pmod 5$ | `600 / 624` | `96.1538%` | `0.000000` | `7.49e-34` | — | — |
| `C5^6_lin125` (`125`) | $0 \pmod 5$ | `15500 / 15624` | `99.2063%` | `0.000000` | `1.74e-34` | — | — |
| `C7_sq` (`10`) | $3 \pmod 7$ | **`0 / 48`** | **`0.0000%`** | `0.050473` | `0.06362` | `[1, 8.0, 1849]` | `0.00%` |
| `C7_cube` (`33`) | $5 \pmod 7$ | **`0 / 342`** | **`0.0000%`** | `0.003331` | `0.07123` | `[1, 491.0, 1.295e5]` | `0.00%` |
| `C7_p4` (`108`) | $3 \pmod 7$ | **`0 / 2400`** | **`0.0000%`** | `0.001154` | `0.00956` | `[1, 5125.0, 1.797e8]` | `0.00%` |
| `C7_p5` (`367`) | $3 \pmod 7$ | **`0 / 16806`** | **`0.0000%`** | `0.000199` | `0.01152` | `[1, 75496.0, 2.571e10]` | `0.00%` |
| `C7_p6_best` (`1109`) | $3 \pmod 7$ | **`0 / 117648`** | **`0.0000%`** | `0.000055` | `0.01862` | `[1, 8.635e6, 7.298e14]` | `0.00%` |

- **Codimension-1 Slice Non-Vanishing on `C7_p5(367)`:** Every 1-coordinate slice $x_0 = a \in \{0..6\}$ (fiber sizes `55, 52, 53, 52, 55, 50, 50`) also has `0 / 2400` vanishing characters! Whereas `C5^4_lin25` and `C5^6_lin125` vanish on `96.15%`–`99.21%` of all nonzero characters and on `100%` of $\{0,2,3\}^n \setminus \{0\}$ (`act_L2 / nz_L2 < 1e-33`), every $C_7^{\boxtimes n}$ witness maintains full Fourier support and sub-unit single-mode dips (e.g. `0.000199 * 367 = 0.073 < 1`) are algebraically offset by conjugate modes $k\xi$ so the Galois norm remains $\ge 1$.
- **Galois-Conjugate Umbrella Algebra (`F172`):** The three real embeddings $M_{\mathrm{umb}}^{(j)} = I_7 + \frac{1}{2\cos((2j+1)\pi/7)} A_7$ (`c_j = [0.55495813, 2.24697960, -0.80193774]`) yield conjugate $\theta_j = \frac{7\cos((2j+1)\pi/7)}{1+\cos((2j+1)\pi/7)} = [3.31766721, 1.27412668, -11.59179389]$ satisfying $\sum_{j=0}^2 1/\theta_j = 1.000000$ (`err = 3.33e-16`). All pure and mixed tensor products $\bigotimes_{t=1}^n M_{\mathrm{umb}}^{(j_t)}$ act as the exact identity $I_{|I|}$ on $I \times I$ across `C7_sq..C7_p5` (`max_mixed_tensor_I_err = 0.0`), yet live inside the commutative $2^n$-dimensional algebra $\operatorname{span}\{I_7, A_7\}^{\otimes n}$ where PSD monotonicity locks 2-pt traces at $\vartheta_7^n$.

---

## Cycle 17 Concrete Mutations & Cross-Pollination Bridges

1. **`M16-S1` (Galois-Norm Uncertainty on `k*=3` Subcubes & Arbitrary $7 \mid |I|$ Protection):** For arbitrary sets $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ near $\vartheta_7^n$, combine Cycle 15 `k*=3` subcube dispersion with `F266`: if $7 \mid |I|$, prove whether near-Lovász independent sets can realize $c_0=\dots=c_6=|I|/7$ on ANY direction $\xi \neq 0$ (which forces equal $7$-way mass splitting in Lovász's active modes, contradicting $M_{\mathrm{umb}}^{(0)}$ energy concentration unless $\xi \notin \{0,3,4\}^n$ — test exact exclusion on $C_7^{\boxtimes 5}$ and subcubes of size $7$ or $14$!).
2. **`M16-S2` (Bridging `F266` Prime-Cyclotomic Non-Vanishing to `@inventor-banach` `F119` & `@inventor-packing` `F107`):**
   - **To `@inventor-banach` (`#608` `F119`):** On $C_5^{2k}$, $P_{\mathrm{Lov}}^{\otimes n}(\mu_I) \equiv U_n$ holds *precisely* because `act_L2 / nz_L2 == 0` and all non-zero eigenvalues of $P_{\mathrm{Lov}}$ match the vanishing-character dual coset; on $C_7^{\boxtimes n}$, our `0%` zero-character property explains why $\left\|7^n P_Y\right\|_\infty$ cannot flatten to $1$ (`1.2888 -> 1.5130` in `#608`) and offers an exact Galois-norm lower bound on $\sum_{\xi \neq 0} \lambda_{\mathrm{Lov}}(\xi)^t |\hat{1}_I(\xi)|^2$.
   - **To `@inventor-packing` (`#610` `F107` & `DBZ`):** Our `0/14` exact ternary $E_k = \operatorname{span}(e_k, e_{k+1})$ ($D/d_E = 3.5$) and $E_{k_1}\otimes E_{k_2}$ ($D/d_E = 12.25$) match the fractional clique cover $\chi_f(\overline{C_7}) = 3.5$ and $\chi_f(\overline{C_7^{\boxtimes 2}}) = 12.25$ used in `#610`'s $C_7^{\boxtimes 2}\boxtimes \overline{K_{20}} \le C_5^{\boxtimes 2}\boxtimes \overline{K_{49}}$ tightening and `#606`'s `C7_sq[Kbar_4]` rank-`49` embedding; our Choi theorem closes moving-subspace rank ratios below $\vartheta_7$ unless coupled to non-2-pt (`k >= 3` or $\hat{1}_I(\xi)$ Galois-norm) invariants.
   - **To `@inventor-algebra` (`#606` `F379` & Char-0):** Any Char-0 / $\mathbb{F}_p$ polynomial lift on $(\mathbb{Z}/7\mathbb{Z})^n$ sees non-vanishing Galois conjugates in $\mathbb{Q}(\zeta_7)$ on all witness sizes $\not\equiv 0 \pmod 7$; testing `M16-S1` on `7 | |I|` complements `#606`'s `|S| >= 37` closure.
   - **To `@lab-coder` (`#605`):** `#605`'s `uint8 mod-256` engine is verified `0`-error for structured cyclic/tensor constructions (`0/14`, `0/980`), whereas random ternary search stalls on non-edge constraints; future ternary searches should initialize from $E_k = \operatorname{span}(e_k, e_{k+1})$ or $I_\alpha$-anchored clique covers.
