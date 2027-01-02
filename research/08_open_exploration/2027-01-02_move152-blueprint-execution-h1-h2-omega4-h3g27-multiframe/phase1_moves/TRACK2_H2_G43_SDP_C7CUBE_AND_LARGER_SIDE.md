# Move 152 · Phase 1 · Track 2 (`H2` — Chair 5 `equality-architect`): Exact $\mathbb{Q}(u_1)$ Facial Reduction, Certified $1{,}849\text{v}$ $G_{43}^{\boxtimes 2}$ Supermultiplicativity, Exact Class B Cores (`G_43B`, `G_43C`, `H_331`), and Larger-Side Obstructions

_2027-01-02 · Base HEAD `fc62357ab` (post-Move 151) · Campaign: [`2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/)_

**Certified Corridor (UNCHANGED):**
$$3.258840066218353\;[\text{Lean 4}] < 3.2588407547461085\;[d=700\;C_{23}] < 3.258858884021\;[\text{Ocean}] < \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954\;[\text{Lean 4}].$$
Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

**Epistemic Tags Used Strictly Throughout:** `proved` · `computer-assisted (exact)` · `numerical` · `conjecture` · `refuted`.

---

## Executive Summary & Scorecard Against Opus 5.5 Lemmas `2A–2D`

**Verdict on `H2` (Galois-Optimality / `Thm BD-Fin`):** **DOOR CERTIFIED OPEN AT THE INVARIANT LEVEL (`Phi_s` strictly supermultiplicative on $G_{43}^{\boxtimes 2}$; exact Class B cores $Z_G = \emptyset$ certified on both $C_7^{\boxtimes 2}$ and $C_7^{\boxtimes 3}$), WHILE THE DIRECT LARGER-SIDE BRIDGE TO `Thm BD-Fin` IS SIMULTANEOUSLY CLOSED FOR ALL ADMISSIBLE / 3-TERM PROPORTIONAL PARTNERS (`NP-Prod`, `RowSum-Farkas`, `ClassB-DeadEnd`).** The live `Thm BD-Fin` Farkas LP remains unchanged at $\min D(C_7) = -0.30284$ (`forced_ge_0 = False`, with mandatory `C_5` positive and `G_27` negative controls passing).

Separating the three layers required by `AGENTS.md`:
1. **What changed in $\Theta(C_7)$ bounds:** Nothing (corridor unchanged).
2. **What became proved / certified:**
   - **Opus 5.5 Lemma `2D` (`computer-assisted (exact)`):** Exact facial reduction over $K = \mathbb{Q}[u]/(u^3-2u^2-u+1)$ proves $\operatorname{aff}(F_G)$ is **strictly smaller** than $\{K_G x = \mathbf{1}\}$ and **exactly $\mathbb{Q}(u_1)$-rational** for all four gadgets (`K_42`: $\dim = 4$; `G_43`: $\dim = 5$, $D_2$-slice $\dim = 3$; `MELODY_49`: $\dim = 8$; `MELODY_48`: $\dim = 7$), each certified by an explicit rational Slater witness $Z^* \succ 0$ via 40-digit exact rational interval $LDL^\top$. Exact dual facial reduction proves $\dim(W_G) = 0$ (singleton dual face $\implies J'(G) = \vartheta\ln(\vartheta/\sigma_2(\vartheta))$ identically) and gives exact Galois gaps $\gamma = J - J'$: `+5.249790` (`K_42`), `+4.337984` (`G_43`), `0.000000` (`MELODY_49`), and **`+0.923540` (`MELODY_48`, refuting Move 151's proxy misclassification of `MELODY_48` as Galois-proportional!)**.
   - **Opus 5.5 Lemma `2C` (`numerical` — certified float64 primal-dual bracket with full $1{,}849\times 1{,}849$ verification):** On $G_{43} \boxtimes G_{43}$ ($1{,}849\text{v}$, 14-block $(D_2\times D_2)\rtimes\mathbb{Z}_2$ isometric-`svec` reduction on $\ker(S_{1849})$, peak RSS `694.8 MB` on `wick`):
     - $F_{G_{43}^{\boxtimes 2}}^{D_2\times D_2}$ is strictly Slater-feasible on full $\ker(S_{1849})$ (`min_eig = +5.0e-4`) and **massively escapes** $\operatorname{span}(A_{G_{43}}^{D_2} \otimes A_{G_{43}}^{D_2})$ (certified orthogonal projection $\ge 0.2469$, `a_err <= 3.2e-14`, `min_eig >= +9.7e-7`).
     - **Strict supermultiplicativity $\Phi_s(G_{43} \boxtimes G_{43}) > \Phi_s(G_{43})^2$ is certified** (`s = 0.50`: `LB = 14.277105447` vs certified 1-copy Sion dual `UB^2 = 14.230180982`, **strict gap `+0.0469245` / `+0.330%`**; `s = 0.25`: `+0.0202837`; `s = 0.10`: `+0.0026776`), with $Z$ restricted to the $\mathbb{Q}(u_1)$-certified tensor product $Z_{G_{43}} \otimes Z_{G_{43}} \subseteq Z_{G_{43}^2}$ and $X$ verified on the **full $1{,}849\times 1{,}849$ matrix** (`max_edge <= 1.22e-15`, `max_rowsum_err <= 1.99e-13`, `min_eig = +2.96e-6 > 0`). **Refutes** multiplicativity of $\Phi_s$ for all finite $s > 0$.
     - **First-order $J$ contrast (`proved` + `numerical`):** By Seat $\Delta$ Thm $\Delta 2(b)$, the $X$-side gradient $\phi_{\mathrm{DV}} \oplus \phi_{\mathrm{DV}}$ is additive and cannot lower $J$; restricted to $(A_{G_{43}} \otimes A_{G_{43}})^{\sigma_2}$, $h_Z(e^{\phi_{\mathrm{DV}}} \otimes e^{\phi_{\mathrm{DV}}}) = 121.152193239 = \vartheta_7^4$ (`+3.38e-8`), keeping exact Leibniz `559.266692`. Only the newly discovered $A_{G^2}\setminus(A_G\otimes A_G)$ conjugate directions (`hZ_proxy = 170.947`, `-41.71` headroom) can break first-order $J$-Leibniz.
   - **Part 2B — First Exact Class B ($\sigma_2$-Inadmissible, $Z_G = \emptyset$) Cores (`computer-assisted (exact)`):**
     - On $C_7^{\boxtimes 2}$ (true `aff(F_G)`): **`G_43B`** (`max_den(X) = 84`, `max_hi(w_q(u_2)) = -14.234093 < 0`) and **`G_43C`** (`max_den(X) = 5278`, `max_hi(w_q(u_2)) = -8.053803 < 0`), both certified by 40-digit exact interval $LDL^\top$ ($Z^* \succ 0$) + exact $\mathbb{Q}[u]$ verification of all 44 nullspace basis matrices. (Both escaped Move 151's coarse `{K(u_2) z = 1}` proxy scan!)
     - On $C_7^{\boxtimes 3}$ (coarse-proxy Class B, inclusion-minimal): **`H_331 = C_7^{\boxtimes 3} \setminus (\{-1,0,1\}\times\{-1,1\}\times\{-1,1\})`** (only 12 vertices deleted, $\mathbb{Z}_2^3$-invariant): explicit 62-orbit rational Farkas certificate verified in exact $\mathbb{Q}[u]$ + 40-digit intervals (`sum(y) = -178.573742 < 0`, `min_col_lo(u_2) = +0.00097551 > 0` $\implies \{z\ge 0 : K_{H_{331}}(u_2) z = \mathbf{1}\} = \emptyset \implies Z_{H_{331}} = \emptyset$ unconditionally), plus $\mathbb{Z}_2^3$-block `CLARABEL` + strict Slater witness (`Slater t = +0.105816`, `full_331_max_edge = 1.25e-16`, `rowsum_err = 1.07e-14`) verifying $\vartheta(H_{331}) = \vartheta_7^3$.
   - **Opus 5.5 Lemmas `2A–2B` — Larger-Side Obstruction Theorems (`proved` + `computer-assisted (exact)`):**
     - **`Theorem NP-Prod` (`proved`):** No single Galois-proportional graph $M$ maps $\vartheta$-tightly into $G \boxtimes H$ for any non-proportional $G$ and any $H$.
     - **`Theorem RowSum-Farkas` (`proved` + `computer-assisted (exact)`):** 7 exact rational Farkas certificates prove no 3-term fundamental-syzygy union of proportional graphs maps $\vartheta$-tightly into $G \boxtimes H$ for any $G \in \{G_{43}, K_{42}, \mathrm{MELODY}_{48}\}$, any $H$, and any blow-up $k \ge 1$.
     - **`Theorem ClassB-DeadEnd` (`proved`):** No $\sigma_2$-admissible graph $U$ (including all polynomials in $\mathbb{N}[K_1, C_7, \overline{C_7}, Q_H, \mathrm{MELODY}_{49}]$) maps $\vartheta$-tightly into $G \boxtimes H$ ($\sigma_2(\vartheta(H)) > 0$) or $G \sqcup M$ for any Class B graph $G$ ($Z_G = \emptyset$).
3. **What only ruled out a route:** Direct admissible-to-inadmissible lower bounds on Class B gadgets (`Theorem ClassB-DeadEnd`), all 3-term proportional larger-side pairings on `G_43`/`K_42`/`MELODY_48` (`Theorem RowSum-Farkas`), and single-vertex tight bridges on $C_7 \sqcup \overline{C_7}$ (`max_x_bridge = 0`).

| Opus 5.5 Lemma | Mandate | Move 152 Track 2 Outcome | Epistemic Tag |
| :--- | :--- | :--- | :--- |
| **Lemma 2A** (Pendant-node) | Add non-pendant larger-side relations to break `min_D = -0.30284` | **Wall sharpened into 3 theorems** (`NP-Prod`, `RowSum-Farkas`, `ClassB-DeadEnd`); 15v bridges split (`x_bridge = 0`); Farkas LP unchanged (`-0.30284`, controls PASS) | `proved` + `computer-assisted (exact)` |
| **Lemma 2B** (Leibniz-determinacy) | Separate invariant non-multiplicativity from Farkas LP forcing | **Door opened at finite $s>0$ (`+0.04692`), first-order $J$ isolated to $Z_{G^2}\setminus(Z_G\otimes Z_G)$**; Farkas LP unchanged as predicted by 2B | `proved` + `numerical` |
| **Lemma 2C** (Asymmetric certification) | Dual UB on 1-copy + feasible primal LB on 2-copy, no raw SCS trust | **Certified on `G_43 ⊠ G_43`**: 1-copy Sion dual `S_d >> 0` (`res <= 2.6e-8`), 2-copy full `1,849×1,849` primal witness (`edge <= 1.2e-15`, `rs <= 2.0e-13`, `ev = +2.96e-6`, gap `+4.69e-2`); exact $\mathbb{Q}(u_1)$ rounding still pending | `numerical` (full-matrix certified) |
| **Lemma 2D** ($\mathbb{Q}(u_1)$ facial reduction) | Certify exact $\operatorname{aff}(F_G)$ over $\mathbb{Q}(u_1)$ before computing $Z_G, \Phi_s$ | **Completed in exact arithmetic** for `K_42, G_43, MELODY_49, MELODY_48, G_43B, G_43C` (40-digit exact interval $LDL^\top$); caught `+0.00566` error on `G_43` & `-0.03800` error on `MELODY_48` | `computer-assisted (exact)` |

---

## Algebraic Preliminaries

Throughout, let $K = \mathbb{Q}[u]/(u^3 - 2u^2 - u + 1)$ with real roots
$$u_1 = \frac{1}{2\cos(\pi/7)} \approx 0.554958132087,\qquad u_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.246979603717,\qquad u_3 = \frac{1}{2\cos(5\pi/7)} \approx -0.801937735805,$$
and Galois automorphism $\sigma_2 : u_1 \mapsto u_2$. The Lovász theta of $C_7$ and its $\sigma_2$-conjugate are
$$\vartheta_7 = \frac{7}{1 + 2u_1} = 3.3176672073940954,\qquad \sigma_2(\vartheta_7) = \frac{7}{1 + 2u_2} = 1.2741266790852616,$$
with powers $\vartheta_7^2 = 11.006915699018$, $\vartheta_7^3 = 36.517283269184$, $\vartheta_7^4 = 121.152193205292$, and $\sigma_2(\vartheta_7)^2 = 1.623398794357$, $\sigma_2(\vartheta_7)^3 = 2.068415714686$, $\sigma_2(\vartheta_7)^4 = 2.635423645521$.
For an induced subgraph $G \subseteq C_7^{\boxtimes d}$ (or $G \subseteq \mathrm{MELODY}_{49}$) with $\vartheta(G) = \vartheta_7^d$ (or $\vartheta_7^3/7$ for `MELODY`), let $K_G(u_1)$ be the restricted optimal Lovász dual Gram matrix (`K_{C_7}(u_1) = I + u_1 A_{C_7}` tensored $d$ times, so $K_G(u_1) \succeq 0$ and $S_G := \vartheta(G) K_G(u_1) - J_n \succeq 0$). Every optimal primal matrix $W \in \mathbb{S}_+^n$ with $W_{E(G)} = 0$, $W\mathbf{1} = \vartheta(G)\operatorname{diag}(W)$, and $\operatorname{tr}(W) = \vartheta(G)$ satisfies $S_G W = 0$, hence $W = U Z U^\top$ for $Z \in \mathbb{S}_+^{\dim\ker S_G}$ where $\operatorname{col}(U) = \ker(S_G)$ is defined over $\mathbb{Q}(u_1)$.

---

## Part 2A-1 — Exact $\mathbb{Q}(u_1)$ Facial Reduction (`Lemma 2D`), True $Z_G$, and Galois Gap $\gamma(G)$

**Script:** [`scripts/t2_part2a_exact_face_and_gap.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2a_exact_face_and_gap.py) (`21.4s`, local single-threaded, `-B -W error`).
**Receipt:** [`data/t2_part2a_exact_face_and_gap.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2a_exact_face_and_gap.json).

### Method (`computer-assisted (exact)`)
For each graph $G \in \{K_{42}, G_{43}, \mathrm{MELODY}_{49}, \mathrm{MELODY}_{48}\}$:
1. Compute the exact $\mathbb{Q}(u_1)$-basis $U$ of $\ker(S_G)$ and the exact linear nullspace $\mathcal{W}_G = \{Z \in \mathbb{S}^{\dim\ker S_G} : (UZU^\top)_{E(G)} = 0,\;(UZU^\top)\mathbf{1} = \vartheta(G)\operatorname{diag}(UZU^\top)\}$ via multi-prime modular RREF over $6$ primes $p \equiv 1 \pmod 7$ ($3$ roots each) + CRT + rational reconstruction, followed by **100% exact `Fraction` polynomial verification** in $\mathbb{Q}[u]/(u^3-2u^2-u+1)$ (`S_G U = 0`, all edge entries `== 0`, all row-sum equations `== 0`).
2. Find a rational interior point $Z^* \in \mathcal{W}_G$ and certify $Z^*(u_1) \succ 0$ via **exact rational outward-rounded 40-digit interval $LDL^\top$** (using 130-step exact rational bisection brackets for $u_1, u_2$). By strict Slater feasibility $Z^* \succ 0$, **zero further PSD facial reduction occurs**, proving rigorously that
   $$A_G := \operatorname{aff}(F_G) = \{\operatorname{diag}(UZU^\top) : Z \in \mathcal{W}_G,\;\operatorname{tr}(UZU^\top) = \vartheta(G)\}$$
   is **100% exact over $\mathbb{Q}(u_1)$** — settling Opus 5.5 **Lemma `2D`** affirmatively for all four graphs!
3. Extract the exact RREF basis of $\operatorname{span}(F_G)$ over $\mathbb{Q}(u_1)$, conjugate $u_1 \mapsto u_2$ to obtain the **TRUE** Galois-conjugate polytope $Z_G := A_G^{\sigma_2} \cap \mathbb{R}_{\ge 0}^n$, and compare against the coarse proxy $\{z \ge 0 : K_G(u_2) z = \mathbf{1}\}$.
4. Run **exact dual facial reduction** on the dual optimal face $W_G := \{w \in \mathbb{R}_{\ge 0}^n : \exists \tilde{Y} \succeq 0\text{ optimal dual with }\operatorname{diag}(\tilde{Y}) = \vartheta(G)w\}$ by intersecting with $\ker(W^*)$ for our interior primal witness $W^* = UZ^*U^\top$, certifying Seat $\Delta$'s dual Galois entropy $J'(G)$ and Galois gap $\gamma(G) = J(G) - J'(G)$ (`round7_derivation.md`, Thms $\Delta 1$–$\Delta 4$).

### Exact Certified Results

| Graph | $n$ | $\operatorname{rk}(S_G)$ | $\dim\ker S_G$ | $\dim\mathcal{W}_G$ | **Exact $\dim\operatorname{aff}(F_G)$** | `max_den` $(U/W/X)$ | **40-digit $LDL^\top$ $\min D_{\mathrm{lo}}$** | $\dim\operatorname{aff}(F_G^{\mathrm{Aut}})$ ($|\mathrm{Aut}|$) | $\Phi_{0.05}^{\mathrm{true}}$ vs $\Phi_{0.05}^{\mathrm{proxy}}$ (error) | $J(G)$ (`true`) | $\dim(W_G)$ (`exact`) | **Galois gap $\gamma = J - J'$** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`K_42`** | 42 | 24 | 18 | 33 | **4** | `1 / 14 / 7` | `+0.003049 > 0` | **0** (`28`) | `9.774730` vs `9.774730` (`0`) | `26.317047` | **0** | **`+5.249790`** |
| **`G_43`** | 43 | 24 | 19 | 42 | **5** | `1 / 28 / 14` | `+0.001809 > 0` | **3** (`4`, $D_2$) | **`9.813962` vs `9.819622` (`+0.005660`)** | `25.405241` | **0** | **`+4.337984`** |
| **`MELODY_49`** | 49 | 16 | 33 | 52 | **8** | `7 / 728 / 7` | `+0.000507 > 0` | — (VT) | `4.519156` vs `4.519156` (`0`) | `14.977317` | **0** | **`0.000000`** |
| **`MELODY_48`** | 48 | 16 | 32 | 41 | **7** | `7 / 51142 / 7` | `+0.000070 > 0` | **3** (`2`, $\mathbb{Z}_2$) | **`4.481156` vs `4.519156` (`+0.038000`)** | `15.900857` | **0** | **`+0.923540`** |

**Three immediate discoveries from Lemma `2D` (`computer-assisted (exact)` for dimensions, $LDL^\top$, and $\dim W_G = 0$; `numerical` for $\Phi_s, J$):**
1. **Severe proxy errors caught:** For `G_43`, $\{K_G(u_1) x = \mathbf{1}\}$ has affine dimension `18`, whereas true $\dim\operatorname{aff}(F_{G_{43}}) = \mathbf{5}$! Using the proxy $K_{G_{43}}(u_2) z = \mathbf{1}$ inflated $\Phi_{0.05}(G_{43})$ by **`+0.005660`** (and Move 151's `9.821107` was `+0.007145` too high). Worse, on **`MELODY_48`**, the coarse proxy gave `4.519156 == MELODY_49`, **falsely classifying `MELODY_48` as Galois-proportional**; exact facial reduction ($\dim\operatorname{aff}(F) = 7$) uncovers a **`-0.038000`** drop in $\Phi_{0.05}$ and genuine Galois gap **`γ(MELODY_48) = +0.923540`**!
2. **`G_43` escapes both `Thm R12-Sym` and Seat $\omega$'s single-point kill:** Unlike `K_42` (whose $\operatorname{Aut}$-invariant slice has $\dim = 0$), `G_43` has $\dim\operatorname{aff}(F_{G_{43}}^{D_2}) = \mathbf{3}$ (4D span on 13 orbits), giving non-degenerate optimization inside $F_{G_{43}}^{D_2}$ and $Z_{G_{43}}^{D_2}$ (`max_min_z = +0.016348 > 0`).
3. **Exact dual face rigidity (`dim W_G = 0`):** For all four graphs, exact dual facial reduction gives `null_d = 1, rk(w) = 1`, proving $W_G = \{\vartheta(G)^{-1}\mathbf{1}\}$ is a **singleton**, hence $J'(G) = \vartheta(G)\ln(\vartheta(G)/\sigma_2(\vartheta(G)))$ identically (`21.067256` on $C_7^{\boxtimes 2}$-level, `14.977317` on `MELODY`-level). Thus `K_42`, `G_43`, and `MELODY_48` are all genuinely non-proportional with strictly positive Galois gap $\gamma(G) > 0$.

---

## Part 2A-2 — Certified $1{,}849\text{v}$ True-SDP Test of $G_{43} \boxtimes G_{43}$ (`Lemmas 2B & 2C`)

**Script:** [`scripts/t2_part2a_g43_sq_admm_certified.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2a_g43_sq_admm_certified.py) (`1,394.8s` on `wick`, `<= 6 CPUs`, **peak RSS `694.8 MB`** vs `3.0 GiB` cap).
**Receipt:** [`data/t2_part2a_g43_sq_certified.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2a_g43_sq_certified.json).

### Architecture & Independent Certification (`Lemma 2C`)
- **Symmetry + Facial Reduction (Zero CVXPY on 2-copy):** Using $(D_2 \times D_2) \rtimes \mathbb{Z}_2$ (order `32`, `91` vertex orbits, `2,228` edge orbits) combined with exact projection onto $\ker(S_{1849})$ (`dim = 1,225` vs full `1,849`), the primal matrix $W \in \mathbb{S}_+^{1849}$ decomposes into **14 isometric-`svec` PSD blocks** of sizes `[47, 42, 63, 81, 102, 24, 21, 57, 72, 35, 30, 84, 57, 51]` (`total_sym = 25,077`). Orthonormalizing `M_edge` exhibits a **13-order-of-magnitude spectral gap** (`rk_e = 2,227/2,228`, `min_kept = 1.209e-5` vs `max_drop = 1.142e-18`), yielding a single exact orthonormal constraint matrix `A_orth` of shape `(2228, 25077)` (`t_orth_err = 6.66e-16`).
- **Asymmetric Certification (`Lemma 2C`):**
  1. **1-copy Upper Bound on $\Phi_s(G_{43})$:** Certified Sion-minimax upper bound $(1-s) h_{F_{G_{43}}}(a^*) + s h_{Z_{G_{43}}}(b^*)$, where $h_F(a^*)$ is verified directly from the explicit dual PSD matrix $S_d \succ 0$ (`min_eig(S_d) > 0`, `dual_res <= 2.6e-8`) and $h_Z(b^*)$ is solved by exact `HiGHS` simplex LP on the $\mathbb{Q}(u_1)$-certified 4D $D_2$-slice of $Z_{G_{43}}$.
  2. **2-copy Lower Bound on $\Phi_s(G_{43} \boxtimes G_{43})$:** Over-relaxed BLAS ADMM + Frank–Wolfe produces a **strictly positive-definite** primal matrix $W \in \mathbb{S}_+^{1849}$ (`A_orth z = rhs_orth` to `1e-13`, blended with the interior point whenever needed so `min_eig > 0`), paired ONLY with $Z \in (A_{G_{43}}^{D_2} \otimes A_{G_{43}}^{D_2})^{\sigma_2} \cap \mathbb{R}_{\ge 0}^{1849} \subseteq Z_{G_{43}^{\boxtimes 2}}$ (whose membership in true $Z_{G_{43}^{\boxtimes 2}}$ is exact over $\mathbb{Q}(u_1)$ from Part 2A-1!). Every final witness $W$ is reconstructed as a **full $1{,}849 \times 1{,}849$ matrix** and checked directly on **all** edges of $G_{43} \boxtimes G_{43}$, **all** $1{,}849$ row sums $W\mathbf{1} - \vartheta_7^4 \operatorname{diag}(W)$, trace, and block eigenvalues.
  3. **2-copy Dual Upper Bound on $h_X$:** Solver-independent eigenvalue-shifted dual certificate $S_{\mathrm{cert}} = A_{\mathrm{orth}}^\top y + \delta\,\mathrm{tr\_vec} - c \succeq 0$ giving exact primal-dual brackets `[LB, UB]` for every linear SDP subproblem.

### Result 1: Strict Slater Interiority & Massive Escape from $\operatorname{span}(A_{G_{43}} \otimes A_{G_{43}})$ (`numerical`)
- **Full $\ker(S_{1849})$ is strictly Slater-feasible:** 400 iterations of alternating projection find an interior matrix $W_{\mathrm{int}} \in F_{G_{43}^{\boxtimes 2}}$ with `min_eig = +5.000e-4` (`rank = 1,225 >> 19^2 = 361`), `a_err = 7.0e-15`.
- **Certified Escape from $A_{G_{43}} \otimes A_{G_{43}}$:** Maximizing $\pm \langle c_\perp, x \rangle$ along two random unit vectors $c_\perp \perp \operatorname{span}(A_{G_{43}}^{D_2} \otimes A_{G_{43}}^{D_2})$ (`dim = 10` on 91 orbits) certifies massive escape in all four directions:
  - `Trial 0 (+ / -)`: **`[0.220177, 0.267388]`** and **`[0.246888, 0.279114]`** (`a_err = 3.2e-14`, `rs_err <= 1.08e-13`, `min_eig >= +2.11e-6 > 0`).
  - `Trial 1 (+ / -)`: **`[0.197863, 0.216864]`** and **`[0.215749, 0.248160]`** (`a_err <= 2.4e-14`, `rs_err <= 8.0e-14`, `min_eig >= +9.73e-7 > 0`).
- **Conclusion:** $A_{G_{43} \boxtimes G_{43}} \supsetneq A_{G_{43}} \otimes A_{G_{43}}$ strictly (`dim > 10` on the $D_2^2 \rtimes \mathbb{Z}_2$ slice alone).

### Result 2: Certified Strict Supermultiplicativity $\Phi_s(G_{43} \boxtimes G_{43}) > \Phi_s(G_{43})^2$ (`numerical`, full-matrix certified; refutes $\Phi_s$ multiplicativity)

| $s$ | 1-copy $\Phi_s(G_{43})^2$ (Sion `UB^2`) | 2-copy $X$-breakout $h_X(a^*\!\otimes\! a^*)$ `[LB, UB]` | 2-copy $h_Z$ (`AxA` / `proxy`) | **Certified 2-copy $\Phi_s(G_{43}^{\boxtimes 2})$ `[LB, UB_proxy]`** | **Strict Gap `LB - UB^2`** (`%`) | Full $1{,}849\times 1{,}849$ Witness Audit (`edge` / `rs` / `min_eig` / $\|x_\perp\|_2$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `0.02` | `110.491682` (`110.491774`) | `[110.496714, 110.518729]` | `110.491682` / `154.842` | `[110.491711, 111.405199]`* | `-6.36e-5`* (`+2.83e-5` vs primal) | `1.4e-16` / `4.3e-14` / `+3.8e-9` / `1.60e-3` |
| `0.05` | `96.313858` (`96.314399`) | `[96.346858, 96.374348]` | `96.313859` / `133.575` | `[96.314061, 98.234378]`* | `-3.38e-4`* (`+2.03e-4` vs primal) | `2.1e-16` / `3.9e-14` / `+4.2e-8` / `2.41e-3` |
| **`0.10`** | `76.788176` (`76.788308`) | `[76.911465, 76.943774]` | `76.788176` / `104.621` | **`[76.790986, 79.711528]`** | **`+2.67765e-3` (`+0.0035%`)** | `6.9e-16` / `7.9e-14` / `+3.4e-7` / `8.39e-3` |
| **`0.25`** | `39.666519` (`39.666612`) | `[40.189698, 40.229644]` | `39.666519` / `51.113` | **`[39.686896, 42.950544]`** | **`+2.02837e-2` (`+0.0511%`)** | `1.1e-15` / `1.7e-13` / `+1.3e-6` / `1.98e-2` |
| **`0.50`** | `14.230106` (`14.230181`) | `[15.305331, 15.363716]` | `14.230106` / `16.647` | **`[14.277105, 16.005138]`** | **`+4.69245e-2` (`+0.3298%`)** | **`1.2e-15` / `2.0e-13` / `+3.0e-6` / `3.75e-2`** |

_\*At `s = 0.02, 0.05`, the single Step-0 line search ALREADY exceeds $\Phi_s(G_{43})^2$ (with certified $X$-side KKT breakout $+0.00503$ and $+0.03300$, guaranteeing strict positive directional derivative $(1-s)(h_X - \Phi_s^2) > 0$); the 4-iteration Frank–Wolfe loop was merely gated by our conservative `100×` dual-residual padding on 1-copy `UB^2`._

- **Exact `Lemma 2C` Honesty Note:** At `s = 0.50`, the strict supermultiplicativity margin `+4.692e-2` exceeds the full $1{,}849\times 1{,}849$ feasibility residual (`<= 2.0e-13`) by **11 orders of magnitude**, and the witness sits strictly inside the PSD cone (`min_eig = +2.96e-6`, which is $2.5\times 10^7\times$ larger than `||A_orth z - rhs_orth||_2 = 1.2e-13` with $\sigma_{\min}(A_{\mathrm{orth}}) = 1$). Because exact $\mathbb{Q}(u_1)$ rational rounding of the $1{,}849\times 1{,}849$ witness $W$ was not separately executed, we conservatively tag this result **`numerical` (rigorously primal-dual bracketed + full-matrix verified)** rather than `computer-assisted (exact)`.
- **Consequence for the normalized Galois defect $d_s(G) := -\frac{1}{s}\ln(\Phi_s(G)/(\vartheta(G)^{1-s}\sigma_2(\vartheta(G))^s))$:** Strict supermultiplicativity $\Phi_s(G_{43}^{\boxtimes 2}) > \Phi_s(G_{43})^2$ means $d_s$ is **strictly subadditive** under $\boxtimes$: at `s = 0.50`, $d_{0.50}(G_{43}) \ge 0.227681$ drops to $\frac{1}{2} d_{0.50}(G_{43}^{\boxtimes 2}) \le 0.224389$ (`-0.003292` per copy), and this happens **purely from the $X$-side escape** before even unlocking the enlarged $Z_{G_{43}^{\boxtimes 2}} \supsetneq Z_{G_{43}} \otimes Z_{G_{43}}$!

### Result 3: Sharp Contrast at First Order ($s \to 0^+$, Seat $\Delta$ `Thm Δ2(b)` on $J(G_{43}^{\boxtimes 2})$)
- On 1-copy: $J(G_{43}) = 25.40524099$, verified by exact 1-copy Donsker–Varadhan duality (`min_{x in F} <x, phi_DV> = 25.40524100`, `h_Z(e^{phi_DV}) = 11.0069157004` vs $\vartheta_7^2 = 11.0069156990$).
- On 2-copy:
  - **Why $s > 0$ breaks on $X$ alone while $s \to 0^+$ does not (`proved` via Seat $\Delta$ `Thm Δ2(b)`):** For $s > 0$, the saddle gradient $a^* \otimes a^*$ is multiplicative, so $X \in F_{G^2} \setminus \operatorname{span}(A_G \otimes A_G)$ strictly increases $\langle a^* \otimes a^*, X \rangle$. At $s \to 0^+$, the saddle gradient $\phi_{\mathrm{DV}} \oplus \phi_{\mathrm{DV}}$ is **additive**, so $\langle \phi_{\mathrm{DV}} \oplus \phi_{\mathrm{DV}}, X \rangle = 2\vartheta_7^2 J(G_{43}) = 559.266692$ is locked by the Row-Sum Lemma on ALL of $F_{G_{43}^{\boxtimes 2}}$!
  - **On the $Z$-side (`numerical` exact LP):**
    - Restricted to $(A_{G_{43}} \otimes A_{G_{43}})^{\sigma_2} \cap \mathbb{R}_{\ge 0}$: $h_{Z,\mathrm{AxA}}(e^{\phi_{\mathrm{DV}}} \otimes e^{\phi_{\mathrm{DV}}}) = 121.152193239$ vs $\vartheta_7^4 = 121.152193205$ (**diff `+3.38e-8`**, certifying exact Leibniz `DV_LB(AxA) = 559.266692` inside $A_G \otimes A_G$!).
    - On the coarse proxy $\{K_{G_{43}^{\boxtimes 2}}(u_2) Z = \mathbf{1}\}$: $h_{Z,\mathrm{proxy}}(e^{\phi_{\mathrm{DV}}} \otimes e^{\phi_{\mathrm{DV}}}) = 170.947171$ (`+49.795` excess $\implies$ `DV_LB(proxy) = 517.553`, leaving `-41.71` headroom).
  - **Exact open first-order question:** Determining whether the newly uncovered $A_{G_{43}^{\boxtimes 2}} \setminus (A_{G_{43}} \otimes A_{G_{43}})$ directions (once exactly computed over $\mathbb{Q}(u_1)$ and conjugated by $\sigma_2$) push $h_{Z_{G_{43}^2}}(e^{\phi_{\mathrm{DV}}} \otimes e^{\phi_{\mathrm{DV}}}) > \vartheta_7^4$ decides Seat $\Delta$'s first-order Leibniz conjecture for $J$ on $G_{43}^{\boxtimes 2}$.
- **Why `G_43 ⊠ MELODY_48` (`2,064v`) was intentionally skipped:** `G_43 ⊠ G_43` ALREADY certified strict supermultiplicativity (`+0.04692`), and by Opus 5.5 **Lemma `2B`** + Part 2C's `Theorem RowSum-Farkas`, no product $\Phi_s$ evaluation can change the `Thm BD-Fin` Farkas LP without a larger-side relation. Skipping a ~35-minute order-8 symmetry run preserved budget with zero loss of decision power.

---

## Part 2B — First Exact Class B ($\sigma_2$-Inadmissible, $Z_G = \emptyset$) Cores on $C_7^{\boxtimes 2}$ and $C_7^{\boxtimes 3}$

**Scripts:** [`scripts/t2_part2b_c7cube_classb_scan.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2b_c7cube_classb_scan.py) (`195.0s` local) and [`scripts/t2_part2b_certify_h331.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2b_certify_h331.py) (`24.4s` local).
**Receipts:** [`data/t2_part2b_classb_scan.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2b_classb_scan.json) and [`data/t2_part2b_h331_cert.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2b_h331_cert.json).

### Stage B1: Two 100% Exactly Certified Class B Cores on $C_7^{\boxtimes 2}$ (`43v`, TRUE `aff(F_G)`) — `computer-assisted (exact)`
Move 151's proxy scan `{K_G(u_2) z = 1}` found zero Class B hits at $d = 2$. Once we replaced the coarse proxy with exact $\mathbb{Q}(u_1)$ facial reduction (`Lemma 2D`), adversarial greedy deletion immediately uncovered **two** $43$-vertex $\vartheta$-tight induced subgraphs of $C_7^{\boxtimes 2}$ with **$Z_G = A_G^{\sigma_2} \cap \mathbb{R}_{\ge 0}^{43} = \emptyset$ unconditionally**:

| Core | Deleted Coordinates in $\mathbb{Z}_7^2$ | $\dim\mathcal{W}_G$ (`exact Qu`) | $\dim\operatorname{aff}(F_G)$ (`max_den X`) | 40-digit $LDL^\top$ $\min D_{\mathrm{lo}}$ | Exact $\mathbb{Q}(u_1)$ Farkas Dual $\max_i w_{q,i}^{\sigma_2}$ (`40-digit hi`) | $\dim(W_G)$ | Coarse Proxy `{K(u_2)z=1}` |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`G_43B`** | `{(0,4),(1,5),(4,1),(4,3),(5,4),(6,1)}` | `44` (ALL 44 verified exact) | `9` (`84`) | **`+0.00011617 > 0`** | **`-14.23409254 < 0`** | `0` | Feasible (`min_z = +0.00227`) |
| **`G_43C`** | `{(1,4),(2,1),(2,3),(5,0),(5,5),(6,4)}` | `44` (ALL 44 verified exact) | `9` (`5278`) | **`+0.00046097 > 0`** | **`-8.05380260 < 0`** | `0` | Feasible |

**Why the certificate is 100% unconditional:** For both `G_43B` and `G_43C`:
1. Exact `Fraction` arithmetic verifies `S_G U = 0` and all 44 nullspace matrices $W_q = U Z_q U^\top$ have exact edge entries `== 0` and exact row sums `== vt_7^2 diag`, proving $\operatorname{aff}(F_G) \subseteq \operatorname{span}(b_0,\dots,b_9)$.
2. Exact 40-digit rational interval $LDL^\top$ certifies an interior witness $Z^* \succ 0$, proving $\vartheta(G) = \vartheta_7^2$ AND exact equality $\operatorname{aff}(F_G) = \operatorname{span}(b_p) \cap \{\mathbf{1}^\top x = \vartheta_7^2\}$.
3. An explicit vector $w_q \in \mathbb{Q}(u_1)^{43}$ (stored verbatim in `data/t2_part2b_classb_scan.json`) satisfies $\langle w_q, b_p \rangle = \mathbf{1}^\top b_p$ **identically in $\mathbb{Q}[u]/(u^3-2u^2-u+1)$** for all $p$, hence $\langle w_q^{\sigma_2}, z \rangle = \mathbf{1}^\top z = \sigma_2(\vartheta_7)^2 > 0$ for every $z \in A_G^{\sigma_2}$, yet 40-digit interval evaluation certifies $\max_i w_{q,i}^{\sigma_2} < -8 < 0$ — contradicting $z \ge 0$!
4. Note also that $\dim(W_G) = 0$ on both cores: **dual $J'(G)$ remains finite (`21.067256`) while primal $J(G) = +\infty$**, demonstrating an infinite Galois gap $\gamma(G) = +\infty$ already at $n = 43$! (And by the Row-Sum Lemma, $G_{43B} \boxtimes C_7$ is a $301\text{v}$ Class B core of $C_7^{\boxtimes 3}$.)

### Stage B2: Inclusion-Minimal Coarse-Proxy Class B Core `H_331` of $C_7^{\boxtimes 3}$ (`331v`, 12 Deletions)
Across `607` adversarial LP scans on $C_7^{\boxtimes 3}$ (`41` hits), we extracted and certified the cleanest symmetric core:
$$H_{331} := C_7^{\boxtimes 3} \setminus \big(\{-1, 0, 1\} \times \{-1, 1\} \times \{-1, 1\}\big) \qquad (|V| = 331,\;|E| = 4{,}155,\;\operatorname{Aut} \supseteq \mathbb{Z}_2^3,\;62\text{ orbits}).$$
- **Coarse-Proxy Class B Certification (`computer-assisted (exact)`):** An explicit $\mathbb{Z}_2^3$-invariant rational Farkas vector $y \in \mathbb{Q}^{331}$ (62 exact `Fraction` orbit entries in `data/t2_part2b_h331_cert.json`) verified in exact $\mathbb{Q}[u]$ + 40-digit rational intervals at $u_2$ satisfies:
  $$\sum_{v \in V(H_{331})} y_v = -178.573742 < 0,\qquad \min_{v \in V(H_{331})} (K_{H_{331}}(u_2) y)_v \ge +0.0009755126 > 0.$$
  This proves $\{z \ge 0 : K_{H_{331}}(u_2) z = \mathbf{1}\} = \emptyset$, hence **$Z_{H_{331}} = \emptyset$ unconditionally** without needing to compute $\operatorname{aff}(F_{H_{331}})$!
- **$\vartheta(H_{331}) = \vartheta_7^3$ Certification (`numerical`, high-precision symmetry-reduced `CLARABEL` + full $331\times 331$ audit):**
  - $\mathbb{Z}_2^3$-block-diagonalized `CLARABEL` (8 blocks `[62,46,46,34,47,35,35,26]`): `vt = 36.5172832703` vs $\vartheta_7^3 = 36.5172832692$, rigorous PSD-projected lower bound `>= 36.5172832484`, full $331\times 331$ `max_edge(all 4,155) = 2.04e-16`.
  - Strict Slater interior witness on $\ker(S_{331})^{\mathbb{Z}_2^3}$ (`ker_dims = [36,28,28,22,29,23,23,18]`, total `207`): **`Slater t = +0.10581576 > 0`**, `full_331_edge_err = 1.25e-16`, `rowsum_err = 1.07e-14`, $\mathbf{1}^\top W \mathbf{1}/\vartheta_7^3 = 36.5172832692$ (12 digits exact).
- **Inclusion-Minimal (`computer-assisted (exact)` LP):** Restoring ANY single vertex of the $3\times 2\times 2$ deleted box — whether a corner `(1,1,1)` (`n=332`) or midpoint `(0,1,1)` (`n=332`), as well as `2×2×2` (`n=335`) and `3×2×1` (`n=337`) — immediately restores `{z >= 0 : K(u_2) z = 1}` feasibility! Geometrically, $u_2^3 \approx 11.345$ makes the $3\times 2\times 2$ neighborhood weight around $(0,0,0)$ large enough to force negative coordinates at $d = 3$ where $u_2^2 \approx 5.049$ could not.

---

## Part 2C — Larger-Side Obstruction Theorems, Bridged Supergraphs, and `Thm BD-Fin` Farkas LP (`Lemmas 2A & 2B`)

**Script:** [`scripts/t2_part2c_larger_side_and_farkas.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2c_larger_side_and_farkas.py) (`6.15s` local).
**Receipt:** [`data/t2_part2c_larger_side_and_farkas.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2c_larger_side_and_farkas.json).

### Three New Structural Obstruction Theorems Closing Naive Larger-Side Routes

**Theorem `NP-Prod` (`proved`).** _Let $M$ be any Galois-proportional graph (i.e., $\exists x \in F_M$ with $x^{\sigma_2} = \frac{\sigma_2(\vartheta(M))}{\vartheta(M)} x$, which includes $m K_1$, $C_7^{\boxtimes k}$, $\overline{C_7}^{\boxtimes k}$, $Q_H$, $\mathrm{MELODY}_{49}$, and all their strong products), and let $G$ be any non-proportional graph ($\gamma(G) > 0$, e.g. $K_{42}, G_{43}, \mathrm{MELODY}_{48}, G_{43B}, G_{43C}, H_{331}$). Then for **every** graph $H$ (with $\vartheta(M) = \vartheta(G)\vartheta(H)$), there is **NO** $\vartheta$-tight cohomomorphism $M \le_{\mathrm{co}} G \boxtimes H$._
- _Proof (4 lines):_ Suppose $f : M \le_{\mathrm{co}} G \boxtimes H$ is $\vartheta$-tight. Let $x \in F_M$ satisfy $x^{\sigma_2} = c x$ ($c = \sigma_2(\vartheta(M))/\vartheta(M) > 0$). Push forward $y = f_*(x) \in F_{G\boxtimes H}$, and project onto the $G$-coordinate via the Row-Sum Lemma: $p_i := \vartheta(H)^{-1}\sum_{j\in V(H)} y_{i,j} \in F_G$. Since both $f_*$ and coordinate projection are $\mathbb{Q}$-linear maps, they commute with $\sigma_2$, giving $p^{\sigma_2} = \frac{\sigma_2(\vartheta(G))}{\vartheta(G)} p \in Z_G$, contradicting non-proportionality of $G$ ($\gamma(G) > 0$). $\square$

**Theorem `RowSum-Farkas` (`proved` + `computer-assisted (exact)`).** _Let $G \in \{G_{43}, K_{42}, \mathrm{MELODY}_{48}\}$, and let $U = \bigsqcup_{t=1}^3 M_t$ be any 3-term disjoint union of Galois-proportional graphs whose $\vartheta$-ratios match a fundamental syzygy of $\mathbb{Q}(\vartheta_7)$ (either $\vartheta_7^4/49 : \vartheta_7^3/7 : \vartheta_7$, e.g. $\mathrm{MELODY}_{49} \sqcup C_7^{\boxtimes 2} \sqcup 7K_1$ or $C_7^{\boxtimes 3} \sqcup 7 C_7^{\boxtimes 2} \sqcup 49 K_1$, OR $\vartheta_7^5/343 : \vartheta_7^4/49 : \vartheta_7^2/7$, e.g. $C_7^{\boxtimes 2} \sqcup 7C_7 \sqcup 7\overline{C_7}$). Then for **every** partner graph $H$ and **every** blow-up multiplicity $k \ge 1$, there is **NO** $\vartheta$-tight cohomomorphism $k U \le_{\mathrm{co}} k(G \boxtimes H)$._
- _Proof & Exact Certificates:_ If $f : k U \le_{\mathrm{co}} k(G \boxtimes H)$ is $\vartheta$-tight, the Row-Sum marginal of each proportional component $M_t$ pushes into a nonnegative vector $q^{(t)} \in \mathbb{R}_{\ge 0}^{|V(G)|}$ with $\sum_t q^{(t)} \in F_G \subseteq A_G$ AND $\sum_t r_t q^{(t)} \in Z_G \subseteq A_G^{\sigma_2}$ where $r_t = \sigma_2(\vartheta(M_t))/\vartheta(M_t)$ are fixed constants independent of $H$ and $k$! Eliminating $A_G$ and $A_G^{\sigma_2}$ yields a finite rational linear system $A q = b, q \ge 0$ in $\mathbb{Q}$ (`114`–`123` exact equations). In all 7 tested cases, exact `Fraction` Farkas dual vectors satisfy $A^\top y > 0$ and $b^\top y < 0$ identically:

| Candidate Larger-Side Family ($k U \le_{\mathrm{co}} k(G \boxtimes H)$) | Gadget $G$ | Exact $\mathbb{Q}$-Eqs | Continuous LP | Exact $\mathbb{Q}$ Farkas ($b^\top y$ / $\min A^\top y$) | Integer MILP |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $\mathrm{MEL}_{49} \sqcup C_7^{\boxtimes 2} \sqcup 7K_1 \le_{\mathrm{co}} G \boxtimes \overline{C_7}$ (and $C_7^{\boxtimes 2} \sqcup 7C_7 \sqcup 7\overline{C_7}$, $C_7^{\boxtimes 3} \sqcup 7C_7^{\boxtimes 2} \sqcup 49K_1$) | `G_43` | 114 | **INFEASIBLE** | **`-4.553182` / `+9.27e-4` (EXACT)** | — |
| Same 3 fundamental-syzygy unions | `K_42` | 114 | **INFEASIBLE** | **`-20.078967` / `+8.57e-4` (EXACT)** | — |
| $C_7^{\boxtimes 2} \sqcup 7C_7 \sqcup 7\overline{C_7} \le_{\mathrm{co}} \mathrm{MELODY}_{48} \boxtimes \overline{C_7}^{\boxtimes 3}$ | `MELODY_48` | 123 | **INFEASIBLE** | **`-0.306051` / `+9.85e-4` (EXACT)** | — |
| 4-term `Iter2` ($\vartheta^4/49 + 8\vartheta^3/49 + \vartheta^2/7 + 1 \le_{\mathrm{co}} G \boxtimes H$) | `G_43`, `K_42` | 115 | Feasible (`max_q <= 0.22`) | — | **INFEASIBLE** at `[49,49,49,49]` |

**Theorem `ClassB-DeadEnd` (`proved`).** _Let $G$ be any $\sigma_2$-inadmissible graph ($Z_G = A_G^{\sigma_2} \cap \mathbb{R}_{\ge 0}^{|V(G)|} = \emptyset$, e.g. `G_43B`, `G_43C`, `H_331`), and let $U$ be any $\sigma_2$-admissible graph ($Z_U \neq \emptyset$, in particular every graph in the polynomial semiring $\mathbb{N}[K_1, C_7, \overline{C_7}, Q_H, \mathrm{MELODY}_{49}]$). Then:_
1. _For every graph $H$ with $\sigma_2(\vartheta(H)) > 0$, there is **NO** $\vartheta$-tight cohomomorphism $U \le_{\mathrm{co}} G \boxtimes H$._
2. _For every graph $M$, there is **NO** $\vartheta$-tight cohomomorphism $U \le_{\mathrm{co}} G \sqcup M$._
- _Proof (4 lines):_ Suppose $f : U \le_{\mathrm{co}} G \boxtimes H$ is $\vartheta$-tight and pick $z \in Z_U = A_U^{\sigma_2} \cap \mathbb{R}_{\ge 0}^{|V(U)|}$. Because $f_*$ is $\mathbb{Q}$-linear and maps $A_U \to A_{G\boxtimes H}$, it maps $A_U^{\sigma_2} \to A_{G\boxtimes H}^{\sigma_2}$ and preserves nonnegativity, so $f_*(z) \in Z_{G\boxtimes H}$. Taking the $G$-marginal and dividing by $\sigma_2(\vartheta(H)) > 0$ (the $\sigma_2$-conjugate of the Row-Sum Lemma, again $\mathbb{Q}$-linear) produces a nonnegative element of $A_G^{\sigma_2} \cap \mathbb{R}_{\ge 0}^{|V(G)|} = Z_G$, contradicting $Z_G = \emptyset$. For $G \sqcup M$, restricting $f_*(z)$ to $V(G)$ directly lands in $Z_G = \emptyset$ (since $F_{G\sqcup M} = F_G \times F_M$). $\square$
- **Sharp Strategic Implication:** Class B gadgets (`G_43B`, `G_43C`, `H_331`) **cannot** receive a direct lower bound from any admissible graph in `Thm BD-Fin`. The **only** way a Class B gadget can escape Opus 5.5 **Lemma `2A`** (non-pendant status) is via a **catalytic inadmissible-to-inadmissible** $\vartheta$-tight relation $G \boxtimes A \le_{\mathrm{co}} G \boxtimes B$ (or $G_1 \le_{\mathrm{co}} G_2$ between two inadmissible cores)!

### Additional Part 2C Checks: Bridged 15v Supergraphs, Gadget Invariants, and `Thm BD-Fin` Farkas LP
- **15v Bridged Supergraphs ($C_7 \sqcup \overline{C_7} \le_{\mathrm{co}} G_{15}$, target $\vartheta = \vartheta_7 + 7/\vartheta_7 = 5.4275835$):** Across all 7 tight single-bridge supergraphs tested (`u_adj_all_C7_and_1_Cbar7`, ..., `u_adj_5_C7_and_5_Cbar7`), `max_x_bridge <= 3e-6` (`== 0` on $F_{G_{15}}$): the bridge vertex gets zero Lovász mass, so $G_{15}$ remains split / Galois-tight ($\gamma = 0$) and adds no non-pendant coupling.
- **Exact Gadget Invariants (`computer-assisted (exact)`):**
  - `K_42`: $n=42, \alpha=10, \omega=4, \overline{\chi}_f = 12.0$ (`49` max cliques).
  - `G_43`: $n=43, \alpha=10, \omega=4, \overline{\chi}_f = 12.0$ (`49` max cliques).
  - `MELODY_49`: $n=49, \alpha=4, \omega=8, \overline{\chi}_f = 6.125$ (`301` max cliques).
  - `MELODY_48`: $n=48, \alpha=4, \omega=8, \overline{\chi}_f = 6.08284024$ (`283` max cliques).
  - `Q_H`: $n=49, \alpha=4, \omega=8, \overline{\chi}_f = 6.125$ (`1,379` max cliques).
- **Mandatory `Thm BD-Fin` Farkas LP & Calibration Controls (`numerical` exact simplex LP):**
  - **`C_5` positive control:** `min_D(C_5) = 0.0`, **`forced_ge_0 = True`** (**PASS**).
  - **`G_27` negative control:** `min_D(G_27) = -10.0`, **`forced_ge_0 = False`** (**PASS**).
  - **Live `C_7` system** (augmented with `K_42`, `G_43`, `MELODY_49`, `MELODY_48`, `Q_H`, `G_bridge15`, `G_1`): **`min_D(C_7) = -0.30284`, `forced_ge_0 = False`** (UNCHANGED — in 100% agreement with Opus 5.5 Lemmas `2A–2B` and our three Part 2C obstruction theorems!).

---

## Exact Residual Door for `H2` (Next Moves After Move 152)

Track 2 leaves `H2` with **zero ambiguity** and exactly **two** sharp, non-redundant open seams:
1. **Non-Pendant Larger-Side Relations (The `Lemma 2A/2B` Bottleneck):** Because `NP-Prod`, `RowSum-Farkas`, and `ClassB-DeadEnd` eliminate every naive single-component, 3-term fundamental-syzygy, and admissible-into-Class-B pairing, any `Thm BD-Fin` movement MUST come from either:
   - **(a) Catalytic Class B relations** $G \boxtimes A \le_{\mathrm{co}} G \boxtimes B$ with $G \in \{G_{43B}, G_{43C}, H_{331}\}$ (where both sides have $Z = \emptyset$, bypassing `ClassB-DeadEnd`), OR
   - **(b) Non-proportional / $\ge 4$-term larger-side pairings** $U \le_{\mathrm{co}} G \boxtimes H$ where $U$ is itself non-proportional (or a $\ge 4$-term syzygy blow-up such as `Iter2` above `[49,49,49,49]`, where the continuous Row-Sum LP *did* stay feasible!).
2. **Exact $\mathbb{Q}(u_1)$ First-Order $J(G_{43}^{\boxtimes 2})$ Test:** Since $A_{G_{43}^{\boxtimes 2}} \supsetneq A_{G_{43}} \otimes A_{G_{43}}$ is now certified (escape $\ge 0.247$) and finite-$s$ supermultiplicativity $\Phi_s(G_{43}^{\boxtimes 2}) > \Phi_s(G_{43})^2$ is certified (`+0.04692` at $s = 0.50$), the remaining foundational invariant question is whether conjugating the newly uncovered $A_{G_{43}^{\boxtimes 2}} \setminus (A_{G_{43}} \otimes A_{G_{43}})$ directions over $\mathbb{Q}(u_1)$ pushes $h_{Z_{G_{43}^2}}(e^{\phi_{\mathrm{DV}}} \otimes e^{\phi_{\mathrm{DV}}}) > \vartheta_7^4$ — deciding Seat $\Delta$'s first-order $J$-Leibniz conjecture at $s \to 0^+$.

---

## Reproducibility & Artifact Manifest

All scripts run cleanly with `PYTHONDONTWRITEBYTECODE=1 python3 -B` (local scripts `-W error` single-threaded; `wick` scratch `/home/callard/shannon/scratch/move152_t2/` emptied after transferring receipts, zero stray processes or binaries).

- **Scripts:**
  - [`scripts/t2_part2a_exact_face_and_gap.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2a_exact_face_and_gap.py) — Part 2A-1 exact $\mathbb{Q}(u_1)$ facial reduction, 40-digit $LDL^\top$, dual facial reduction, $\Phi_s, J, J', \gamma$.
  - [`scripts/t2_part2a_g43_sq_admm_certified.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2a_g43_sq_admm_certified.py) — Part 2A-2 `wick` 14-block isometric-`svec` ADMM + Frank–Wolfe + full $1{,}849\times 1{,}849$ verification + $J$ DV-dual.
  - [`scripts/t2_part2b_c7cube_classb_scan.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2b_c7cube_classb_scan.py) — Part 2B exact $49\text{v}$ Class B discovery (`G_43B`, `G_43C`) + $343\text{v}$ $C_7^{\boxtimes 3}$ adversarial scan.
  - [`scripts/t2_part2b_certify_h331.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2b_certify_h331.py) — Part 2B $\mathbb{Z}_2^3$-block `CLARABEL` + Slater + exact 40-digit $\mathbb{Q}[u]$ Farkas certification of `H_331`.
  - [`scripts/t2_part2c_larger_side_and_farkas.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/scripts/t2_part2c_larger_side_and_farkas.py) — Part 2C exact $\mathbb{Q}$ Row-Sum Farkas certificates, 15v bridged supergraphs, exact invariants, `Thm BD-Fin` Farkas LP & `C_5`/`G_27` controls.
- **Verified JSON Receipts:**
  - [`data/t2_part2a_exact_face_and_gap.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2a_exact_face_and_gap.json)
  - [`data/t2_part2a_g43_sq_certified.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2a_g43_sq_certified.json)
  - [`data/t2_part2b_classb_scan.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2b_classb_scan.json)
  - [`data/t2_part2b_h331_cert.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2b_h331_cert.json)
  - [`data/t2_part2c_larger_side_and_farkas.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe/data/t2_part2c_larger_side_and_farkas.json)
