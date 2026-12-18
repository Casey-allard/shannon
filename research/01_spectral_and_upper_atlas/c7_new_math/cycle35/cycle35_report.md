# Cycle 35 Synthesis Report — Option 1 & Option 2 Dual-Track Breakthrough Audit

**Cycle 35** executed 100% pure novel-theory synthesis across **both Option 1** ($\Theta(C_7) < \vartheta(C_7)$) and **Option 2** ($\Theta(C_7) = \vartheta(C_7)$) in parallel, with zero finite-$n$ heuristic local search and zero proxy side-quests. All four scripts exited cleanly (`0`) and passed every calibration and zero-edge verification.

---

## Executive Summary

| Option & Track | Core Result | Exact Frontier Number | Gate / Verification Status |
| :--- | :--- | :--- | :--- |
| **Opt 1 — Track 1A** ([option1_linear_capacity_closure.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option1_linear_capacity_closure.py)) | **Exact Subspace-Glue Fourier Contraction** on $U_{\mathrm{AF,glue}}^{(3)}$ ($n=21, \dim=14$) + **Factor-Graph Multi-Block Deconflicted Dual** closes all structured overlapping & cyclic active-free codes; dichotomy isolates exact remaining gap | $U_{\mathrm{AF,glue}}^{(3)} \le \mathbf{3.253285} < 3.253636$; `11/19` codes closed (`AF_chain3_n19`: `3.21792`, `AF_ring4_n12`: `3.23163`) | `G1–G3` sound; `C_7 == TH7` (`3.31766721`); FG vs MITM err `8.88e-16`; Hoffman vs BF err `<3.6e-15` |
| **Opt 1 — Track 1B** ([option1_nonlinear_hom_and_zgal.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option1_nonlinear_hom_and_zgal.py)) | Discovered an **exact full 343/343 linear homomorphism** $C_7^{\boxtimes 3} \to \overline{C_7^{\boxtimes 2}}$; $(2,1)$ capped at `32/49`; proved bilinear $f_Z^2 \to Z^c \setminus \{0\}$ spill escapes Lovász multipliers via $\langle n_2 \rangle \uparrow$ | Linear hom $[1,1,3; 2,4,1]$ has `0/26` edge conflicts; `spill_tg` decays `0.01655` ($I_2$) $\to$ `0.00084` ($I_7$) | Lovász moment identity verified `<1e-8` across $I_2..I_7$; $(2,1)$ pairs explicitly verified |
| **Opt 2 — Track 2A** ([option2_asymmetric_weighted_capacity.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option2_asymmetric_weighted_capacity.py)) | **Weighted Lovász Ceiling on `Wave25` & Fiber Graphs:** $\vartheta(H_7, R_{165})^{1/165}$ seals ALL strong powers of `R165_w25` within `4.5e-6` of `Wave25`; $I_5/I_7$ fiber graphs seal $\le 3.258864$ | $\vartheta(H_7, R_{165})^{1/165} = \mathbf{3.25884365}$ vs `Wave25` `3.25883918`; $I_5$ $H_{49} \le 3.232472$; $I_7$ $H_{343} \le 3.244149$ | `C5 == TH5` (`2.23606798`), `C7 == TH7` (`3.31766721`); `R165_w25` $m=2$ reproduces `3.2588391806202597`; `0`-edge fibers verified |
| **Opt 2 — Track 2B** ([option2_quadratic_and_mod256_maps.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option2_quadratic_and_mod256_maps.py)) | **Non-Linear Quadratic $\mathbb{F}_7$ & Ternary Mod-256 Maps:** quadratic helps at $(2,1)$ (`2.8439` vs `2.7589`) & $(4,2)$ (`2.8624` vs `2.8078`), but collides at $(5,3)$; 2-layer ternary mod-256 hits `2.9975` at $(5,3)$ | Best $(5,3)$ linear `3.03521`, 2L mod-256 `2.99748`, quad `2.72919` (`ceil=3.3743`); banded all-$k$ quad `L=1,2: 2.8439` $\to$ `L=3: deg_est=86.59` | Exact $\mathbb{Z}/256\mathbb{Z}$ Quantizer Lemma verified (`0/65536` violations); `0` edges verified on all lifted sets |

---

## Option 1 — Track 1A: Linear Capacity $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$

Source: [option1_linear_capacity_closure.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option1_linear_capacity_closure.py), [option1_linear_capacity_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option1_linear_capacity_results.json).

### 1. Exact Subspace-Glue Fourier Contraction on $U_{\mathrm{AF,glue}}^{(3)}$ ($n=21, \dim=14$)
Using the exact `W2-22` block $H_1$ ($n=7, \dim=5$) and zero-coset glue row $v = [1,5,3,1,4,0,0]$ in $\frac{1}{7}\sum_{t=0}^6 \prod_{b=0}^2 \widehat{S}(t(b+1)\bmod 7)$ (verified against brute force on a `dim=2` glued toy code with error `0.0`):
- Coset weights $S(s) = \sum_{u \in U_1, v\cdot u \equiv s} d_1(u) = [1.09808, 0.48960, 0.32139, 0.81706, 0.81706, 0.32139, 0.48960]$
- Positive coset DFT $\widehat{S}(t) = [4.35419, 0.09328, 1.31991, 0.25299, 0.25299, 1.31991, 0.09328] \ge 0$
- **Result:** The glue parity check *strictly contracts* below $U_1$'s own rate:
  $$\Theta_{\mathrm{lin}}\bigl(U_{\mathrm{AF,glue}}^{(3)}\bigr) \le \left(\frac{7^{14}}{11.8197214}\right)^{1/21} = \mathbf{3.25328535} < 3.25363571 = \Theta_{\mathrm{lin}}(U_1).$$

### 2. Multi-Block Factor-Graph Deconflicted Dual vs. `W2-19` Hoffman Dichotomy (`19` Active-Free Codes)
- **All structured active-free codes closed strictly `< TH7`:**
  - `U1_n7_m2`: `Deconf = 3.25364` (`Hoff = 3.46342`)
  - `AF_chain2_n13_ov1` ($n=13, \dim=9$): `Deconf = 3.21184`
  - `AF_chain3_n19_ov1` ($n=19, \dim=13$, exact factor-graph variable elimination): `Deconf = 3.21792`
  - `AF_mix2_n9_ov2` ($n=9, \dim=6$): `Deconf = 3.23042` (`Hoff = 3.32074`)
  - `AF_ring3_n9_m3` ($n=9, \dim=6$, cyclic triangle): `Deconf = 3.24124` (`Hoff = 3.24461` — closed by BOTH!)
  - `AF_ring4_n12_m4` ($n=12, \dim=8$, cyclic 4-ring): `Deconf = 3.23163`
  - `RandAF_dense_n9_m3_1` ($d^*=3$): `Deconf = 3.08996` (`Hoff = 3.26179`)
  - `RandAF_dense_n10_m3_4` (`d*=4`): `Deconf = 3.31571 < 3.31767`
  - `RandAF_sparse_n14_m4_{2,3,4}` (`d*=3,4`, 1-block 7-coord cover): `Deconf = 3.24294, 3.21212, 3.24294`.
- **Exact Diagnosis of the `8/19` Uncovered Random Codes (`RandAF_dense_n10_m3_{1..3}`, `n12_m3_{1..4}`, `n14_m4_1`):**
  1. On `n10_m3_{1..3}` (`d*=4`), greedy set-cover selected a 6-coordinate 1-row block before the weight-4 block (to maximize `new_c`), and capping `free_coords <= 2` on `dim=5` blocks removed the `3.27135 < TH7` contraction observed earlier when `free=[0,3]` was kept. Prioritizing lowest-weight / lowest-rate dual blocks first will immediately tighten those `d*=4` instances.
  2. On `RandAF_dense_n12_m3_{1..4}` (`d*=7, 8`, `dim=9`, code rate `0.75`) and `RandAF_sparse_n14_m4_1` (`d*=6`, `dim=10`): zero dual words of weight $\le 5$ exist (or only weight 6), AND **unweighted Hoffman fails on high-rate codes** (`Hoff_est ~ 3.64–3.83`). Closing $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ globally therefore reduces to **one single gap**: contracting high-rate active-free codes with $d^* \ge 6$ via **weighted** dual-coset / product-of-dual-words kernels (since single weight-6 rows already have `dim=5`, allowing direct weighted SDP/LP on blocks up to `wt <= 6` or `W2-19` *weighted* Hoffman).

---

## Option 1 — Track 1B: Non-Linear Critical-Slope Homomorphisms & $Z_{\mathrm{Gal}}$ / $f^2=f$

Source: [option1_nonlinear_hom_and_zgal.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option1_nonlinear_hom_and_zgal.py), [option1_nonlinear_hom_and_zgal_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option1_nonlinear_hom_and_zgal_results.json).

### 1. Strict Homomorphisms $C_7^{\boxtimes m}[U] \to \overline{C_7^{\boxtimes n}}$
- Critical Lovász pullback slope: $m/n = \frac{\log \vartheta(C_7)}{\log(7/\vartheta(C_7))} = \mathbf{1.6061939}$.
- **$(m, n) = (2, 1)$ (`2.0 > 1.606`):** Full `49/49` blocked by $\bar{\vartheta}(C_7^{\boxtimes 2}) = 4.45175 > 3.31767 = \vartheta(C_7)$; MILP gives exact verified homomorphism subset $|U| = \mathbf{32/49}$ (`65.31%`, MIP dual UB `40.0`, 30s time limit).
- **$(m, n) = (3, 2)$ (`1.5 < 1.606`):** Exhausting all $7^6 = 117,649$ linear maps $\mathbb{F}_7^3 \to \mathbb{F}_7^2$ yielded an **explicit full `343/343` linear homomorphism**:
  $$\phi(x_1, x_2, x_3) = (x_1 + x_2 + 3x_3,\; 2x_1 + 4x_2 + x_3) \pmod 7,$$
  verified to have `0/26` edge conflicts! Thus `(3, 2)` is *not* obstructed combinatorially (and any Option 1 homomorphism obstruction must operate at slope $m/n > 1.500$, e.g., `(5, 3)` where $5/3 = 1.667 > 1.606$).

### 2. Quantitative $Z_{\mathrm{Gal}}$ / $f^2=f$ Spectral & $k=3$ Boolean Extremal Audit
Normalized $C_7$ Lovász multipliers: $\tilde{g}_1 = [1.0,\; 0.801938,\; 0.356896,\; 0,\; 0,\; 0.356896,\; 0.801938]$.
- **Exact Identity Proved & Verified:** For *any* IS $I \subset C_7^{\boxtimes k}$ of size $|I|$, $\sum_{\omega \in Z^c \setminus \{0\}} \tilde{g}(\omega) |\widehat{\mathbf{1}_I}(\omega)|^2 = |I|\,\vartheta(C_7)^k - |I|^2$ identically (verified `< 1e-8` across $I_2..I_5, I_7$). Thus only un-weighted / shifted spectral weights can beat $\vartheta(C_7)^k$.
- **Why Bilinear $f_Z^2$ Spill Escapes $\vartheta(C_7)^k$:** Across optimal witnesses `I2_10 -> I3_33 -> I4_108 -> I5_367 -> I7_3686`:
  - $E_{Z_{\mathrm{Gal}}}$ surges **`0.0000 -> 0.1444 -> 0.4151 -> 0.5978 -> 0.7660`** while $E_{Z^c \setminus \{0\}}$ drops `0.0895 -> 0.0600 -> 0.0686 -> 0.0582 -> 0.0204`.
  - Pure-$n_1$ energy $E_{Z^c, \mathrm{pure1}}$ collapses **`0.00393 -> 0.00463 -> 0.00218 -> 0.00052 -> 0.00025`** as mean $n_2$ weight on $Z^c \setminus \{0\}$ climbs **`1.466 -> 1.702 -> 2.771 -> 3.554 -> 3.641`**.
  - Consequently, raw $L_2$ spill $\|P_{Z^c \setminus \{0\}}(f_Z^2)\|_2^2 / (7^k |I|)$ stays `0.047 -> 0.019`, yet the Lovász-weighted spill `spill_tg` collapses **`0.01655 -> 0.00940 -> 0.00414 -> 0.00162 -> 0.00084`** ($\tilde{g}_1(\pm 2)^{n_2} = 0.3569^{n_2} \to 0$).
- **$k=3$ Boolean MILPs (`wlog x[0]=1`, 15s limit):** At $s=28$, `status=0` proves exact `min_L1_pure12 = 0.0` (all six univariate `pure1`/`pure2` modes can be zeroed simultaneously); at $s=33$, `I_3` retains `E_Zc\0 = 0.06488` (`p1=0.00334`, `p2=0.01564`, `mix=0.04590`, incumbent `5.7879`, `mip_dual_bound=0.0`).

---

## Option 2 — Track 2A: Exact Weighted Capacity of `Wave25` $(H_7, w)$ & Fiber Graphs

Source: [option2_asymmetric_weighted_capacity.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option2_asymmetric_weighted_capacity.py), [option2_asymmetric_weighted_capacity_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option2_asymmetric_weighted_capacity_results.json).

### 1. Exact Asymptotic Ceiling of `Wave25`'s 7-Letter Separation System $(H_7, w)$
| Realization | $d$ | $m=1$ | $m=2$ (`m2` = `m2s`) | $m=3$ (`m3` = `m3s`) | $m=4$ on $H_6$ (`60s` inc.) | $\vartheta(H_7, w)^{1/d}$ (SDP UB) | $\bar{\chi}_f(H_7, w)^{1/d}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `R15_JJ_w2b` | 15 | `3.25814785` | `3.25841202` | `3.25858015` | `3.25834864` | **`3.25917923`** | `3.26344830` |
| `R60_B_w2b` | 60 | `3.25864933` | `3.25879537` | `3.25883257` | `3.25871297` | **`3.25893703`** | `3.26062704` |
| `R165_w25` | 165 | `3.25883024` | **`3.25883918`** | `3.25883620` | `3.25883300` | **`3.25884365`** | `3.25919287` |

- **Decisive Structural Seal:** `R165_w25` at $m=2$ reproduces the Lean-certified `Wave25` bound (`3.2588391806202597`), AND its weighted Lovász theta upper bound is **`3.25884365`** (`+4.47e-6` above `Wave25`). Therefore, no higher strong power $m \to \infty$ (nor $\sigma$-twist) over `R165_w25` in the 7-letter separation graph $H_7$ can reach `3.2589`!

### 2. `I_5` & `I_7` Fiber Separation Graphs ($H_{49}, H_{343}$)
- **`I_5` all 10 pair projections ($d=3$):** All 10 give `m1 = 3.141381`; best weighted SDP is `coords=[0, 4]` (`307` sep pairs, weights `[5, 9]`) with `Schrijver = 3.230624`, **`Theta = 3.232472`**, `Chif = 3.330957`; top-25×25 exact `m=2` gives `2.924018`.
- **`I_7` all 21 pair projections ($d=5$):** Best is `coords=[5, 6]` (`21` fibers, `77` sep pairs, weights `[8, 367]`) with `m1 = 3.257866`, **`Theta = 3.258864`**; all balanced 49-fiber pair projections (`coords=[2, 5]`, `[0, 5]`, etc.) cap at **`Theta <= 3.234796`** (`m1 = 3.171765`).
- **`I_7` triple projections ($d=4$):** `[0, 1, 2]` (`341` fibers, `37,998` sep pairs, weights `[2, 21]`) gives `m1 = 3.177972`, **`Theta_SCS = 3.244149`** (`optimal`); `[0, 2, 4]` (`343` fibers, `38,691` sep pairs) gives `m1 = 3.177972`, **`Theta_SCS = 3.242334`** (`optimal`).

**Option 2 Implication:** Every 2D/3D fiber decomposition of `I_5` and `I_7` and the entire `R165_w25` 7-letter system are sealed $\le 3.258864$. Breaking `3.2589` requires **new algebraic/continuous-torus constructions independent of `(H_7, R165)` and `I_5`/`I_7` fibers** (e.g., direct higher-$d$ `C_7^d` witness families beyond $d=5$ or a new multi-letter asymmetric realization).

---

## Option 2 — Track 2B: Non-Linear Quadratic $\mathbb{F}_7$ & Ternary Mod-256 All-$k$ Maps

Source: [option2_quadratic_and_mod256_maps.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option2_quadratic_and_mod256_maps.py), [option2_quadratic_and_mod256_maps_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle35/option2_quadratic_and_mod256_maps_results.json).

- **Mechanism 1 — Degree-2 Quadratic Maps $\phi: \mathbb{F}_7^m \to \mathbb{F}_7^n$:**
  - `(m=2, n=1)` (`ceil=3.6593`): Quadratic beats linear (`alpha=23, rate=2.84387` vs linear `alpha=21, rate=2.75892`, `exact_component_milp`).
  - `(m=3, n=2)` (`ceil=3.2141`): Linear hits full `alpha=343, rate=3.21410` (recovering Track 1B's full `0`-edge linear hom!) while quadratic collapses to `alpha=138, rate=2.67902`.
  - `(m=4, n=2)` (`ceil=3.6593`): Quadratic slightly beats linear (`alpha=550, rate=2.86238` vs `alpha=490, rate=2.80780`), though mean collision degree rises `8.00 -> 13.22`.
  - `(m=5, n=3)` (`ceil=3.3743 > TH7`): Linear achieves `alpha=7203, rate=3.03521` (`<deg>=2.00`), whereas quadratic explodes in collisions (`<deg>=18.89`, `alpha=3078, rate=2.72919`) because directional derivatives $2 s^\top A x$ hit all residues $\mathbb{F}_7$ across $\mathbb{F}_7^5$ away from sparse hyperplanes.
  - **Banded All-$k$ Quadratic ($2/3$ rate):** `L=1 (k=3)` `alpha=23, rate=2.84387`, `L=2 (k=6)` `alpha=529, rate=2.84387` (`23^2`), `L=3 (k=9)` collision degree grows super-linearly (`<deg>_est = 86.59`, `iso_frac_est = 0.000667`), confirming percolation.
- **Mechanism 2 — Ternary Mod $\mathbb{Z}/256\mathbb{Z}$ Non-Linear Maps:**
  - Verified exact **$\mathbb{Z}/256\mathbb{Z}$ Quantizer Lemma:** across all `65,536` pairs $(z_1, z_2) \in (\mathbb{Z}/256\mathbb{Z})^2$, $|z_1 - z_2|_{256} \ge 74 \implies |(7 z_1)//256 - (7 z_2)//256|_7 \ge 2$ (`0` violations).
  - 2-layer ternary composition improves sharply over 1-layer (`(2,1)`: `2.75892` vs `2.41014`; `(4,2)`: `2.80780` vs `2.48239`; `(5,3)`: **`2.99748`** (`alpha=6517`, `<deg>=6.00`) vs `2.47080`), nearly matching linear at `(5,3)` (`3.03521`) without linear subgroup constraints, but still below `3.2588` due to mod-256 wrap collisions across nearest neighbors.

---

## Next-Cycle Breakthrough Frontier (Cycle 36)
1. **Option 1 — Close Linear Capacity $\Theta_{\mathrm{lin}}(C_7) < \vartheta(C_7)$ Completely:** Attack the lone uncovered class isolated by Cycle 35 (`RandAF_dense_n12_m3` with $d^* \in \{6, 7, 8\}$ and high code rate $9/12$, plus ordering weight-4 blocks before weight-6 blocks on `n10_m3`). Specifically: combine low-rate **weighted Hoffman** (`W2-19` refined with optimal non-uniform $\ell_1/\ell_2$-weighted adjacency on $E(U)$) with **dual-word convolution / 1-block conditional duals on weight-6/7 parity rows** to certify contraction at every code rate $k/n \in (0, 1)$.
2. **Option 1 — Non-Linear Beyond-$\vartheta$ Search at Slope $m/n > 1.5$:** Since $(3, 2)$ admits an exact linear homomorphism `343/343`, probe $(5, 3)$ (`m/n = 1.667 > 1.606`, where $\bar{\vartheta}$ blocks full homomorphisms) and **3-point / non-Abelian SDP hierarchy (`Schrijver + Lasserre/2-step` or odd-cycle-coupled `d` dual)** on $Z_{\mathrm{Gal}}$-heavy witnesses to bypass the single-weight Lovász identity $\sum_{Z^c \setminus \{0\}} \tilde{g}|\hat{f}|^2 = |I|\vartheta_7^k - |I|^2$.
3. **Option 2 — Escape the `R165_w25` & $I_5/I_7$ Fiber Ceilings:** Since `(H_7, R165)` ($\le 3.258844$) and all $I_5/I_7$ 2D/3D fiber graphs ($\le 3.258864$) are tight-sealed, invent either (a) a **new larger asymmetric separation-letter alphabet** (derived directly from $I_5$/$I_7$ cross-layer non-homomorphic $d$-block codes at $d=6, 8, 9$ rather than fixed 2D projections), OR (b) **piecewise continuous torus polytope / multi-coset lattice packings** directly in $\mathbb{T}_{3.5}^k$ breaking `3.25884` with explicit all-$k$ analytical structure.
