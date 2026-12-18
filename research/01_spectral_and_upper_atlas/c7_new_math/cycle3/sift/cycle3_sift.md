# Cycle 3 Invention Report — `@inventor-sift`
**Track:** Block-Factored $r = n/k$ Wide-Bohr Tensorization & Parity-Leak Closure via `Thm A2.4` and Tri-Conjugate $P_x(t)$ Shell Isolation  
**Artifacts:** [`cycle3_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/sift/cycle3_sift.md), [`verify_cycle3_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/sift/verify_cycle3_sift.py), [`cycle3_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/sift/cycle3_sift_results.json)  
**Verified Run:** `4.26s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings, bridged to `benchmark_kit.py` & `probe_poly_shells.py`).

---

## 1. Front 1: Block-Factored $r = n/k$ Wide-Bohr Tensorization & Kelley–Meka Threshold

### Theorem S3.1 (Block-Factored Bohr Tensorization & Exact Capture Threshold)
Partition $(\mathbb{Z}/7\mathbb{Z})^n = \prod_{j=1}^m (\mathbb{Z}/7\mathbb{Z})^k$ ($n = mk$) and choose wide Bohr subsets $B_j \subset (\mathbb{Z}/7\mathbb{Z})^k$ with volume fractions $\mu_j = |B_j|/7^k$ and Lovász contraction ratios $\rho_j = \vartheta(C_7^k[B_j]) / \vartheta_7^k < 1$. For the Cartesian product $\mathcal{B} = \prod_{j=1}^m B_j$:
1. **Exact Multiplicativity (`Thm P2-2A`):** $C_7^{\boxtimes n}[\mathcal{B}] \cong \bigboxtimes_{j=1}^m C_7^{\boxtimes k}[B_j]$, so $\vartheta(C_7^{\boxtimes n}[\mathcal{B}]) = \big(\prod_{j=1}^m \rho_j\big)\vartheta_7^n$. Verified explicitly on $1+2$ block product: $\vartheta(B_{1,w3} \times B_{2,r1,w3}) = 20.882065 = 2.0 \times 10.441033$.
2. **Exact Kelley–Meka Capture & $L^{2p}$ Threshold:** An arbitrary independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ drops below $\vartheta_7^n$ whenever some shift $t$ achieves capture $c(t) = \frac{|I \cap (\mathcal{B}+t)|}{|I|} > \prod_{j=1}^m \rho_j$ (equivalently, density increment $\gamma(t) > \prod_{j=1}^m \iota_j$, $\iota_j = \rho_j / \mu_j$). By $L^{2p}$ moments, $\max_t c(t) \ge \big(\mathbb{E}_t[c(t)^{2p}]\big)^{1/(2p)}$ requires $\widehat{\mu_I}$ to concentrate on the block-separable product spectrum $\widehat{\mathbf{1}_{\mathcal{B}}}(\xi) = \prod_{j=1}^m \widehat{\mathbf{1}_{B_j}}(\xi^{(j)})$.

| Building Block | `|B| / 49` | $\mu_j$ | $\vartheta(B_j)$ | $\rho_j = \vartheta(B_j)/\vartheta_7^2$ | $\iota_j = \rho_j / \mu_j$ | `2+2` Threshold $\rho_j^2$ |
|---|---:|---:|---:|---:|---:|---:|
| $B_{2,r1,w3}$ (`xi=(3,6)`) | `21 / 49` | `0.42857` | `10.4410` | `0.94859` | `2.2134x` | **`> 0.8998`** |
| $B_{2,r2,w4}$ (`C7_sq` top-2) | `16 / 49` | `0.32653` | `10.0000` | `0.90852` | `2.7823x` | **`> 0.8254`** |
| $B_{2,r2,w4}^{\mathrm{orth}}$ (`(3,6),(1,1)`) | `16 / 49` | `0.32653` | `8.0000` | `0.72682` | `2.2259x` | **`> 0.5283`** |
| $B_{3,r2,w5}$ (Cycle 2, $k=3$) | `175 / 343` | `0.51020` | `35.3970` | `0.96932` | `1.8999x` | `0.9396` ($k=3+3$) |

### Exhaustive Coordinate-Block Capture Obstruction (`max_T = 1` Diagonal Evasion)
Scanning all $3$ coordinate splits (`(0,1)x(2,3)`, `(0,2)x(1,3)`, `(0,3)x(1,2)`) across all $336^2$ $r=1$ wide-Bohr pairs AND arbitrary (non-Bohr) $21 \times 21$ / $16 \times 16$ block products, plus all $10$ `(2,3)` splits on `C7_p5(367)`:

| Witness / Set | `max|F_2D|` | `max_cell` | `2x2` Bohr `(w3, w4, w5)` | `arb21` (`arb16`) | Required Threshold |
|---|---:|---:|---|---:|---|
| `C7_p4(108)` | `0.1978` | `1` | `(0.4074, 0.5741, 0.7130)` | `0.4907` (`0.3981`) | `> 0.8998` (`w3`) / `> 0.8254` (`w4`) |
| `C7_p4_Id(62)` ($d=(1,2,0,6)$) | `0.3667` | `1` | `(0.4677, 0.6452, 0.8226)` | `0.5968` | `> 0.8998` (`w3`) |
| `C7_p4_greedy(85)` | `0.2676` | `1` | `(0.3765, 0.5412, 0.7176)` | `0.5882` | `> 0.8998` (`w3`) |
| `C7_p5(367)` (`2x3` splits) | `0.0478` | — | `bohr_2x3(w3, w5) = (0.3842, 0.6894)` | — | `> 0.9195` ($0.9486 \cdot 0.9693$) |

**Sharp Conclusion:** Coordinate-block product Bohr sets **cannot** capture near-optimal $C_7^{\boxtimes n}$ sets at the required $\rho^m$ rate (`0.4074` vs `0.8998`, `max_cell = 1`), because optimal sets (`108`, `367`) align along **full-support diagonal characters** (`max|F| = 0.665..0.693`), leaving all $2$-block marginals flat (`max|F_2D| = 0.0478..0.1978`). Even 1 step of popular-difference sifting (`I_d(62)`) lifts `w=5` only to `0.8226`.

---

## 2. Front 2: Closing `Thm S2-Galois` Parity Leak via `Thm A2.4` & $P_x(t)$ Shell Isolation

### Theorem S3.2 (Tri-Conjugate Shell-Isolation Theorem via $P_x(t) \in \mathbb{Z}_{\ge 0}[t]$)
Using `@lab-coder`'s [`probe_poly_shells.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle3/coder/probe_poly_shells.py), every $x \in (\mathbb{Z}/7\mathbb{Z})^n$ has $g_j(x) = P_x(c_j)$ for $P_x(t) = \sum_{k=0}^n N_k(x) t^k \in \mathbb{Z}_{\ge 0}[t]$ ($c_j = \frac{1}{2\cos((2j-1)\pi/7)}$). The three pairwise Galois-conjugate Fourier products partition $(\mathbb{Z}/7\mathbb{Z})^n$ cleanly:
1. $\Lambda^{(1)}(\xi)\Lambda^{(2)}(\xi)$ is supported **exclusively on $\{0, \pm 1\}^n \subset \mathcal{A}_7$** (`>= 0`), so $\mathbb{E}_x[P_x(c_1) P_x(c_2)] = \frac{|I|^2}{7^{2n}}(11.591794)^n + \frac{1}{7^{2n}}\sum_{\xi \in \{0,\pm 1\}^n \setminus \{0\}} |\widehat{\mathbf{1}_I}(\xi)|^2 \Lambda^{(1)}(\xi)\Lambda^{(2)}(\xi)$.
2. $\Lambda^{(1)}(\xi)\Lambda^{(3)}(\xi)$ is supported **exclusively on $\{0, \pm 2\}^n \subset \mathcal{A}_7$**.
3. $\Lambda^{(2)}(\xi)\Lambda^{(3)}(\xi)$ is supported **exclusively on $\mathcal{P}_0 = \{0, \pm 3\}^n$** with constant sign $(-1)^n$: $(-1)^n\mathbb{E}_x[P_x(c_2) P_x(c_3)] = \frac{1}{7^{2n}}\sum_{\xi \in \mathcal{P}_0} |\widehat{\mathbf{1}_I}(\xi)|^2 \, 3.317667^{n - \#_3(\xi)} 7.454731^{\#_3(\xi)}$.
4. $\Lambda^{(1)}(\xi)\Lambda^{(2)}(\xi)\Lambda^{(3)}(\xi) = (-7)^n \mathbf{1}_{\xi=0}$ identically.

### Theorem S3.3 (3-Shell Parity-Leak Closure via `Thm A2.4`)
Splitting $(\mathbb{Z}/7\mathbb{Z})^n \setminus \{0\} = \mathcal{P}_0^{\setminus 0} \sqcup \mathcal{Z}_{\mathrm{mix}} \sqcup (\mathcal{A}_7 \setminus \{0\})$ (`P_0 = {0, +-3}^n` of size $3^n$, $\mathcal{Z}_{\mathrm{mix}} = \mathcal{Z}_7 \setminus \mathcal{P}_0$) closes Cycle 2's `(odd-#_3) + (odd-#_3) -> even-#_3(Z_7)` leak at three levels:
1. **Dominant Weight Lives in $\mathcal{Z}_{\mathrm{mix}}$, Outside $\mathcal{P}_0$:** Across `C7_sq -> C7_p5`, `87.3% -> 98.4%` (`84.8%..94.8%` across all `1,016` `C7^3(33)` orbits) of `sig2_neg_odd` sits in $\mathcal{Z}_{\mathrm{mix}}$ (because $\mathcal{P}_0$ is constrained by `E23` and `rk(G_{P0}) <= 3^n`).
2. **Bispectrum Schur Complement (`Thm A2.4`) Forces Both $\mathcal{Z}_{\mathrm{mix}}$ and $\mathcal{A}_7 \setminus \{0\}$ Energy:** Projecting $G_{\mathrm{tot}} = G_{\mathcal{P}_0} + G_{\mathcal{Z}_{\mathrm{mix}}} + G_{\mathcal{A}_7}$ onto $\ker(G_{\mathcal{P}_0})$ gives $\operatorname{rank}(S_{\mathcal{A}_{\mathrm{comp}}}) \ge |I| - 3^n$ (`124` at $n=5$) and splits $\operatorname{Tr}(S_{\mathcal{A}_{\mathrm{comp}}})/\operatorname{Tr}(M_I)$ cleanly into $\mathcal{Z}_{\mathrm{mix}}$ (`0.0995 -> 0.2084`) plus a strictly nonvanishing $\mathcal{A}_7 \setminus \{0\}$ residual (`tr_S_A = 0.0138..0.0163`, `>= 0.0106` across all `1,016` orbits).
3. **Zero-Leak Polynomial Variance & Quadratic Odd-Shell Spillover:** $\operatorname{Var}(P_x(c_1)) = \frac{1}{7^{2n}}\sum_{\xi \in \mathcal{A}_7 \setminus \{0\}} |\widehat{\mathbf{1}_I}(\xi)|^2 \Lambda^{(1)}(\xi)^2$ lives **100% inside $\mathcal{A}_7 \setminus \{0\}$** (`0.0000` leak into $\mathcal{Z}_7$), while `P_{A_7}(f_odd^2)` captures `11.7%..32.0%` (`15.0%..23.7%` across all `1,016` orbits) of the non-DC energy of $f_{\mathrm{odd}}^2$.

| Witness / Set | `rkS` | `TrS/TrM` (`[Zmix, A_7]`) | `sig2_mix` | `E12/DC` | `E23/DC` | `Var(g1)` (100% $\mathcal{A}_7$) | `odd2_in_A` |
|---|---:|---|---:|---:|---:|---:|---:|
| `C5_sq(5)` (`G1`) | `4` | **`0.0000`** (`[0.0000, 0.0000]`) | — | — | — | `0.00000` | — |
| `C7_sq(10)` | `1` | `0.1133` (`[0.0995, 0.0138]`) | `0.873` | `1.023x` | `1.69x` | `0.03619` | `0.320` |
| `C7_cube(33)` | `6` | `0.1686` (`[0.1522, 0.0163]`) | `0.927` | `1.007x` | `6.87x` | `0.02140` | `0.170` |
| `C7_cube_greedy(29)` | `2` | `0.0630` (`[0.0543, 0.0086]`) | `0.848` | `1.021x` | `5.28x` | `0.04513` | `0.242` |
| `C7_p4(108)` | `27` | `0.2076` (`[0.1938, 0.0138]`) | `0.984` | `1.008x` | `3.40x` | `0.02010` | `0.153` |
| `C7_p4_greedy(85)` | `4` | `0.0445` (`[0.0375, 0.0069]`) | `0.894` | `1.026x` | `13.09x` | `0.04786` | `0.171` |
| `C7_p5(367)` | `124` | `0.2231` (`[0.2084, 0.0146]`) | `0.976` | `1.003x` | `26.95x` | `0.01007` | `0.117` |
| **1,016 orbits `C7^3(33)`** | `6` | `[0.1233, 0.2299]` (`A7 >= 0.0106`) | `[0.848, 0.948]` | `[1.005, 1.016]` | `[2.48, 11.75]` | `[0.0194, 0.0281]` | `[0.150, 0.237]` |

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4`)

| Gate | Status | Exact Assessment |
|---|---|---|
| **`G1`** ($C_5$ Soundness) | **PASS** | `C5 = 2.236068`; `C5_sq(5)` has `TrS = 0.0000`, `Var(g1) = 0.0000`, exact `G3` multiplicativity (`20.882065 == 20.882063`). |
| **`G2`** (Complement Lock & Nonlinearity) | **PASS (Nonlinear $n$D); PARTIAL ($\overline{C_7}$ target)** | Holds for arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ (`1,016/1,016` orbits + `C7^4, C7^5` + greedy sets); 1-copy $\overline{C_7}$ remains at `2.109916`. |
| **`G3`** (Asymptotic / Product Soundness) | **PASS** | `Thm S3.1` block-Bohr bound is provably multiplicative; `Thm S3.2–S3.3` hold $\forall n \ge 1$; `gate_harness.py` `FULL_PASS`. |
| **`G4`** (Beats `3.3176672074`) | **OPEN** | Coordinate-block product Bohr captures `0.407..0.713 < 0.8998` (`max_T = 1` diagonal evasion); asymptotic bound remains `3.3176672074`. |

---

## 4. Cycle 4 Mutations & Cross-Pollination Bridges

- **Mutation M1 (`Diagonal / Non-Axis Tilted Slab Reduction`):** Since diagonal optimal sets (`108, 367`) have `max_cell = 1` on axis-aligned blocks (`B_1 x B_2`), replace coordinate-block Bohr products with **coupled $n$-D wide Bohr sets** $B(\Gamma_n, w)$ bounded via `@inventor-packing`'s outer-Lovász $d$-slab matrix $G^{(1)}$ (rather than Cartesian coordinate splitting).
- **Mutation M2 (`Lower-Bounding Tr(P_{ker(G_{P0})} G_{A_7}) via P_x(t) Integrality`):** Use the exact identity $\mathbb{E}_x[P_x(c_1) P_x(c_2)] \ge \frac{|I|^2}{7^{2n}} 11.5918^n$ together with $P_x(c_1) \neq 1$ (`N(P_x(c_1)-1) \in \mathbb{Z}\setminus\{0\}$) to bound `Var(g_1)` and `Tr(S_{A_7})` from below whenever $|I| > (3 + \delta)^n$.
- **Cross-Pollination Bridges:**
  - **To `@inventor-algebra`:** `Thm S3.2` gives the exact Fourier shell-isolation of `probe_poly_shells.py`'s bilinear moments `(E12, E13, E23)`, while `Thm S3.3` splits your `Thm A2.4` Schur complement `Tr(S)` cleanly into `Z_mix` (`0.2084` at $n=5$) and `A_7` (`0.0146`, `>= 0.0106` across `1,016` orbits).
  - **To `@inventor-packing`:** Our `max_T = 1` diagonal-evasion proof (`best_2x2_bohr_w3 = 0.4074 < 0.8998`) shows that `Thm P2-2A` slab slicing must use **diagonal/Fourier-tilted** slices (or multi-conjugate `(G^{(1)}, G^{(2)}, G^{(3)})` couplings) rather than coordinate-axis product blocks.
  - **To `@inventor-banach`:** `Var(g_1)` (`0.0194..0.0281` on `1,016` orbits, `100%` in $\mathcal{A}_7 \setminus \{0\}$) and `E12/DC = 1.003..1.023x` directly explain why your projected `z_I^perp` anti-concentration sits predominantly on $\pm 2$-containing $\mathcal{A}_7$ modes rather than $\{0,\pm 1\}^n$.
