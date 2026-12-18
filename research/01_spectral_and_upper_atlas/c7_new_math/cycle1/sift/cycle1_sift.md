# Cycle 1 Invention Report — `@inventor-sift`
**Track:** Direct $n$-Dimensional Additive Combinatorics & Kelley–Meka High-Power ($L^{2k}$) Sifting on Arbitrary Nonlinear Independent Sets $I \subset (\mathbb{Z}/7\mathbb{Z})^n$  
**Artifacts:** [`cycle1_sift.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/sift/cycle1_sift.md), [`verify_cycle1_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/sift/verify_cycle1_sift.py), [`cycle1_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/sift/cycle1_sift_results.json)  
**Verified Run:** `3.06s` (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`, `2 GiB` `prlimit`, `-B -u -W error`, exit `0`, zero warnings).

---

## 0. Key Structural Discovery: Why $C_7^{\boxtimes n}$ Breaks $C_5^{\boxtimes 2m}$ Spectral Tiling

For any prime-cycle power $C_p^{\boxtimes n}$ ($p \in \{5, 7\}$) with forbidden difference box $N_1 = \{-1, 0, 1\}^n$, Lovász's optimal dual kernel $K_{\mathrm{Lov}} = p_{\mathrm{Lov}}^{\otimes n}$ supported on $N_1$ has $p_{\mathrm{Lov}}(0) = \vartheta_p / p$ and nonnegative DFT eigenvalues $\widehat{K_{\mathrm{Lov}}}(\xi) = (\vartheta_p/p)^n \Lambda(\xi) \ge 0$, where $\Lambda(\xi) = \prod_{j=1}^n \lambda_{\xi_j}(M_p)$ and $M_p = I + c_p A(C_p)$ ($c_p = \frac{1}{2\cos(\pi/p)}$).

Splitting $(\mathbb{Z}/p\mathbb{Z})^n$ into Lovász's **zero-eigenvalue shell** $\mathcal{Z}_p := \{\xi : \exists j,\, \xi_j \in \{\pm \frac{p-1}{2}\}\}$ and **positive active shell** $\mathcal{A}_p := (\mathbb{Z}/p\mathbb{Z})^n \setminus \mathcal{Z}_p$ exposes three sharp obstructions separating $C_7$ from both $C_5$ (`G1`) and $\overline{C_7}$ (`G2`):

1. **Sub-unit eigenvalue on $C_7$ (`0.753020 < 1`):**
   - On $C_5$: $\lambda_0(M_5) = \sqrt{5} \approx 2.2361$, $\lambda_{\pm 1}(M_5) = \frac{5-\sqrt{5}}{2} \approx 1.3820 > 1$, $\lambda_{\pm 2}(M_5) = 0$. Every active eigenvalue exceeds $1$.
   - On $\overline{C_7}$: $\lambda_0 = \vartheta_7 \approx 3.3177$, $\lambda_{\pm 3} = \frac{7-\vartheta_7}{2} \approx 1.8412 > 1$, $\lambda_{\pm 1, \pm 2} = 0$ ($\mathcal{A}(\overline{C_7}) = \{0, \pm 3\}^n$ of size $3^n$).
   - **On $C_7$:** $\lambda_0(M_7) = \frac{7}{\vartheta_7} \approx 2.1099$, $\lambda_{\pm 1}(M_7) \approx 1.6920$, **$\lambda_{\pm 2}(M_7) \approx 0.753020 < 1$**, $\lambda_{\pm 3}(M_7) = 0$ ($\mathcal{A}_7 = \{0, \pm 1, \pm 2\}^n$ of size $5^n$).
2. **Non-closure of $\mathcal{Z}_7 \cup \{0\}$:** On $C_5^{\boxtimes 2m}$, Shannon's optimal set $I_5^{\otimes m}$ is a subgroup whose dual $(I_5^{\otimes m})^\perp \subset \mathcal{Z}_5 \cup \{0\}$ is closed under addition; hence $100\%$ of its non-DC Fourier energy lies in $\mathcal{Z}_5$. On $C_7^{\boxtimes n}$, $\mathcal{Z}_7 \cup \{0\}$ contains no subgroup of size $\approx \vartheta_7^n$ and is not closed under addition ($\mathcal{Z}_7 + \mathcal{Z}_7$ hits $\mathcal{A}_7 \setminus \{0\}$).
3. **Algebraic shadow non-tiling ($c_7 + c_7^2 < 1$):** For the Lovász shadow $r_I(x) := (\mathbf{1}_I * M_p^{\otimes n})(x)$ ($r_I|_I = 1$, $\mathbb{E}_x[r_I] = |I|/\vartheta_p^n$), on $C_5^{\boxtimes 2m}$ the quadratic identity $c_5 + c_5^2 = 1$ yields $r_{I_5^{\otimes m}}(x) \equiv 1$ everywhere ($\mathrm{Var}(r) = 0$). On $C_7^{\boxtimes n}$, $c_7 \approx 0.554958$ obeys the cubic $c_7^3 - 2c_7^2 - c_7 + 1 = 0$ ($c_7 + c_7^2 \approx 0.862936 < 1$), forcing non-trivial shadow fluctuations across all nonlinear independent sets.

---

## 1. Mechanism 1: Kelley–Meka $L^{2k}$ Active-Shell Sifting & Wide-Bohr Induced-$\vartheta$ (`KM-Sift` / `Wide-Bohr`)

### Theorem S1.1 ($L^{2k}$ Spectral-Spillover Identity)
For any (arbitrary nonlinear) independent set $I \subset G = (\mathbb{Z}/p\mathbb{Z})^n$ ($p \in \{5,7\}$), define the Fourier probability measure $\pi_1(\xi) := \frac{|I|}{p^n} \left|\frac{\widehat{\mathbf{1}_I}(\xi)}{|I|}\right|^2$ ($\sum_\xi \pi_1(\xi) = 1$) and the $k$-tuple sifted intersection count
$$D_k(I) := \sum_{d \in G} \nu_I(d)^k = \mathbb{E}_{y_1,\dots,y_k \in I}\left[\left|\bigcap_{j=1}^k (I - y_j)\right|\right], \qquad \nu_I(d) := \frac{|I \cap (I+d)|}{|I|}.$$
Because the inverse DFT of the $k$-fold Fourier walk $\pi_1^{*k}$ is $\nu_I(d)^k$, which equals $1$ at $d=0$ and vanishes identically on $N_1 \setminus \{0\}$ for **all** $k \ge 1$ (unlike convolution powers $\nu_I^{*k}$), pairing against $K_{\mathrm{Lov}}$ gives the exact conservation law:
$$\frac{D_k(I)}{p^n} + \sum_{\xi \in \mathcal{A}_p \setminus \{0\}} (\pi_1^{*k})(\xi)\,\widehat{K_{\mathrm{Lov}}}(\xi) = \left(\frac{\vartheta_p}{p}\right)^n \qquad (\forall k \ge 1),$$
with $k$-step **Spillover Fraction** $\mathrm{Spill}_k(I) := 1 - \frac{D_k(I)}{\vartheta_p^n} \in [0, 1)$.

### Prototype S1.2: Wide 3-Layer Bohr-Set Reduction & Shift-Coupled $G_d$ Amplification
Given the top nonzero Fourier mode $\xi_1 = \arg\max_{\xi \neq 0} |\widehat{\mathbf{1}_I}(\xi)|$ of an arbitrary nonlinear independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$, define:
- **Narrow Bohr coset:** $B_0(\xi_1) = \xi_1^\perp$ (density $1/7$),
- **Wide 3-layer Bohr set:** $B_{\mathrm{wide}}(\xi_1) := \{x \in (\mathbb{Z}/7\mathbb{Z})^n : \xi_1 \cdot x \in \{-1, 0, 1\} \pmod 7\}$ (density $3/7$).

Because $B_{\mathrm{wide}}(\xi_1)$ is invariant under $H = \xi_1^\perp$ (order $7^{n-1}$), $\vartheta(C_7^{\boxtimes n}[B_{\mathrm{wide}}])$ reduces exactly via $H$-circulant block-Fourier SDP to $7^{n-1}$ decoupled $3 \times 3$ Hermitian blocks (`solve_wide_bohr_lovasz_theta` in `verify_cycle1_sift.py`). For a shift $r^*$ maximizing $|I \cap (B_{\mathrm{wide}} + r)|$ (`wide_gain` $= \frac{|I \cap (B_{\mathrm{wide}}+r^*)| / |B_{\mathrm{wide}}|}{|I|/7^n}$), we obtain the conditional bound
$$|I| \le \frac{7}{3\,\text{wide\_gain}} \cdot \vartheta\!\left(C_7^{\boxtimes n}[B_{\mathrm{wide}}(\xi_1)]\right).$$
Complementarily, for any nonzero popular difference $d \in G \setminus N_1$ with $\nu_I(d) = \rho$, $I_d = I \cap (I+d)$ is independent in $G_d = \mathrm{Cay}(G, (N_1\setminus\{0\}) \cup ((N_1\setminus\{0\})\pm d))$, giving $|I| \le \vartheta(G_d) / \rho$.

### Quantitative Results (Mechanism 1)
| Witness / Set | `Spill2` | `Spill4` | `pop_max` | `coset_gain` | `wide_gain` | $\vartheta(B_{\mathrm{wide}})$ (vs $\vartheta^n$) | Implied `Wide-Bohr` Bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq(5)` (`G1`) | **`0.0000`** | **`0.0000`** | `1.000` | `5.000x` | `1.667x` | `5.0000` (`= 5.0000`) | `5.0000` (`rate = 2.2361`) |
| `C7_sq(10)` | `0.5730` | `0.8160` | `0.700` | `2.800x` | `2.333x` | **`10.4410`** (`< 11.0069`) | **`10.4410`** (`rate = 3.2313 < 3.3177`) |
| `C7_cube(33)` | `0.7764` | `0.9530` | `0.485` | `2.758x` | `2.051x` | **`35.9096`** (`< 36.5173`) | `40.8627` (`29/33` inside) |
| `C7_cube_greedy(29)` | `0.8755` | `0.9700` | `0.310` | — | `1.690x` | — | — |
| `C7_p4(108)` | `0.8194` | `0.9722` | `0.574` | `2.398x` | `2.074x` | — | — |
| `C7_p4_greedy(85)` | `0.9578` | `0.9916` | `0.129` | — | `1.427x` | — | — |
| `C7_p5(367)` | `0.8754` | `0.9885` | `0.534` | `2.403x` | `1.952x` | — | — |
| `C7_compl_p4(17)` | `0.7903` | `0.9390` | `0.353` | — | `2.333x` | — | — |

- **Exact 1,016-Orbit Envelope (`C7^3(33)`):** Across **all 1,016** $\mathrm{Aut}(C_7^3)$-orbits of optimal 33-sets, `Spill2 in [0.7124, 0.8481]` (`med 0.7893`), `Spill4 in [0.9248, 0.9681]` (`med 0.9564`), `pop_max in [0.3333, 0.6667]`, `max_fourier in [0.4504, 0.7657]`, `coset_gain in [1.9091x, 3.1818x]`, `wide_gain in [1.6970x, 2.2626x]`.
- **Two Exact Cycle-1 Obstructions Identified:**
  1. Single-shift $G_d$ fails to drop below $\vartheta_7^n$ when $d$ lies in the $(1,2,3)$-nullshell of $\{0,\pm 3\}^n$: `C7_cube_d123` ($d=(1,2,3)$) gives $\vartheta(G_d) = 36.51728 = \vartheta_7^3$ (ratio `1.0000`), whereas `C7_sq_d03` ($d=(0,3)$) drops to `3.31767` (`ratio 0.3014`, `th(G_d)/rho = 4.7395`) and `C7_cube_d012` drops to `23.22367` (`ratio 0.6360`, `th(G_d)/rho = 58.9524`).
  2. Single-character `B_wide` captures `10/10` on `C7_sq(10)` (`implied = 10.4410 < 11.0069`) but only `29/33` on `C7_cube(33)` (leaving `40.8627 > 36.5173`), while narrow coset `B0` inflates $\vartheta(B_0)$ to `7 * th_7 = 23.2237` (4.45x ambient Lovász density).

---

## 2. Mechanism 2: Boolean-Shell Bootstrap & 3-Point Lovász-Shadow Coupling (`Bool-Boot` / `3pt-Shadow`)

### Theorem S2.1 (Boolean-Shell Bootstrap Identity)
Write $\mathbf{1}_I = f_{\mathcal{Z}} + f_{\mathcal{A}}$ as the orthogonal $L^2(G)$ decomposition onto $\mathcal{Z}_p \cup \{0\}$ and $\mathcal{A}_p \setminus \{0\}$. Then:
1. **Lovász Spectral Deficit:** $\frac{1}{p^n}\sum_{\xi \in \mathcal{A}_p \setminus \{0\}} |\widehat{\mathbf{1}_I}(\xi)|^2 \Lambda(\xi) = |I|\left(1 - \frac{|I|}{\vartheta_p^n}\right)$, while $\|f_{\mathcal{A}}\|_2^2 = \operatorname{dist}_{L^2}(\mathbf{1}_I, \mathcal{F}_{\mathcal{Z}_p})^2 = \sum_{x \in I}(1 - f_{\mathcal{Z}}(x))^2 + \sum_{x \notin I} f_{\mathcal{Z}}(x)^2$.
2. **Quadratic 3-Point Coupling ($\mathbf{1}_I^2 = \mathbf{1}_I$):** Projecting $(\mathbf{1}_I)^2 = \mathbf{1}_I$ onto $\mathcal{A}_p \setminus \{0\}$ yields
$$f_{\mathcal{A}} - P_{\mathcal{A}}(2 f_{\mathcal{Z}} f_{\mathcal{A}} + f_{\mathcal{A}}^2) = P_{\mathcal{A}}(f_{\mathcal{Z}}^2),$$
linking 3-point Fourier triples $(x, y, z) \in I^3$ directly to Lovász's active-shell energy.

### Prototype S2.2: 3-Point Collision Skew, Gowers $U^2/U^3$, & Lovász Shadow Moments
| Witness / Set | $\|f_{\mathcal{A}}\|_2^2 / |I|$ | $\|P_{\mathcal{A}}(f_{\mathcal{Z}}^2)\|_2^2 / |I|$ | `Var(r_I)` | `E[r^3]/E[r]^3` | `U2/alpha` | `U3/alpha` | `max(I*I*I)/rand` | `|I-I|` vs `|I+I|` |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `C5_sq(5)` (`G1`) | **`0.0000`** | **`0.0000`** | **`0.00000`** | `1.0000` | `1.495` | `2.236` | `5.00x` | `5` vs `5` |
| `C7_sq(10)` | `0.0685` | `0.0411` | `0.03619` | `1.1237` | `1.232` | `1.737` | `2.69x` | `31` vs `29` |
| `C7_cube(33)` | `0.0667` | `0.0424` | `0.02140` | `1.0767` | `1.266` | `2.043` | `3.41x` | `233` vs `214` |
| `C7_cube_greedy(29)` | `0.1194` | `0.0597` | `0.03382` | `1.1489` | `1.097` | `1.997` | `2.24x` | — |
| `C7_p4(108)` | `0.0680` | `0.0478` | `0.02010` | `1.0749` | `1.457` | — | **`6.88x`** | `1303` vs `1180` |
| `C7_p4_greedy(85)` | `0.1177` | `0.0628` | `0.02850` | `1.1436` | `1.031` | — | `1.56x` | — |
| `C7_p5(367)` | `0.0582` | `0.0442` | `0.01007` | `1.0346` | `1.581` | — | **`9.96x`** | `8385` vs `8000` |
| `C7_compl_p4(17)` (`G2`) | **`0.0064`** | **`0.0062`** | `0.02686` | `1.1129` | `2.424` | — | `47.40x` | `105` vs `105` |

- **1,016-Orbit Envelope (`C7^3(33)`):** Every optimal 33-set satisfies `||f_A||_2^2/|I| in [0.0502, 0.0774]`, `boot_L2_over_I in [0.0364, 0.0468]`, `Var(r_I) in [0.0194, 0.0281]`, `max_conv3_ratio in [1.9471, 4.6100]`.
- **Two-Regime Separation:** Greedy unstructured sets (`C7_cube_greedy(29)`, `C7_p4_greedy(85)`) suffer roughly double the Boolean-shell leakage (`||f_A||_2^2/|I| ~ 0.118–0.119`, `boot ~ 0.060–0.063`) and small `U2/alpha ~ 1.03–1.10`. Optimal nonlinear sets compress `||f_A||_2^2/|I|` to `~0.058–0.068`, **at the price of an exponential blowup in 3-point collision skew** (`max_conv3/rand: 2.69x -> 3.41x -> 6.88x -> 9.96x` across $n=2..5$) and persistent `|I-I| > |I+I|` asymmetry.
- **`G2` Contrast on $\overline{C_7}$:** On `C7_compl_p4(17)`, $\|f_{\mathcal{A}}\|_2^2/|I|$ drops sharply to **`0.0064`** because $\mathcal{A}(\overline{C_7}) = \{0,\pm 3\}^n$ has exponential measure $(3/7)^n \to 0$ and all eigenvalues $>1$, opposite to $C_7$'s $(5/7)^n$ shell with $\lambda_{\pm 2} = 0.753020 < 1$.

---

## 3. Honest Charter Gate Scorecard (`G1`–`G4`)

Evaluated via [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) (`check_gates`):

| Gate | Status | Exact Measured Numbers & Honest Assessment |
|---|---|---|
| **`G1`** ($C_5$ Soundness) | **PASS** | `C5 = 2.236068 >= sqrt(5)`. `Spill_k(C5_sq) = 0.0000`, `||f_A||^2/|I| = 0.0000`, `boot = 0.0000`, `Var(r) = 0.0000`, `Wide-Bohr(C5_sq) = 5.0000`. |
| **`G2`** (Complement Lock & Nonlinearity) | **PARTIAL** | All theorems (`S1.1`, `S1.2`, `S2.1`) hold for **arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$**. However, Cycle 1 does not yet lift $f(\overline{C_7})$ above `2.109916` (`C7*C7c = 7.000000`, `C7c = 2.109916`). |
| **`G3`** (Asymptotic / Product Soundness) | **PASS (at baseline)** | `S1.1` and `S2.1` hold identically for all $n \to \infty$ (`lovasz_baseline_bridge` passes `gate_harness.py` `FULL_PASS`). The `3.231259` `Wide-Bohr` drop on `C7_sq(10)` does **not** yet tensorize uniformly to $n \to \infty$ (`C7_cube` gives `40.8627 > 36.5173`). |
| **`G4`** (Beats `3.3176672074`) | **FAIL (Distance = `0.0000` uniformly; `0.0864` on `C7^2` wide-Bohr)** | Uniform $n \to \infty$ asymptotic upper bound remains at $\vartheta(C_7) = 3.3176672074$. |

---

## 4. Concrete Mathematical Mutations for Cycle 2

To push the uniform $n \to \infty$ upper bound strictly below `3.3176672074` (and lift $f(\overline{C_7}) > 2.109916$):

1. **Mutation M1 — Iterated Multi-Character Wide-Bohr Sieve (`B(Gamma_r, delta)`) with Block-Tensorization:**  
   Instead of a single character (`3/7` slice, which misses `4/33` of `C7^3`), use Kelley–Meka $L^{2k}$ sifting to extract a codimension-$r$ wide Bohr set $B(\Gamma_r, \delta)$ capturing a localized subset $I'$ with density increment $\ge (1 + c)$, while analyzing $C_7^{\boxtimes n}[B(\Gamma_r, \delta)]$ in constant-sized coordinate blocks ($d_0 = 2$ or $3$) so the sub-Lovász drop (`10.441 / 11.007 = 0.9486` on $d_0=2$) compounds multiplicatively per block rather than stalling at $O(1)$ total drop!
2. **Mutation M2 — Quantized Boolean-Bootstrap Tensor Inequality on $f_{\mathcal{Z}}$:**  
   Prove a universal lower bound on $\|P_{\mathcal{A}}(f_{\mathcal{Z}}^2)\|_2^2$ or $\|f_{\mathcal{A}}\|_\Lambda^2$ in terms of $\mathrm{Var}(r_I)$ and $U^2(I)$: because $r_I(x) = \sum_{j=0}^n N_j(x) c_7^j$ ($N_j \in \mathbb{Z}_{\ge 0}$) cannot equal $1$ near $0$-density voids ($c_7 + c_7^2 = 0.8629 < 1$), apply a per-coordinate or $k$-block uncertainty principle to convert the observed `~0.041–0.063` Boolean spillover per $|I|$ into a multiplicative $(1 - \delta)^n$ factor in the $n$-D Lovász conservation identity.
3. **Mutation M3 — Multi-Shift $G_{d_1, \dots, d_m}$ Annihilator Sifting (Escaping the `(1,2,3)` Nullshell):**  
   Single shifts $d \in \mathrm{orb}(1,2,3)$ leave $\vartheta(G_d) = \vartheta_7^3$ because $\xi \cdot d \equiv 0 \pmod 7$ on a $\{0,\pm 3\}^n$-sublattice. By sampling $m \ge 2$ shifts via $D_{m+1}(I)$ whose difference lattice spans $(\mathbb{Z}/7\mathbb{Z})^n$ off $\{0,\pm 3\}^n$, force $\vartheta(G_{d_1,\dots,d_m}) \ll \rho^m \vartheta_7^n$ whenever $I$ has small popular differences, forcing any near-$\vartheta_7^n$ set into a rigid low-codimension Bohr core.

---

## 5. Cross-Pollination Bridge to Peer Tracks

- **To `@inventor-banach`:** Our `Bool-Boot` / spectral calculation exposes the exact Hilbert-duality asymmetry behind `G2`: on $\overline{C_7}$, $\Lambda_{\overline{C_7}}(\pm 3) \approx 1.8412 > 1$ (like $C_5$'s $1.3820 > 1$), whereas on $C_7$, $\Lambda_{C_7}(\pm 2) \approx 0.753020 < 1$. Any non-Hilbert $(\ell_p, \ell_q)$ or asymmetric gauge that penalizes $\mathcal{A}(C_7)$ (`5^n` modes with sub-unit $\pm 2$) more strongly than $\mathcal{A}(\overline{C_7})$ (`3^n` modes) while keeping $C_5$ invariant will break the $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$ lock.
- **To `@inventor-packing`:** Our `Wide-Bohr` set $B_{\mathrm{wide}}(\xi_1) = \{x : \xi_1 \cdot x \in \{-1,0,1\} \bmod 7\}$ is an explicit **periodic 3-layer slab** in $(\mathbb{R}/7\mathbb{Z})^n$ whose induced Lovász packing drops to `10.4410 < 11.0069` in 2D (`35.9096 < 36.5173` in 3D); moreover, $c_7 + c_7^2 = 0.8629 < 1$ directly quantifies the unfillable Lovász-shadow overhang voids around unit cubes in $(\mathbb{R}/7\mathbb{Z})^n$ (compared to zero void on $C_5^{\boxtimes 2m}$ where $c_5 + c_5^2 = 1$).
- **To `@inventor-algebra`:** Our `Bool-Boot` identity $f_{\mathcal{A}} = P_{\mathcal{A}}(f_{\mathcal{Z}}^2 + 2 f_{\mathcal{Z}} f_{\mathcal{A}} + f_{\mathcal{A}}^2)$ is the Fourier dual of a **quadratic ideal relation** on $\mu_7^n$: the Lovász zero-eigenvalue monomials $\mathcal{Z}_7 \cup \{0\}$ are not multiplicatively closed under $\mu_7^n$-character multiplication, so squaring any indicator $\mathbf{1}_I \in \{0,1\}^{7^n}$ couples the zero-shell polynomial space directly into the positive-energy shell $\mathcal{A}_7 \setminus \{0\}$.
