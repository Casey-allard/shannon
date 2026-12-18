# Cycle 1 Report — Track Banach (`@inventor-banach`)

**Objective:** Invent genuinely brand-new non-Hilbert / asymmetric $\boxtimes$-submultiplicative functors into $\Delta(\mathcal{G})$ (or direct $n$-D asymptotic mechanisms) chasing $\Theta(C_7) < \vartheta(C_7) = 3.3176672074$, breaking the Complement-Product Lock (`G2`: $f(\overline{C_7}) > 2.1099162642$) while preserving `G1` ($C_5 \ge \sqrt{5}$) and `G3` ($\boxtimes$-submultiplicativity).

**Verification Script:** [`verify_cycle1_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/banach/verify_cycle1_banach.py) — verified standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error` in **`6.53s`**, exit `0`, zero warnings, using [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py) and [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py).

---

## 1. Structural Design Principles (Avoiding Hidden Non-Tensorizing Traps)

Before presenting our constructions, two exact structural lemmas govern which Banach / matrix representations actually pass `G3`:
1. **Why $\mathcal{M}(G)$ tensorizes while $\mathcal{K}(G)$ does not:** For $\mathcal{M}(G) := \{ M \in \mathbb{R}^{V \times V} : M = M^T,\; M_{ii} \le 1,\; M_{ij} = 0 \text{ on non-edges } i \not\sim j \}$, $(i,a) \not\sim_{G \boxtimes H} (j,b)$ means $i \not\sim_G j$ **or** $a \not\sim_H b$, so $\mathcal{M}(G) \otimes \mathcal{M}(H) \subseteq \mathcal{M}(G \boxtimes H)$. By contrast, $\mathcal{K}(G) := \{ K : K_{ii}=1,\; K_{ij}=1 \text{ on non-edges} \}$ fails $\otimes$-closure whenever $K_{ij} < 1$ on an edge $i \sim_G j$ and $a \not\sim_H b$ (verified explicitly on $K_5^* \otimes K_5^*$ for $C_5^{\boxtimes 2}$).
2. **Why $\operatorname{Aut}(G)$-invariant operator norms $\|K\|_{X \to X}$ cannot beat $\vartheta(G)$:** By Gelfand's inequality, $\sup_{x \neq 0} \|K x\|_X / \|x\|_X \ge \rho(K)$ for *every* Banach norm or asymmetric Minkowski gauge $\|\cdot\|_X$. Every construction below therefore lives on $\mathcal{M}(G)$, umbrella representations $U$, or coupled Schur-Hadamard cones.

---

## 2. Invention 1 — Non-Hilbert Banach $(\ell_p, \ell_q)$ & Convex-Body Functors

### 2.1 Invention 1A: Asymmetric $(\ell_q, \alpha)$-Minkowski Handle Capacity $\vartheta_{q,\alpha}^{\mathrm{Ban}}(G)$
For $1 \le q \le 2$ and asymmetry weight $\alpha \ge 1$, define the asymmetric convex Minkowski gauge on $\mathbb{R}^V$:
$$\|x\|_{q,\alpha} := \left(\|x_+\|_q^q + \alpha \|x_-\|_q^q\right)^{1/q}, \qquad x_+ = \max(x, 0),\; x_- = \max(-x, 0),$$
and define the **Asymmetric Banach Handle Capacity**:
$$\vartheta_{q,\alpha}^{\mathrm{Ban}}(G) := \inf \left\{ \| M^{-1/2} \mathbf{1}_V \|_{q,\alpha}^2 : M \in \mathcal{M}(G),\; M \succ 0 \right\}.$$

- **Soundness (`G1`/`G2`):** Because $1 \le q \le 2$ and $\alpha \ge 1$, $\|c\|_{q,\alpha} \ge \|c\|_q \ge \|c\|_2$, so $\alpha(G) \le \vartheta(G) \le \vartheta_{q,\alpha}^{\mathrm{Ban}}(G)$.
- **Exact Strong-Product Submultiplicativity (`G3`):** Because $(M_1 \otimes M_2)^{-1/2} = M_1^{-1/2} \otimes M_2^{-1/2}$ and for all $\alpha \ge 1$,
  $$\|c_1 \otimes c_2\|_{q,\alpha}^q = \|c_{1+}\|_q^q\|c_{2+}\|_q^q + \|c_{1-}\|_q^q\|c_{2-}\|_q^q + \alpha\big(\|c_{1+}\|_q^q\|c_{2-}\|_q^q + \|c_{1-}\|_q^q\|c_{2+}\|_q^q\big) \le \|c_1\|_{q,\alpha}^q \|c_2\|_{q,\alpha}^q,$$
  we obtain $\vartheta_{q,\alpha}^{\mathrm{Ban}}(G \boxtimes H) \le \vartheta_{q,\alpha}^{\mathrm{Ban}}(G)\,\vartheta_{q,\alpha}^{\mathrm{Ban}}(H)$ for all graphs $G, H$ (verified across 200 random signed vector pairs with max ratio `1.000000`).
- **Observed Benchmarks at $(q, \alpha) = (1.85, 1.5)$:**
  - `C5 = 2.547758` ($\ge \sqrt{5}$, **`G1` PASS**), `C7 = 3.884671`, `C7_compl = 2.470510` ($> 2.109916$, **`G2` breaks Hilbert duality**, `C7 * C7_compl = 9.597121 >= 7`), `C5_sq = 6.491073`, `C7_sq = 15.090672`, `K2 = 1.057810`, `Gilbert32 = 7.063792`, `Haemers27 = 11.757068`, `Schlafli27 = 3.919023`.
  - Pure product submultiplicativity $f(G \boxtimes H) \le f(G)f(H)$ holds across all 9 `SMALL_PRODUCT_PAIRS` (within `1e-6` SDP tolerance), while `gate_harness.py` flags `K2(1.0578 > 1)`, `Gilbert32(7.0638 > 7)`, `Haemers27(11.7571 > 9)`, `C7_sq(15.0907 > 14)` because on circulant/vertex-transitive graphs $c = M^{-1/2}\mathbf{1} \propto \mathbf{1}_n$ incurs the uniform vertex-isotropy factor $n^{2/q - 1}$ (`7^{2/1.85 - 1} = 1.170904`, matching observed `2.470510 / 2.109916 = 1.170905`).

### 2.2 Invention 1B: Direct $n$-D Banach $(\ell_p, \ell_q)$ Umbrella-Shadow & Active-Shell Isotropy
For any arbitrary (possibly nonlinear) independent set $I \subset V(G)^d$ and Lovász umbrella matrix $U \in \mathbb{R}^{n \times r}$ (`U[i] @ U[j] = 0` on non-edges), let $z_I := U^{\otimes d} \mathbf{1}_I \in \mathbb{R}^{r^d}$. Because $\{U^{\otimes d} e_x\}_{x \in I}$ are orthonormal, $\|z_I\|_2 = \sqrt{|I|}$ and $(c^{\otimes d} \cdot z_I)^2 / \|z_I\|_2^2 = |I|/\vartheta(G)^d$. Measuring the Banach $(\ell_1, \ell_2, \ell_\infty)$ shadow rates of $z_I$ and unitary DFT $\hat{\mathbf{1}}_I$ across all verified optimal nonlinear witnesses in `benchmark_kit.py`:

| Witness | $N = |I|$ | $d$ | Rate $N^{1/d}$ | Parallel frac $\|z_I^\parallel\|_2^2 / \|z_I\|_2^2$ | $(\|z_I\|_1 / \|z_I\|_2)^{1/d}$ | $(\|z_I\|_\infty / \|z_I\|_2)^{1/d}$ | $(\|\hat{\mathbf{1}}_I\|_1 / \|\hat{\mathbf{1}}_I\|_2)^{1/d}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5` | 2 | 1 | 2.00000 | 0.89443 | 1.35516 | 0.94574 | 2.04667 |
| `C5_sq` | 5 | 2 | 2.23607 | **1.00000** | **1.00000** | **1.00000** | **1.49535** |
| `C7` | 3 | 1 | 3.00000 | 0.90425 | 1.50435 | 0.95092 | 2.22751 |
| `C7_sq` | 10 | 2 | 3.16228 | 0.90852 | 1.47083 | 0.97630 | 2.24151 |
| `C7_cube` | 33 | 3 | 3.20753 | 0.90368 | 1.53218 | 0.98326 | 2.35872 |
| `C7_p4` | 108 | 4 | 3.22371 | 0.89144 | 1.63891 | 0.98574 | 2.33982 |
| `C7_p5` | 367 | 5 | 3.25787 | 0.91307 | **1.68579** | 0.99095 | **2.35477** |
| `C7_compl` | 2 | 1 | 2.00000 | 0.94790 | 1.24691 | 0.97360 | 2.40212 |
| `C7_compl_sq` | 4 | 2 | 2.00000 | 0.89852 | 1.24691 | 0.97360 | 2.40212 |
| `C7_compl_p4` | 17 | 4 | 2.03054 | 0.85780 | 1.30927 | 0.98101 | 2.47740 |

- **Exhaustive `C7^3(33)` Orbit Census (`1,016` `Aut(C7^3)`-orbits):** Every single optimal 33-set in $C_7^{\boxtimes 3}$ satisfies $(\|z_I\|_1 / \|z_I\|_2)^{1/3} \in [1.48903, 1.57892]$ (mean `1.54802`), cleanly bounded away from `C5_sq`'s exact 1-sparse optimum `1.00000`.

---

## 3. Invention 2 — Calibrated Schur-Hadamard Cone-Gauge & Tropical Valuation Functors

### 3.1 Invention 2A: Calibrated Schur-Hadamard Cone-Gauge Capacity $\Sigma_{\mathrm{Had},\max}^{(r, \eta_*)}(G)$
For integer Hadamard power $r \ge 2$ and $F_{\mathrm{Lov}}(M) := \inf\{t : t M - J \succeq 0\} = \mathbf{1}^T M^+ \mathbf{1}$ (for $M \in \mathcal{M}(G),\; M \succeq 0$), define the $C_5$-calibrated exponent $\eta_r := \frac{\ln \sqrt{5}}{\ln F_{\mathrm{Lov}}(M_{C_5}^{* \circ r})}$ (`eta_2 = 0.7723627560`) and:
$$\Sigma_{\mathrm{Had},\max}^{(r, \eta_r)}(G) := \inf_{M \in \mathcal{M}(G),\; M \succeq 0} \max\Big( F_{\mathrm{Lov}}(M),\; F_{\mathrm{Lov}}(M^{\circ r})^{\eta_r} \Big).$$

- **Exact Soundness (`G1`–`G2`) & `G3` ($\boxtimes$-Submultiplicativity):** By the Schur Product Theorem, $M \in \mathcal{M}(G) \cap \mathrm{PSD}_n \implies M^{\circ r} \in \mathcal{M}(G) \cap \mathrm{PSD}_n$. Since $(M_1 \otimes M_2)^{\circ r} = M_1^{\circ r} \otimes M_2^{\circ r}$ and $F_{\mathrm{Lov}}(A \otimes B) \le F_{\mathrm{Lov}}(A) F_{\mathrm{Lov}}(B)$,
  $$\max\Big(F_{\mathrm{Lov}}(M_1 \otimes M_2), F_{\mathrm{Lov}}((M_1 \otimes M_2)^{\circ r})^{\eta_r}\Big) \le \max\big(F_1, F_{1,r}^{\eta_r}\big) \max\big(F_2, F_{2,r}^{\eta_r}\big).$$
  Furthermore, any clique-cover block matrix $M_{\mathrm{cc}}$ satisfies $M_{\mathrm{cc}}^{\circ r} = M_{\mathrm{cc}}$, so $\Sigma_{\mathrm{Had},\max}^{(r, \eta_r)}(G) \le \bar{\chi}(G)$ universally.
- **Full `benchmark_kit.py` + `gate_harness.py` Results (`r = 2`, `eta_2 = 0.7723627560`):**
  - `K2 = 1.000000`, `C5 = 2.236068` (**exact $\sqrt{5}$**), `C7 = 3.317667`, **`C7_compl = 2.187345`** (**strictly $> 2.1099162642 = \vartheta(\overline{C_7})$**, `C7 * C7_compl = 7.256884 >= 7`), `C5_sq = 5.000000`, `C7_sq = 11.006916`, `Gilbert32 = 6.434735`, `Haemers27 = 9.000000`, `Schlafli27 = 3.678525`.
  - **All 9 strong-product pairs pass `G3`**, `harness_verdict = FULL_PASS`, and random non-circulant perturbations in $\mathcal{M}(\overline{C_7})$ around $M^*$ confirm `2.187345` as the local/circulant minimum.
  - **Crucial Branch Asymmetry:** On $C_7$, the Hadamard-square branch alone is **`F_Lov(M*^{\circ 2})^{\eta_2} = 3.102693 < 3.317667`**, whereas on $\overline{C_7}$ it is **`2.187345 > 2.109916`**!

### 3.2 Invention 2B: Maslov / Tropical Hadamard Limit ($r \to \infty$) & Fractional Schur Asymmetry
- **Tropical Hadamard Sweep ($r \in \{2, 3, 4, 8, 16\}$, $\eta_r \to \frac{\ln \sqrt{5}}{\ln 5} = \frac{1}{2}$):**
  - `r=2` (`eta=0.772363`): `C5=2.236068`, `C7_branch=3.102693`, `C7c_branch=2.187345`.
  - `r=3` (`eta=0.658136`): `C5=2.236068`, `C7_branch=2.965838`, `C7c_branch=2.193289`.
  - `r=4` (`eta=0.594589`): `C5=2.236068`, `C7_branch=2.868343`, `C7c_branch=2.199328`.
  - `r=8` (`eta=0.513297`): `C5=2.236068`, `C7_branch=2.690360`, `C7c_branch=2.334031`.
  - `r=16` (`eta=0.500282`): `C5=2.236068`, `C7_branch=2.646987`, `C7c_branch=2.572949`.
- **Fractional Schur-Hadamard Power Asymmetry ($G_u^{\circ r}$):** Evaluating entrywise $r$-th powers on Lovász's nonnegative umbrella Gram matrix $G_u$ cleanly separates sparse $C_7$ (`2` nonzero edge entries `0.554958`) from dense $\overline{C_7}$ (`4` nonzero edge entries `0.801938, 0.356896`): at $r = 1.25$ and $r = 1.50$, $G_u^{\circ r}$ remains **strictly PSD** on $C_5$ (`+0.1133`, `+0.2138`) and $C_7$ (`+0.1369`, `+0.2550`), yet becomes **strictly indefinite** on $\overline{C_7}$ (`min_eig = -0.023481` at $r=1.25$, `-0.028178` at $r=1.50$).

---

## 4. Honest Gate `G1`–`G4` Scoreboard

| Candidate | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \overline{C_7} \ge 7$, $\overline{C_7} > 2.109916$) | `G3` ($\boxtimes$-submult / $n\to\infty$) | `G4` ($C_7 < 3.317667$) | `gate_harness` |
| --- | --- | --- | --- | --- | --- |
| **1A: $\vartheta_{1.85, 1.5}^{\mathrm{Ban}}$** | PASS (`2.547758`) | PASS (`9.597 >= 7`, `C7c=2.470510 > TH7c`) | Pure `G3` PASS (fails $\bar{\chi}$ cap on `K2`, `Haemers27`, `C7_sq`) | FAIL (`3.884671`) | `FAIL` ($\bar{\chi}$ excess) |
| **1B: $n$-D Banach Umbrella** | Separates `C5^2` (`1.000`) from `C7^3` (`[1.489, 1.579]`) | Measures all nonlinear $C_7^2..C_7^5$ | Diagnostic on $U^{\otimes d} \mathbf{1}_I$ | No upper bound $< 3.317667$ yet | N/A ($n$-D profile) |
| **2A: $\Sigma_{\mathrm{Had},\max}^{(2, \eta_2)}$** | **PASS (`2.236068 = sqrt(5)` exact)** | **PASS (`7.25688 >= 7`, `C7c=2.187345 > TH7c`)** | **PASS (exact $\forall G, H$)** | FAIL (`3.317667`; Had-branch `3.102693`) | **`FULL_PASS`** |
| **2B: Tropical / Frac-Schur** | `C5 = sqrt(5)` on branch | `C7c` breaks PSD at $r=1.5$, branch `> TH7c` | $\max$-branch exact at $r\in \mathbb{Z}_{\ge 2}$ | `C7_branch = 2.966..2.647`, locked by $F_{\mathrm{Lov}}(M)$ | Diagnostic |

---

## 5. Concrete Mathematical Mutations for Cycle 2

1. **Mutation M1 (Breaking the $F_{\mathrm{Lov}}(M)$ Ceiling in $\Sigma_{\mathrm{Had},\max}^{(r, \eta_r)}$):** In Invention 2A, the Hadamard-square branch $F_{\mathrm{Lov}}(M^{\circ 2})^{\eta_2}$ ALREADY yields $3.102693 < 3.317667$ on $C_7$, $2.236068 = \sqrt{5}$ on $C_5$, and $2.187345 > 2.109916$ on $\overline{C_7}$. The sole barrier to `G4` is the $F_{\mathrm{Lov}}(M)$ branch locking $C_7$ at $\vartheta(C_7)$. **Target:** Replace $F_{\mathrm{Lov}}(M)$ with a **non-PSD $\boxtimes$-submultiplicative cone bound** calibrated on $C_5$ (or couple $F_{\mathrm{Lov}}(M^{\circ 2})^{\eta_2}$ with a direct $n$-D Banach $(\ell_1, \ell_2)$ residual bound on $z_I^\perp$) that permits $C_7 < 3.317667$ while keeping $\alpha(G) \le f(G)$.
2. **Mutation M2 (Eliminating $n^{2/q - 1}$ Inflation in $\vartheta_{q,\alpha}^{\mathrm{Ban}}$):** The vertex-basis handle norm $\|M^{-1/2}\mathbf{1}\|_{q,\alpha}^2$ ($1 \le q < 2$) inflates every graph uniformly by $n^{2/q - 1}$. **Target:** Invert the exponent to $q > 2$ (where $\|c\|_q < \|c\|_2$) *restricted* to a $\boxtimes$-closed active-shell / John-ellipsoid projection where $C_5^{\boxtimes 2m}$'s 1-sparse $z_I$ (`||z_I||_1/||z_I||_2 = 1.00000`) receives zero penalty while $C_7^{\boxtimes n}$'s spread (`>= 1.489^n`) pays an exponential penalty.
3. **Mutation M3 (Sub-PSD / Non-Hilbert Fractional Schur Interpolation):** Exploit the discovered $r \in (1, 1.5)$ threshold where $G_u^{\circ r}$ remains PSD on $C_7$ (`min_eig = +0.255` at $r=1.5$) yet fails PSD on $\overline{C_7}$ (`min_eig = -0.028` at $r=1.5$), seeking a convex cone between $\mathrm{PSD}$ and Hadamard-$r$-powers that enforces exact asymmetry on dense vs sparse graphs.

---

## 6. Cross-Pollination Bridge

- **To `@inventor-sift`:** Our Section 2.2 benchmark across all `1,016` orbits of $C_7^3(33)$ and $C_7^5(367)$ establishes a quantitative Banach flatness separation: $C_5^2(5)$ achieves exact 1-sparsity in $U^{\otimes 2}$ (`(||z||_1/||z||_2)^{1/2} = 1.00000`, `(||fhat||_1/||fhat||_2)^{1/2} = 1.49535`), whereas *every* optimal $C_7^3(33)$ set has `(||z||_1/||z||_2)^{1/3} in [1.48903, 1.57892]` (`1.68579` on $C_7^5(367)$) and `(||fhat||_1/||fhat||_2)^{1/d} in [2.24151, 2.35477]`. Any Kelley–Meka $L^{2k}$ sifting bound on $z_I^\perp$ can use `(||z||_1/||z||_2)^{1/d} >= 1.489` as a concrete target invariant distinguishing nonlinear $C_7^n$ sets from $C_5^{2m}$.
- **To `@inventor-packing`:** The fractional Schur-Hadamard asymmetry (`G_u^{\circ 1.5}` PSD on $C_7$, indefinite on $\overline{C_7}$) and the `C5^2` (`par_frac = 1.0`) vs `C7^5` (`par_frac = 0.91307`) umbrella-shadow deficit mirror the zero-void $C_5^{2m}$ tilted tiling vs forced dead-void overhang in $(\mathbb{R}/7\mathbb{Z})^n$; coupling our $\ell_1/\ell_2$ umbrella spread with Voronoi void volume may yield a joint $n$-D potential.
- **To `@inventor-algebra`:** In $\Sigma_{\mathrm{Had},\max}^{(r,\eta_r)}$, $M^{\circ r}$ is the Gram matrix of the $r$-th symmetric tensor power $u_i^{\circ r}$ (degree-$r$ polynomial evaluation), and already drops the $C_7$ branch to `3.102693` ($r=2$) and `2.868343` ($r=4$) while holding `C5 = sqrt(5)` and `C7_compl > 2.187`. Replacing the $F_{\mathrm{Lov}}(M)$ ceiling by a non-fitting degree-$r$ polynomial / Clifford invariant is a direct algebraic bridge for Cycle 2.
