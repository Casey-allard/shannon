# Cycle 1 Report — Track Packing (`@inventor-packing`)

**Target:** Prove $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ by attacking **arbitrary nonlinear independent sets** $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ directly as torus packings in $(\mathbb{R}/7\mathbb{Z})^n$ and via coordinate-revelation entropic transport.

**Verification:** [`verify_cycle1_packing.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/packing/verify_cycle1_packing.py) (standalone via [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, `2.83s`, exit `0`, zero warnings).

---

## Mechanism 1: Discrete Voronoi / Quantized Overhang-Void Packing & Non-Cubic Convex Shielding

### 1.1 Exact Torus Packing Equivalence & Zero-Void $C_5^{\boxtimes 2m}$ Dichotomy
Any independent set $I \subset (\mathbb{Z}/m\mathbb{Z})^n$ in $C_m^{\boxtimes n}$ is **equivalently** a packing of **disjoint integer-centered open unit-radius cubes** $Q(v) = v + [-1, 1)^n$ in the flat torus $(\mathbb{R}/m\mathbb{Z})^n$, or equivalently of $2^n$ grid unit cells $B(v) = v + \{-1, 0\}^n$ in $(\mathbb{Z}/m\mathbb{Z})^n$.

- **Theorem P1.1 ($C_5^{\boxtimes 2m}$ Zero-Void Tilted-Lattice Tiling vs $C_7^{\boxtimes n}$ Forced Voronoi Variance):**
  On $C_5^{\boxtimes 2m}$, the optimal independent set $I_{5,2m} = \{(t, 2t) \bmod 5\}^m$ generates the lattice $\Lambda_5^{\oplus m}$ ($\Lambda_5 = \mathbb{Z}(1,2) + \mathbb{Z}(2,-1)$, $\det \Lambda_5 = 5$). Its Voronoi cell $V_5^{\times m}$ (a tilted $2m$-cube of volume $5^m = (\sqrt{5})^{2m}$) tiles $(\mathbb{R}/5\mathbb{Z})^{2m}$ with **zero wasted void** and **zero discrete Voronoi variance** ($\sigma_{\mathrm{Vor}} = 0$, $V(v) \equiv 5.000$ on $C_5^2(5)$). By contrast, on $C_7^{\boxtimes n}$ ($7 \equiv 3 \pmod 4$, $2^n \nmid 7^n$), NO congruent integer-centered lattice tiles at Lovász density, forcing strictly positive discrete Voronoi variance across all optimal nonlinear witnesses (`std_Vor = 0.3815` on $C_7^2(10)$ up to `1.7354` on $C_7^5(367)$). Remarkably, **discrete $\ell_1$ and $\ell_2$ Voronoi volumes coincide identically** on all 5 witnesses because every single one of the $m^n$ half-integer cells $h \in (\mathbb{Z}+\frac{1}{2})^n$ lies within $\ell_\infty$-distance $\le 1.5$ of $I$ (`max_dist_Linf = 1.5`).

- **Lemma P1.2 (Torus Wraparound No-Go for Purely Local Bodies):**
  Any geometric packing bound whose overlap/multiplicity certificate is supported entirely inside a local window $W \subset (-3.5, 3.5)^n$ without mod-$7$ wraparound cannot beat $3.5^n$ asymptotically, because the infinite checkerboard $2\mathbb{Z}^n \subset \mathbb{Z}^n$ satisfies the local independent-set constraint at density $2^{-n}$. Consequently, any mechanism beating $3.5^n$ asymptotically **must** couple mod-$7$ wraparound across coordinates.

- **Theorem P1.3 ($2^{n-1}$ Quantized Dead-Void Slab Lemma & $d$-Slab Packing Bound):**
  1. *(Dead-Void Slab)* Whenever $v \in I$ has flush neighbors $v + 2e_i \in I$ and $v - 2e_i \in I$ along coordinate $i$ (spanning distance $3$ mod $7$ across $v_i + \{3,4\}$), the entire $2^{n-1}$-cell opposite slab $\{v_i + 3.5\} \times (v_{-i} + \{-\frac{1}{2}, +\frac{1}{2}\}^{n-1})$ of volume $2^{n-1}$ is **100% uncovered dead void** (verified exhaustively for $n=4$).
  2. *(Rigorous $d$-Slab Bound)* Partitioning $(\mathbb{R}/7\mathbb{Z})^n$ into $7^{n-d}$ slabs $(\mathbb{R}/7\mathbb{Z})^d \times (z' + [0,1)^{n-d})$ indexed by $2^{n-d}$-cliques $z' + \{0,1\}^{n-d}$, at most $\alpha(C_7^{\boxtimes d})$ cubes pass through each slab, yielding for **all** $n \ge d$:
     $$|I| \;\le\; \frac{2^d\,\alpha(C_7^{\boxtimes d})}{7^d}\cdot 3.5^n.$$
     Exact proven values: $\frac{6}{7} \cdot 3.5^n = 0.857143 \cdot 3.5^n$ ($d=1$), $\frac{40}{49} \cdot 3.5^n = 0.816327 \cdot 3.5^n$ ($d=2$), $\frac{264}{343} \cdot 3.5^n = 0.769679 \cdot 3.5^n$ ($d=3$).

### 1.2 Non-Cubic Truncated Cross-Polytopes & Chiral Wrapped Wavelet Kurtosis
- **Construction P1.4 (Non-Cubic Truncated Cross-Polytopes $K(\delta, \tau)$ & Chiral Wavelet $L^4$-Kurtosis Excess $\kappa_4$):**
  1. Around each center $v \in I$, we construct the chamfered non-cubic cross-polytope $K(\delta, \tau) = \{y \in \mathbb{R}^n : \|y\|_\infty \le 1+\delta,\; \|y\|_1 \le \tau\}$ ($\delta = 0.40, \tau = 0.85n$), which strips out the $\{0,2\}^n$ corner spike at $(1,\dots,1)$ ($\|y\|_1 = n > 0.85n$) while expanding facets past $2^n$. On $C_5^2(5)$, $K(0.4, 0.85n)$ achieves `Vol = 5.398`, `union_frac = 0.9568`, `max_M = 2`; on $C_7^4(108)$, `Vol = 47.029` ($\approx 2.94 \times 2^4$), `union_frac = 0.9870`, `max_M = 6`.
  2. Passing from local bodies to **torus-wrapped chiral wavelets** $K_{m,\theta}$ on $\mathbb{Z}/m\mathbb{Z}$ (with Fourier phases $\hat{K}_{7,\theta}(k) = \sqrt{\lambda_k} e^{i\theta_k}$ breaking reflection symmetry $K(x)=K(-x)$ while preserving exact orthogonality $(K * \tilde{K})(d) = 0$ on non-edges), the wavelet field $f_I(x) = \sum_{v \in I} K_{m,\theta}^{\otimes n}(x - v)$ achieves **exact flatness** $\kappa_4(f_I) := \mathbb{E}[f_I^4] / \mathbb{E}[f_I^2]^2 = 1.0000$ on $C_5^2(5)$, versus strictly growing **kurtosis excess** `1.2905 -> 1.3184 -> 1.3810` (symmetric) and `1.3778 -> 1.3396 -> 1.4045` (chiral $\theta_1 = \pi/2$) across $C_7^2(10) \to C_7^3(33) \to C_7^4(108)$.

| Witness | $n$ | $\|I\|$ | Avg Vol $m^n/\|I\|$ | Void Cells | $\min / \max$ Vor ($\ell_1 = \ell_2$) | $\sigma_{\mathrm{Vor}}$ | $K(0.4,0.85n)$ Vol / `max_M` | $\kappa_4(f_I)$ sym / chiral |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C5_sq` | 2 | 5 | `5.0000` | 5 | `5.000 / 5.000` | `0.0000` | `5.398 / 2` | `1.0000` / — |
| `C7_sq` | 2 | 10 | `4.9000` | 9 | `4.250 / 5.667` | `0.3815` | `5.397 / 3` | `1.2905` / `1.3778` |
| `C7_cube` | 3 | 33 | `10.3939` | 79 | `9.350 / 11.783` | `0.6004` | `16.048 / 4` | `1.3184` / `1.3396` |
| `C7_p4` | 4 | 108 | `22.2315` | 673 | `19.426 / 24.817` | `0.9783` | `47.029 / 6` | `1.3810` / `1.4045` |
| `C7_p5` | 5 | 367 | `45.7956` | 5063 | `43.102 / 52.000` | `1.7354` | — | — |

---

## Mechanism 2: Coordinate-Revelation Martingale & Coupled Wavelet Rényi-$\frac{1}{2}$ Potential

### 2.1 Exact Wavelet Rényi-$\frac{1}{2}$ & Negativity Deficit Identity
- **Theorem P2.1 (Exact Wavelet Rényi-$\frac{1}{2}$ & Negativity Identity):**
  For **every** arbitrary nonlinear independent set $I \subset (\mathbb{Z}/7\mathbb{Z})^n$ and **every** symmetric or chiral Lovász wavelet $K_{7,\theta}$ with autocorrelation $M$, $f_I(x) = \sum_{v \in I} K_{7,\theta}^{\otimes n}(x - v)$ satisfies $\|f_I\|_2^2 = |I|$, so $p_I(x) := f_I(x)^2 / |I|$ is a genuine probability distribution on $(\mathbb{Z}/7\mathbb{Z})^n$. Taking $H_{1/2}(p_I) = 2\log_2 \sum_x \sqrt{p_I(x)}$ and $\Delta_{\mathrm{neg}}(I) := \frac{2\sum_{f_I<0} |f_I|}{\sum f_I} \ge 0$ gives the **exact identity** (verified to $< 10^{-9}$ on all 5 witnesses):
  $$\log_2 |I| \;=\; n\log_2 \vartheta(C_7) \;-\; \underbrace{\big(n\log_2 7 - H_{1/2}(p_I)\big)}_{D_{1/2}(p_I \,\|\, \mathrm{Unif})\,\ge\,0} \;-\; 2\log_2\big(1 + \Delta_{\mathrm{neg}}(I)\big).$$
  - **On $C_5^{\boxtimes 2m}$ (`G1`):** $p_{I_{5,2m}} \equiv 5^{-2m}$ is identically uniform and $f_I > 0$, giving $D_{1/2}/n = 0.00000$ and $\Delta_{\mathrm{neg}} = 0$, matching $\log_2(\sqrt{5}) = 1.160964$ bits/coord with **zero slack**.
  - **On $C_7^{\boxtimes n}$:** Any proof that $D_{1/2}(p_I \| \mathrm{Unif}) + 2\log_2(1 + \Delta_{\mathrm{neg}}(I)) \ge c\,n$ ($c > 0$) for arbitrary nonlinear $I$ immediately yields $\Theta(C_7) \le \vartheta(C_7) \cdot 2^{-c} < 3.317667$.

### 2.2 Coordinate-Revelation Cube-Shift KL Martingale & Survival Martingales
- **Theorem P2.2 (Cube-Shift KL Martingale & Multi-Copy Survival Martingale):**
  1. For $Z = X + U \pmod 7$ ($X \sim \mathrm{Unif}(I)$, $U \sim \mathrm{Unif}(\{-1, 0\}^n)$ independent), $Z$ is uniform on $I + \{-1, 0\}^n$, yielding the exact coordinate-revelation chain rule:
     $$n\log_2(3.5) - \log_2 |I| \;=\; \sum_{k=1}^n \mathbb{E}_{Z_{<k}}\Big[ D_{\mathrm{KL}}\big(P_{Z_k \mid Z_{<k}} \,\|\, \mathrm{Unif}(\mathbb{Z}/7\mathbb{Z})\big) \Big].$$
     Because $Z_{<n}$ restricts $X_{<n}$ to a $2^{n-1}$-clique, the terminal step under **every** coordinate permutation $\pi \in S_n$ satisfies $D_{\mathrm{KL}}(P_{Z_{\pi(n)} \mid Z_{\pi(<n)}} \| \mathrm{Unif}) \ge \log_2(7/6) = 0.22239$ bits (strictly beating $3.5^n$ by factor $6/7$ for all $n \ge 1$).
  2. Similarly, revealing coordinates of $p_I(x)$ decomposes $D_{\mathrm{KL}}(p_I \| \mathrm{Unif}) = \sum_{k=1}^n \text{step}_{D_1}(k)$, and the 2-copy survival martingale $E_k = \{\forall i \le k,\, d_{C_7}(X_i, Y_i) \le 1\}$ tracks $\mathbb{P}[E_0] = 1 \to \mathbb{P}[E_n] = 1/|I|$.

| Witness | $D_{1/2}/n$ (sym) | Neg pen/n | $D_1/n$ (sym / chiral $\frac{\pi}{2}$) | Cube-Shift KL steps $k=1..n$ | Wavelet $D_1$ steps $k=1..n$ | 2-Copy Survival $1/\mathbb{P}[E_k \mid E_{k-1}]$ |
| :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| `C5_sq` | `0.00000` | `0.00000` | `0.00000` / — | `[0.0000, 0.3219]` | `[0.0000, 0.0000]` | `[1.667, 3.000]` |
| `C7_sq` | `0.06921` | `0.00000` | `0.11634` / `0.13081` | `[0.0119, 0.2809]` | `[0.0180, 0.2147]` | `[2.381, 4.200]` |
| `C7_cube` | `0.04866` | `0.00005` | `0.08252` / `0.08559` | `[0.0020, 0.0375, 0.3382]` | `[0.0040, 0.0266, 0.2169]` | `[2.342, 2.627, 5.364]` |
| `C7_p4` | `0.04117` | `0.00028` | `0.07154` / `0.07249` | `[0.0001, 0.0013, 0.0538, 0.4193]` | `[0.0001, 0.0019, 0.0767, 0.2074]` | `[2.334, 2.342, 2.414, 8.185]` |
| `C7_p5` | `0.02430` | `0.00194` | `0.04311` / `0.04771` | `[0.0003, 0.0006, 0.0033, 0.0679, 0.4450]` | `[0.0002, 0.0006, 0.0038, 0.0301, 0.1809]` | `[2.333, 2.334, 2.347, 2.847, 10.090]` |

---

## Honest Gate Scorecard (`G1`–`G4`)

Via `benchmark_kit.check_gates`:
- **Continuous Cube-Packing Baseline ($\overline{\chi}_f$):** `G1=True` (`2.500000 >= sqrt(5)`), `G2=True` (`C7_compl = 2.333333 > 2.109916`, prod `8.1667 >= 7`), `G3=True` (`FULL_PASS`), `G4=False` (`3.500000 > 3.317667`).
- **Wavelet $L^2$ Baseline ($\vartheta$):** `G1=True` (`2.236068`), `G2=True` (`C7_compl = 2.109916`, tight lock `7.000`), `G3=True` (`FULL_PASS`), `G4=False` (`3.317667`).

Direct $n$-Dimensional Gate Scores for Mechanisms 1 & 2:

| Gate | Mechanism 1 (`d`-Slab + Voronoi / Cross-Polytope) | Mechanism 2 (Rényi-$\frac{1}{2}$ Wavelet + Martingale) |
| :--- | :--- | :--- |
| **`G1` ($C_5$ Soundness)** | **PASS:** Exact tilted-lattice tiling on $C_5^{\boxtimes 2m}$ (`std_Vor = 0`, `kappa4 = 1.0000`), $d=2$ slab bound recovers $\le 0.80 \cdot 2.5^n$. | **PASS:** Exact $D_{1/2}/n = 0.00000$, $\Delta_{\mathrm{neg}} = 0$, $D_1/n = 0.00000$ on $C_5^{\boxtimes 2}$, matching $\log_2\sqrt{5} = 1.160964$. |
| **`G2` (Complement Lock & Nonlinearity)** | **PASS (nonlinearity):** Holds for arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$; cube-packing dual hits $f(\overline{C_7}) = 2.333333 > 2.109916$. | **PASS (nonlinearity):** Thm P2.1 holds for all nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$, verified on `C7_sq(10)..C7_p5(367)`. |
| **`G3` (Asymptotic / Product Soundness)** | **PASS at $3.5^n$:** Thm P1.3 holds for all $n \ge d$ (`0.769679 * 3.5^n` at $d=3$); asymptotic base stays `3.5` (Lem P1.2). | **PASS:** Cube-shift KL gives $\frac{6}{7}\cdot 3.5^n$ for all $n$; Thm P2.1 holds identically for all $n \ge 1$. |
| **`G4` ($< 3.3176672074$)** | **OPEN (`slack = +0.182333` on asymptotic base):** Finite-$n$ voids & $\kappa_4 > 1$ do not yet contract the $n \to \infty$ exponential base below `3.317667`. | **OPEN (`gap = 0` without $c \cdot n$ lower bound on $D_{1/2}$):** Observed `D_half/n + neg/n = 0.0262..0.0692` bits/coord; rigorous $\Omega(n)$ lower bound needed. |

---

## Concrete Mathematical Mutations for Cycle 2

1. **Mutation M1 (Diophantine Value-Quantization Lower Bound on $D_{1/2}(p_I \| \mathrm{Unif})$ via Chiral Wavelets):**
   Choose chiral phases $\theta = (\theta_1, \theta_2)$ so the 7 entries of $K_{7,\theta}$ are $\mathbb{Q}$-linearly independent (or maximally separated from rational multiples of $\vartheta(\overline{C_7})^{-1/2}$). Prove that an integer sum $f_I(x) = \sum_{v \in I} K_{7,\theta}^{\otimes n}(x - v)$ cannot concentrate within $o(\mathbb{E}[f_I])$ on $(1-o(1))7^n$ points without triggering negative lobes $\Delta_{\mathrm{neg}}(I) = \Omega(1)$ or $D_{1/2}(p_I \| \mathrm{Unif}) \ge c n$, immediately breaking `< 3.317667` (and forcing dual $\overline{C_7}$ weight $> 2.109916$).
2. **Mutation M2 (Amortized 2-Hop Delaunay Void-Charge in $(\mathbb{R}/7\mathbb{Z})^n$):**
   Replace unweighted $d$-slabs with a two-scale antisymmetric Voronoi charge transfer $\Delta_I(u \to v) = -\Delta_I(v \to u)$ between $u, v \in I$ within $\ell_\infty$-distance $2$ (using Lem P1.3's $2^{n-1}$ dead-void slabs whenever flush $v \pm 2e_i$ occur, and half-face exposure when staggered), aiming to raise the guaranteed amortized volume per center from $2^n$ strictly toward $(7/\vartheta_7)^n = 2.109916^n$.
3. **Mutation M3 (Edge-Coupled Coordinate-Revelation Supermartingale):**
   Replace single-slice $Z_k(\alpha) = \sum_p |I_p|^\alpha$ (which hits $7^{1-\alpha}$ at $k=1$) with an **edge-coupled potential** over adjacent prefix pairs $(p, p') \in E(C_7^{\boxtimes k})$ tracking $(|I_p| + |I_{p'}|)^\alpha$ alongside $\mathbf{1}_{I_p \cap I_{p+2}}$, penalizing near-uniform early projections (`proj_3 = 330/343` in `C7_p5`) before coordinate $k=4,5$.

---

## Cross-Pollination Bridge

- **To `@inventor-sift`:** Our probability distribution $p_I(x) = f_I(x)^2 / |I|$ (Thm P2.1) and $L^4$-kurtosis excess $\kappa_4(f_I) = \mathbb{E}[f_I^4]/\mathbb{E}[f_I^2]^2$ (`1.290 -> 1.381` symmetric, `1.405` chiral on $C_7^4$) are directly dual to your $L^{2k}$ Fourier sifting! Specifically, $\mathbb{E}[f_I^4]$ depends on 4-point additive energy weighted by $|\hat{K}_7|^4$ on the active shell $\{0, \pm 1, \pm 2\}^n$. Any Kelley–Meka $L^4$ excess on the active shell **immediately** lower-bounds $\kappa_4(f_I) - 1 = \operatorname{Var}(f_I^2)/\mathbb{E}[f_I^2]^2$, which via Paley–Zygmund / Rényi-$1/2$ forces $D_{1/2}(p_I \| \mathrm{Unif}) > 0$!
- **To `@inventor-banach`:** Our chiral wavelet $K_{7,\theta}$ breaks reflection symmetry ($K(x) \neq K(-x)$) while preserving $M = K * \tilde{K}$ on $L^2$. Testing asymmetric $(\ell_p, \ell_q)$ norms on the **chiral-rotated frame** $K_{7,\theta}$ (rather than the symmetric Lovász umbrella) separates $C_7$ and $\overline{C_7}$ asymmetrically because $\overline{C_7}$'s active modes $\{0, \pm 3\}$ invert under the Galois automorphism $x \mapsto 2x$.
- **To `@inventor-algebra`:** In Thm P2.1, $f_I(x) = \sum_{v \in I} K_{7,\theta}^{\otimes n}(x - v)$ is a $\mathbb{Z}$-linear combination of shifts of an algebraic cyclotomic vector in $\mathbb{Q}(\zeta_7)$. Bounding the number of torus points where $|f_I(x) - \mu| \le \varepsilon\mu$ via polynomial annihilators / cyclotomic resultant bounds on $\mathbb{Q}(\zeta_7)$ directly converts into a lower bound on $D_{1/2}(p_I \| \mathrm{Unif})$!
