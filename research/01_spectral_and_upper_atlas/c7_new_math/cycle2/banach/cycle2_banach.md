# Cycle 2 Report — Track Banach (`@inventor-banach`)

**Objective:** Implement Cycle 1 Critic Repairs 1 & 2 (`cycle1/critic/critic_banach.md`, `cycle2/CYCLE2_PLAN.md`): (1) drop $\eta_2 < 1$ scaling (`m^{\eta_2} < m` broke $\overline{K_m}$), and construct diagonal-preserving ($f(\overline{K_m}) = m$ exact) FitzGerald–Horn fractional-Schur ($r \in (1, 2)$) and non-PSD Banach functors passing `G1`–`G3`; (2) project out $z_I^\parallel$ onto $z_I^\perp$ (`= 0` on `C5_sq(5)`) to unlock $q \neq 2$ and $(\ell_1, \ell_\infty)$ orthogonal spread on arbitrary nonlinear independent sets $I \subset (\mathbb{Z}/7\mathbb{Z})^d$.

**Verification Script:** [`verify_cycle2_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/banach/verify_cycle2_banach.py) — verified standalone under `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error` in **`3.78s`**, exit `0`, zero warnings, using [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py), [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py), and `@lab-coder`'s [`probe_fractional_schur.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/coder/probe_fractional_schur.py) & [`probe_galois_wavelet.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/coder/probe_galois_wavelet.py).

---

## 1. Invention 2.1A — Exact FitzGerald–Horn Fractional-Schur Capacity $\vartheta_{\mathrm{FH}}^{(r)}(G)$ ($r \in (1, 2)$)

Eliminating all $\eta < 1$ scaling, define for $r \in (1, 2)$ the **FitzGerald–Horn Fractional-Schur Cone**:
$$\mathcal{F}_n^{(r)} := \left\{ M \in \mathbb{R}_{\ge 0}^{n \times n} : M = M^\top,\; M \succeq 0,\; M^{\circ r} \succeq 0 \right\},$$
and the **FitzGerald–Horn Graph Capacity**:
$$\vartheta_{\mathrm{FH}}^{(r)}(G) := \inf \left\{ F_{\mathrm{Lov}}(M) : M \in \mathcal{M}_+(G),\; M \in \mathcal{F}_{|V|}^{(r)} \right\}, \qquad F_{\mathrm{Lov}}(M) = \inf\{t : t M \succeq J\} = \mathbf{1}^\top M^+ \mathbf{1}.$$

### Exact Theorems (Verified)
1. **Calibration ($f(\overline{K_m}) = m$, $f(K_2) = 1$, $f(G) \le \bar{\chi}(G)$):** Since $I_m^{\circ r} = I_m \succeq 0$ and any clique-cover block matrix $M_{\mathrm{cc}} = \bigoplus_c J_{|C_c|}$ satisfies $M_{\mathrm{cc}}^{\circ r} = M_{\mathrm{cc}} \succeq 0$, we have $\vartheta_{\mathrm{FH}}^{(r)}(\overline{K_m}) = m$ (verified for $m \in \{2,3,5,7\}$), $\vartheta_{\mathrm{FH}}^{(r)}(K_2) = 1$, and $\alpha(G) \le \vartheta(G) \le \vartheta_{\mathrm{FH}}^{(r)}(G) \le \bar{\chi}(G)$ for all $G$.
2. **Exact `G3` ($\boxtimes$-Submultiplicativity):** If $M_1 \in \mathcal{M}_+(G) \cap \mathcal{F}_{|V_1|}^{(r)}$ and $M_2 \in \mathcal{M}_+(H) \cap \mathcal{F}_{|V_2|}^{(r)}$, then $(M_1 \otimes M_2)^{\circ r} = M_1^{\circ r} \otimes M_2^{\circ r} \succeq 0$, so $M_1 \otimes M_2 \in \mathcal{M}_+(G \boxtimes H) \cap \mathcal{F}_{|V_1||V_2|}^{(r)}$ and $\vartheta_{\mathrm{FH}}^{(r)}(G \boxtimes H) \le \vartheta_{\mathrm{FH}}^{(r)}(G)\,\vartheta_{\mathrm{FH}}^{(r)}(H)$.
3. **Asymmetric FitzGerald–Horn Separation (`C7` vs `C7_compl`):** On $C_5$ and $C_7$, Lovász's optimal $G_u$ has a single positive edge value ($0.618034$, $0.554958$), so $G_u^{\circ r}$ stays strictly PSD for all $r \in (1, 2)$ ($\vartheta_{\mathrm{FH}}^{(r)}(C_5) = \sqrt{5}$, $\vartheta_{\mathrm{FH}}^{(r)}(C_7) = 3.317667$). On $\overline{C_7}$, $G_u$ has two distinct edge values (`0.801938`, `0.356896`), causing $G_u^{\circ r}$ to break PSD (`min_eig = -0.028178` at $r=1.50$) and forcing $\vartheta_{\mathrm{FH}}^{(r)}(\overline{C_7}) > \vartheta(\overline{C_7}) = 2.1099162642$ strictly:
   - Exact circulant sweep: `r=1.10 -> 2.115315`, `r=1.25 -> 2.119414`, **`r=1.37 -> 2.120698 (+0.010782)`**, `r=1.50 -> 2.120184`, `r=1.75 -> 2.116594`, `r=1.95 -> 2.111486`.
4. **Full `benchmark_kit.py` + `gate_harness.py` (`r = 1.37`, default `eps = 1e-6`):**
   - `K2=1.000000`, `C5=2.236068` (`G1=True`), `C7=3.317667`, **`C7_compl=2.120355`** (`G2`: `C7*C7c=7.034634 >= 7`, `C7c > TH7c=True`), `C5_sq=5.000000`, `C7_sq=11.006916`, `Gilbert32=5.333333`, `Haemers27=9.000000`, `Schlafli27=3.000000`, all 9 pairs pass `G3` (`C7*C7_compl=7.034634`, `C5*C7_compl=4.741259`, `C7_compl*C7_compl=4.495906`, `K2*C7_compl=2.120356`), **`harness = FULL_PASS`** (`3.64s`).

---

## 2. Invention 2.1B — Non-PSD Fractional-Schur Audit (`omega_FH`, `shifted_lov`, `Phi_{p->q}`, `theta_{2,alpha}^{eig}`)

1. **Primal Dual-FH $\omega_{\mathrm{FH}}^{(1.5)}(G)$ and Exact $C_7^{\boxtimes 2}$ Snap:**
   Restricting Lovász's primal SDP to $W \in \mathcal{W}_+(G)$ with $W \succeq 0$ and $W^{\circ 1.5} \succeq 0$ preserves $\omega_{\mathrm{FH}}^{(1.5)}(\overline{K_m}) = m$, $\omega_{\mathrm{FH}}^{(1.5)}(C_5) = \sqrt{5}$, and $\omega_{\mathrm{FH}}^{(1.5)}(\overline{C_7}) = 2.109916$, while dropping 1-copy $C_7$ to **`3.301500 < 3.317667`** (by exact duality $\omega_{\mathrm{FH}}^{(r)}(C_7) = 7 / \vartheta_{\mathrm{FH}}^{(r)}(\overline{C_7})$). **However (`G3` catch):** exact 7-orbit circulant optimization on $C_7^{\boxtimes 2}$ yields **$\omega_{\mathrm{FH}}^{(1.5)}(C_7^{\boxtimes 2}) = 11.006916 = \vartheta(C_7)^2$** (`3.317667` per copy) because mixed non-edge orbits `(1,2)` and `(1,3)` absorb the indefiniteness (`product W^{\circ 1.5} min_eig = -0.080665`), and `omega_FH(C7) * omega_FH(C7_compl) = 6.966 < 7` violates `G2`.
2. **Synthesis of `@lab-coder`'s [`probe_fractional_schur.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/coder/probe_fractional_schur.py) Sweeps:**
   - **Shifted-PSD $G_u^{\circ r}$ ($r \in (0.5, 2.0)$):** Preserves $f(\overline{K_m}) = m$, keeps `C5=2.236068, C7=3.317667` for $r < 1$ while pushing `C7_compl` up (`2.12998..2.31462`), and inflates all three for $r > 1$ (`C7_compl = 2.48963` at $r=1.5$), **yet violates `G3`** (`shiftLov(C7*C7_compl) = 9.7558 > 9.5397` at $r=1.5$; `C5_sq = 5.4886 > 5.0` at $r=0.7$) because the diagonal shift $(-\lambda_{\min}(X_1 \otimes X_2))_+$ scales with $\lambda_{\max}(X_2) \cdot (-\lambda_{\min}(X_1))$.
   - **Banach $\Phi_{p \to q}(Z)$ (`1 <= p <= q`):** At `(1.5, 3.0)`, `C5 = 2.09233 < sqrt(5)` falsifies `G1`/`G3` because the dual affine space $\mathcal{Z}(G)$ (`Z_{ii}=1, Z_{ij}=1` on non-edges) is not $\otimes$-closed when $Z_{ij} < 1$ on edges.
3. **Representation-Space Gauge $\vartheta_{2,\alpha}^{\mathrm{eig}}(G)$:** Acting in the spectral eigenbasis $M = Q \Lambda Q^\top$ (with sign-aligned $Q^\top \mathbf{1} \ge 0$) enforces $f(\overline{K_m}) = m$, $f(K_2) = 1$, $f(C_5) = \sqrt{5}$ exact (`G3` preserved).

---

## 3. Invention 2.2 — Direct $n$-D Projected $z_I^\perp$ Orthogonal Spread & Banach $(\ell_1, \ell_2, \ell_4, \ell_\infty)$ Duality

Fixing Cycle 1 Catch #2 (`par_frac ~ 0.90` on raw $z_I$), we project out the handle component $z_I^\parallel = z_I[0] e_0$ onto the orthogonal umbrella residual **$z_I^\perp := z_I - z_I[0] e_0 \in \mathbb{R}^{r^d - 1}$**, verifying exact Banach $(\ell_1, \ell_\infty)$ duality $\|z_I^\perp\|_2^2 \le \|z_I^\perp\|_1 \|z_I^\perp\|_\infty$:

| Witness | $N = |I|$ | $d$ | $\|z_I^\perp\|_2^2 / N$ | $(\|z_I^\perp\|_1 / \|z_I^\perp\|_2)^{1/d}$ | $(\|z_I^\perp\|_4 / \|z_I^\perp\|_2)^{1/d}$ | $(\|z_I^\perp\|_\infty / \|z_I^\perp\|_2)^{1/d}$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `C5` | 2 | 1 | 0.10557 | 1.26007 | 0.95370 | 0.95106 |
| `C5_sq` | 5 | 2 | **0.00000** | **`z_I^perp == 0` EXACT** | **`0.00000`** | **`0.00000`** |
| `C7` | 3 | 1 | 0.09575 | 1.78853 | 0.79748 | 0.70189 |
| `C7_sq` | 10 | 2 | 0.09148 | 2.00029 | 0.75155 | 0.65129 |
| `C7_cube` | 33 | 3 | 0.09632 | 2.04297 | 0.73453 | 0.61464 |
| `C7_p4` | 108 | 4 | 0.10856 | 2.08866 | 0.73284 | 0.64193 |
| `C7_p5` | 367 | 5 | 0.08693 | **2.12112** | **0.72299** | 0.67229 |
| `C7_compl` | 2 | 1 | 0.05210 | 1.19745 | 0.97559 | 0.97493 |
| `C7_compl_sq` | 4 | 2 | 0.10148 | 1.38027 | 0.89978 | 0.82468 |
| `C7_compl_p4` | 17 | 4 | 0.14220 | 1.51989 | 0.83026 | 0.74997 |

- **Exhaustive `1,016`-Orbit Census of `C7^3(33)`:** Every single nonlinear 33-set in $C_7^{\boxtimes 3}$ obeys:
  - $(\|z_I^\perp\|_1 / \|z_I^\perp\|_2)^{1/3} \in [1.96393, 2.12680]$ (mean `2.07154` vs ambient ceiling $\sqrt{5} \approx 2.23607$),
  - $(\|z_I^\perp\|_4 / \|z_I^\perp\|_2)^{1/3} \in [0.70995, 0.76897]$ (mean `0.73216`),
  - $(\|z_I^\perp\|_\infty / \|z_I^\perp\|_2)^{1/3} \in [0.56800, 0.71980]$ (mean `0.63218`).
- **Interpretation:** Projecting onto $z_I^\perp$ eliminates the `par_frac ~ 0.90` bottleneck completely (`C5_sq` vanishes identically), exposing that optimal $C_7^d$ independent sets spread almost uniformly across all $5^d - 1$ orthogonal umbrella modes (`||z_perp||_1/||z_perp||_2` hits `2.121^d` at $d=5$ while `||z_perp||_4/||z_perp||_2` decays at `0.723^d`).

---

## 4. Honest Gate `G1`–`G4` Scoreboard

| Candidate | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($C_7 \overline{C_7} \ge 7$, $\overline{C_7} > 2.109916$) | `G3` ($\boxtimes$-submult / $n\to\infty$) | `G4` ($C_7 < 3.317667$) | `gate_harness` |
| --- | --- | --- | --- | --- | --- |
| **2.1A: $\vartheta_{\mathrm{FH}}^{(1.37)}$** | **PASS** (`2.236068 = sqrt(5)`, `K_m=m`) | **PASS** (`7.03463 >= 7`, `C7c=2.120355 > TH7c`) | **PASS** (exact $\forall G, H$) | **FAIL** (`3.317667`) | **`FULL_PASS`** |
| **2.1B: $\omega_{\mathrm{FH}}^{(1.5)}$** | **PASS** (`2.236068`) | **FAIL** (`6.966 < 7`, `C7c=2.109916`) | **FAIL** (`C7^2` snaps to `11.006916`) | 1-copy `3.3015` (snaps!) | N/A |
| **2.2: $n$-D $z_I^\perp$ Spread** | `C5_sq = 0` exact | Separates all `1,016` `C7^3(33)` orbits | Extensive $d \to \infty$ functional | No $\Omega(n)$ lower bound on $\|z_I^\perp\|_2^2$ yet | N/A ($n$-D) |

---

## 5. Cycle 3 Mathematical Mutations & Cross-Pollination Bridge

1. **Mutation M1 (Non-Linear Cone Interpolation Outside $\mathrm{PSD}_n$):** $\vartheta_{\mathrm{FH}}^{(r)}$ breaks Hilbert self-duality (`C7_compl = 2.120698 > 2.109916`) with `f(\overline{K_m}) = m` and `FULL_PASS`, while $\omega_{\mathrm{FH}}^{(1.5)}$ breaks `3.317667` on $C_7$ (`3.3015`) before snapping on $C_7^{\boxtimes 2}$'s `(1,2), (1,3)` orbits. **Cycle 3 Target:** Use **multi-copy / block-level** FitzGerald–Horn constraints on $W \in \mathcal{W}(C_7^{\boxtimes k})$ coupled to an outer $\boxtimes$-submultiplicative Banach cross-norm, OR analyze whether a **matrix-monotone / operator-convex** Hadamard functional beats `M_1 \otimes M_2` mixing on `(1,2), (1,3)`.
2. **Mutation M2 (Turning $z_I^\perp$ $(\ell_1, \ell_\infty)$ Spread into an $\Omega(n)$ Deficit Bound):** Pair $\|z_I^\perp\|_2^2 \le \|z_I^\perp\|_1 \|z_I^\perp\|_\infty$ with a dual upper bound on $\|z_I^\perp\|_\infty$ (which peaks on pure `mode-1` Fourier coordinates `[2,1,2,1,2]` on `C7_p5`) or `||z_I^\perp||_4 / ||z_I^\perp||_2 <= 0.73^d`.
3. **Cross-Pollination Bridge:**
   - **To `@inventor-algebra` & `@inventor-packing`:** In `@lab-coder`'s [`probe_galois_wavelet.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle2/coder/probe_galois_wavelet.py), `f_I^{(\sigma_2)}` explodes at `L2_rate = 1.85778 -> 1.74418` (`+0.894 -> +0.803` bits/coord) while our `z_I^\perp` has `(||z_perp||_1/||z_perp||_2)^{1/d} = 2.000 -> 2.121` (`0` on `C5_sq`). Notice $z_I^\perp$ weights modes `{1, 2}` by `(w_1=1.6920, w_2=0.7530)`, whereas the Galois conjugate $\sigma_2$ swaps active modes to `{2, 3}` with exploding weights! Coupling `z_I^\perp` with `f_I^{(\sigma_2)}` (`||f_I^{(\sigma_2)}||_2^2 = ||z_I^{(\sigma_2)}||_2^2`) directly links algebraic integer Galois norm integrality to Banach $(\ell_1, \ell_4)$ umbrella spread.
   - **To `@inventor-sift`:** Since $z_I^\perp$ is literally the $w$-weighted Fourier projection of `Bool-Boot`'s active complement $f_{\mathcal{A}}$ onto $\{0, 1, 2, 5, 6\}^d \setminus \{0\}$, our observed `(||z_I^\perp||_4 / ||z_I^\perp||_2)^{1/d} <= 0.769` across all `1,016` $C_7^3(33)$ orbits (`0.723` at `d=5`) measures the exact anti-concentration of active-shell Boolean leakage across $k$-coordinate fibers.
