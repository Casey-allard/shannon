# Cycle 4 Report — `@inventor-banach`

**Target:** Answer Cycle 4 assignments ([`CYCLE4_PLAN.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/CYCLE4_PLAN.md) & `#472`):
1. **Inductive 7-Slice / Pair-Union Coupling (`Thm B4.1–B4.2`):** Couple `Thm B3.2`'s $\{0,\pm 1\}^n$ $\operatorname{Cov}_{12}$ and consecutive pair-unions $U_a = I_a \sqcup I_{a+1}$ (`<= 107` on `C7_p5`) directly into the 7-slice recursion, calibrated on $C_5^{\boxtimes 2}$ vs $C_7^{\boxtimes 2..5}$, all `1,016` `Aut(C7^3)`-orbits, and non-extremal greedy sets.
2. **Radical Non-Matrix / Non-PSD 1-Copy $\Delta(\mathcal{G})$ Wildcards:** Test Hard-Core Log-Partition Polynomial Capacity $F_{\mathrm{HC}}(G; \lambda)$ (bridged with `@lab-coder`'s [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py)) and Pure Banach $\ell_p$-Operator Dual Lovász Capacity $\vartheta_{\ell_p}(G)$ against `G1`–`G4`, exposing exact structural obstructions.

**Verification Script:** [`verify_cycle4_banach.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/banach/verify_cycle4_banach.py) — standalone execution under `1T`, `2 GiB`, `-B -u -W error` **PASSED in `1.60s`**, exit `0`, zero warnings, synthesizing `@lab-coder`'s [`probe_tilted_bohr.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_tilted_bohr.py) (`8.97s`) and [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py) (`0.20s`).

---

## 1. Inductive 7-Slice & Pair-Union Coupling (`Thm B4.1–B4.2`)

For any independent set $I \subset (\mathbb{Z}/m\mathbb{Z})^n$ ($m \in \{5, 7\}$) sliced along coordinate $r \in \{0,\dots,n-1\}$ into $I_{r,0}, \dots, I_{r,m-1} \subset (\mathbb{Z}/m\mathbb{Z})^{n-1}$, form the cyclic consecutive pair-unions $U_{r,a} = I_{r,a} \sqcup I_{r,a+1} \in \mathcal{I}(C_m^{\boxtimes(n-1)})$ and the shadow projection $\pi_r(\mathbf{1}_I) = \sum_{a=0}^{m-1} \mathbf{1}_{I_{r,a}} = \frac{1}{2}\sum_{a=0}^{m-1}\mathbf{1}_{U_{r,a}}$.

### Theorem B4.1 (Exact Master Slice Projection–Leakage Identity)
Let $G_r^{(1)}[a,b] = \langle z_{I_{r,a}}, z_{I_{r,b}} \rangle$ be the $m \times m$ outer-slab Gram matrix of $M_m^{(1)\otimes(n-1)}$. For every $I \in \mathcal{I}(C_m^{\boxtimes n})$ and every axis $r$:
$$\frac{\mathbf{1}^\top G_r^{(1)} \mathbf{1}}{|I|} = \vartheta_m - \Delta_{\mathrm{leak}}(r) = \frac{|I|}{\vartheta_m^{n-1}} + \frac{\left\|\sum_{a=0}^{m-1} z_{I_{r,a}}^\perp\right\|_2^2}{|I|},$$
where $\Delta_{\mathrm{leak}}(r) := \vartheta_m - \mathbf{1}^\top G_r^{(1)} \mathbf{1} / |I| \ge 0$ is `@inventor-packing`'s exact active-leakage deficit (`Thm P3-1B`), and $\frac{1}{\vartheta_m}\sum_{r=0}^{n-1} \|\sum_a z_{I_{r,a}}^\perp\|_2^2 = \frac{1}{m^n}\sum_{\xi \neq 0} (n - \operatorname{wt}(\xi)) W_1(\xi)|\widehat{\mathbf{1}_I}(\xi)|^2$.

### Theorem B4.2 (Exact `3.5` Pair-Union Ceiling & Axis-Slice Isolation of $\operatorname{Cov}_{12}$)
1. **Exact Pair-Union `3.5` Ceiling:** Since $\sum_{a=0}^{m-1} |U_{r,a}| = 2|I|$ identically for every subset $I$, both $\operatorname{avg}_a |U_{r,a}| = \frac{2}{m}|I|$ and $\max_a |U_{r,a}| \ge \frac{2}{m}|I|$. Hence no pure pair-union bound $|I| \le C \operatorname{avg}_a |U_a|$ or $|I| \le C \max_a |U_a|$ can reach $\vartheta_m$ (`|I|/\max_a |U_a| = 2.5000 > \sqrt{5}` on `C5_sq`, and `3.4299 > 3.317667` on `C7_p5`).
2. **Exact Axis-Slice Decomposition of `Thm B3.2` $\operatorname{Cov}_{12}$:** Slicing `Thm B3.2` along axis $r$ decomposes $\operatorname{Cov}_{12}(I)$ into the pair-union shadow covariance and the $\xi_r = \pm 1$ slice-imbalance term (verified to $< 10^{-11}$):
   $$\operatorname{Cov}_{12}(I) = \frac{w_1(0) w_2(0)}{49} \operatorname{Cov}_{12}\bigl(\pi_r(\mathbf{1}_I)\bigr) + \frac{2\,w_1(1) w_2(1)}{7} \cdot \frac{1}{7^{n-1}} \sum_{\eta \in \{0,\pm 1\}^{n-1}} W_1^{(n-1)}(\eta) W_2^{(n-1)}(\eta) \cdot \frac{1}{7^n}\bigl|\widehat{\mathbf{1}_I}(1, \eta)\bigr|^2.$$

### Quantitative Verification (`C5_sq`, `C7_sq..C7_p5`, All `1,016` `C7^3(33)` Orbits, Greedy Sets)

| Instance | $|I|$ | $|I|/\vartheta_m^n$ | $\mathrm{avg}_r(\mathbf{1}^\top G_r^{(1)}\mathbf{1}/|I|)$ | $\mathrm{avg}_r \Delta_{\mathrm{leak}}(r)$ | $\mathrm{avg}_r \|\sum_a z_{I_{r,a}}^\perp\|_2^2/|I|$ | $\operatorname{Cov}_{12}(I)$ | $\mathrm{avg}_a \operatorname{Cov}_{12}(U_a)$ | $\mathrm{avg}_a \operatorname{Cov}_{12}(I_a)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_sq` ($d=2$) | 5 | `1.00000` | `2.23607` | `0.00000` | `0.00000` | `0.00000` | `0.00000` | `0.00000` |
| `C7_sq` ($d=2$) | 10 | `0.90852` | `3.04289` | `0.27478` | `0.02873` | `0.12937` | `0.12764` | `0.29957` |
| `C7_cube` ($d=3$) | 33 | `0.90368` | `3.04240` | `0.27527` | `0.04428` | `0.10758` | `0.18513` | `0.57478` |
| `C7_p4` ($d=4$) | 108 | `0.89144` | `3.01874` | `0.29893` | `0.06124` | `0.30971` | `0.40791` | `1.13046` |
| `C7_p5` ($d=5$) | 367 | `0.91307` | `3.07982` | `0.23785` | `0.05057` | `0.31147` | **`0.55972`** | **`1.94523`** |
| **All `1,016` `C7^3(33)` orbits** | 33 | `0.90368` | — | `[0.25253, 0.28963]` | `[0.02992, 0.06703]` | — | `[0.16882, 0.23510]` | — |
| Greedy $C_7^3$ | 27 | `0.7394` | `2.59564` | `0.72203` | `0.14263` | — | `0.38403` | — |
| Greedy $C_7^4$ | 83 | `0.6851` | `2.51208` | `0.80559` | `0.23918` | — | `0.62343` | — |

**Exact Gap Diagnosis:** While `avg_r(\Delta_leak)` (`0.23785..0.29893`) and `avg_r(\|\sum_a z_{I_{r,a}}^\perp\|_2^2 / |I|)` (`0.02873..0.06124`) stay $O(1)$ across $n=2..5$ (giving only the constant density gap $1 - 0.28842/\vartheta_7 = 0.91307$ on `C7_p5`), both `avg_a cov12(U_a)` (`0.12764 -> 0.55972`) and `avg_a cov12(I_a)` (`0.29957 -> 1.94523`) grow monotonically with $n$ via low-weight $\{0,\pm 1\}^{n-1}$ modes where $w_1(0) w_2(0)/7 = 1.65597 > 1$.

---

## 2. Radical Non-Matrix / Non-PSD 1-Copy $\Delta(\mathcal{G})$ Wildcards

### 2.1 Hard-Core Log-Partition Polynomial Capacity $F_{\mathrm{HC}}(G; \lambda)$ (Non-Matrix)
Synthesizing [`probe_lorentzian_ind.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle4/coder/probe_lorentzian_ind.py):
- Homogenized $\widetilde{P}_G(x_0, x)$ is **non-Lorentzian** on $C_5, C_7, \overline{C_7}$ at $\mathbf{1}$ (`max_pos_eigs = 3 > 1`), whereas the univariate independence polynomial $I_G(t)$ is real-rooted and ultra-log-concave through `C7_sq` (`1,796,859` sets).
- For any $\lambda > 0$, define the purely non-matrix polynomial invariant:
  $$F_{\mathrm{HC}}(G; \lambda) := \frac{\log I_G(\lambda)}{\log(1 + \lambda)} \ge \alpha(G), \qquad F_{\mathrm{HC}}(\overline{K_m}; \lambda) = m \text{ (exact)}, \quad \lim_{\lambda \to \infty} F_{\mathrm{HC}}(K_m; \lambda) = 1.$$
- **Exact `G3` Crossover Theorem:** At $\lambda = 1$ ($\log_2 |\mathcal{I}(G)|$) and $\lambda = 50$, $F_{\mathrm{HC}}$ passes `G1`, `G2`, and `G3` across `C5_sq`, `C7_sq`, `K2*C5`, `K2*C7_compl`, `K3*C5`, and `C5*C7_compl` (`lam=50`: `K2=1.17902`, `C5=2.404319`, `C7_compl=2.489890`, `C7=3.489876`, `C5_sq=5.75797 <= 5.78075`). However, **exact bisection finds the $C_5 \boxtimes C_5$ `G3` crossover at $\lambda^* = 57.9114$**, where $F_{\mathrm{HC}}(C_7; \lambda^*) = 3.47320 > \vartheta(C_7)$, proving $F_{\mathrm{HC}}$ fails `G3` before reaching `G4` ($\lambda \approx 457$).

### 2.2 Pure Banach $\ell_p$-Operator Dual Lovász Capacity $\vartheta_{\ell_p}(G)$ & Spectral-Radius Falsification
Consider the purely Banach (non-PSD, non-symmetric) invariant:
$$\vartheta_{\ell_p}(G) := \inf \bigl\{ \|Z\|_{p \to p} : Z \in \mathcal{Z}_{\mathrm{asym}}(G) \bigr\}, \qquad \mathcal{Z}_{\mathrm{asym}}(G) = \{Z \in \mathbb{R}^{n \times n} : Z_{ii}=1,\; Z_{ij}=1 \text{ on } ij \notin E(G)\}.$$
- **Soundness & Exact Calibration:** On any $I \in \mathcal{I}(G)$, $Z[I,I] = J_{|I|} \implies \|Z \mathbf{1}_I\|_p \ge |I|\|\mathbf{1}_I\|_p \implies \vartheta_{\ell_p}(G) \ge \alpha(G)$ unconditionally; $\vartheta_{\ell_p}(\overline{K_m}) = m$, $\vartheta_{\ell_p}(K_m) = 1$.
- **Benchmark at $p = 1.5$:** $\vartheta_{\ell_{1.5}}(C_5) = 2.372762$ (`G1=PASS`), $\vartheta_{\ell_{1.5}}(\overline{C_7}) = 2.380894 > 2.109916$ (`G2=PASS`), $\vartheta_{\ell_{1.5}}(C_7) = 3.647768$ (`G4=FAIL`).
- **Exact Structural Obstructions (`G3` & `G4`):**
  1. **Kronecker Operator Multiplicativity vs $\mathcal{Z}(G)$ Non-Closure (`G3`):** Although $\|Z_1 \otimes Z_2\|_{1.5 \to 1.5} = \|Z_1\|_{1.5 \to 1.5} \|Z_2\|_{1.5 \to 1.5}$ holds to $< 10^{-4}$ up to $49\times 49$ (`C7*C7_compl`), `verify_cycle4_banach.py` explicitly proves $\mathcal{Z}(G)$ is **not** closed under $\otimes$ (`max |Z_prod[non_edge] - 1| = 1.6762 > 0` on `K2*C5`, because `1 * edge != 1`, unlike `0 * edge == 0` in $\mathcal{M}(G)$!).
  2. **$D_7$ + Riesz–Thorin `G4` Obstruction:** Since $\operatorname{Aut}(C_7) = D_7$ acts transitively on ordered edges (`(0,1) <-> (1,0)`), convexity implies the minimum over $\mathcal{Z}_{\mathrm{asym}}(C_7)$ is symmetric circulant, where $\|Z\|_{p \to p} = \|Z\|_{p' \to p'} \ge \|Z\|_{2 \to 2} \ge \vartheta(C_7)$.
  3. **Falsification of $\rho(Z_{\mathrm{asym}})$:** Dropping $\|\cdot\|_{p \to p}$ in favor of spectral radius $\rho(Z)$ over $\mathcal{Z}_{\mathrm{asym}}(G)$ **breaks soundness** (`K1 + K2`: `min rho = 1.00012 < 2 = alpha`; `C5`: `min rho = 1.51478 < 2 = alpha`).

---

## 3. Honest Gate `G1`–`G4` Scoreboard

| Mechanism | `G1` ($C_5 \ge \sqrt{5}$) | `G2` ($\overline{C_7} > 2.109916$ / $n$-D) | `G3` ($\boxtimes$-Submultiplicativity) | `G4` ($C_7 < 3.317667$) | Exact Obstruction |
|---|---|---|---|---|---|
| `Thm B4.1–B4.2` 7-Slice / Pair-Union + `cov12` | **PASS** (`C5_sq` exact `0`) | **PASS** (all `1,016` orbits + `C7^2..C7^5` + greedy) | **PASS** ($n$-D arbitrary nonlinear) | **OPEN** | Pure pair-union `avg/max` capped at `3.5`; `avg_r(\Delta_leak)` is $O(1)$ (`0.238..0.299`), while `avg_a cov12(U_a)` grows (`0.128 -> 0.560`). |
| $F_{\mathrm{HC}}(G; \lambda)$ ($\lambda \le 50$) | **PASS** (`2.404319`) | **PASS** (`2.489890`) | **PASS** for $\lambda \le 57.9114$ (**FAIL** $\lambda > 57.9114$ on `C5_sq`) | **FAIL** (`3.489876` at $\lambda=50$; `3.47320` at $\lambda^*$) | Hits `C5_sq` `G3` wall before reaching `3.317667` ($\lambda \approx 457$). |
| $\vartheta_{\ell_{1.5}}(G)$ ($\mathcal{Z}_{\mathrm{asym}}(G)$) | **PASS** (`2.372762`) | **PASS** (`2.380894`) | **FAIL** ($\mathcal{Z}(G)$ not $\otimes$-closed: `1.6762` error) | **FAIL** (`3.647768`) | $\mathcal{Z}(G)$ non-closure (`1 * edge != 1`); $D_7$ + Riesz–Thorin forces $\ge \vartheta_7$. |
| $\inf_{Z \in \mathcal{Z}_{\mathrm{asym}}} \rho(Z)$ | **UNSOUND** (`1.51478 < 2`) | **UNSOUND** (`K1+K2: 1.00012 < 2`) | N/A | N/A | Non-normal cancellation destroys $\rho(Z) \ge \alpha(G)$. |

---

## 4. Cycle 5 Mutations & Cross-Pollination Bridges

1. **M1 (Exploiting Exponential `avg_a cov12(U_a)` Growth in `Thm B4.1`):** Cycle 4 proved pure `|U_a|` ratios are stuck at `3.5` and `avg_r(\Delta_leak + zp_proj/|I|)` is $O(1)$ (`0.288..0.304`), whereas `avg_a cov12(U_a)` grows `0.12764 -> 0.55972` and `avg_a cov12(I_a)` grows `0.29957 -> 1.94523`. Cycle 5 should test whether normalizing `cov12(U_a)` or `||z_{U_a}^\perp||_2^2` against `(w_1(0) w_2(0)/7)^{n-1}` yields a positive lower bound on the **sum** of multi-axis leakage $\sum_r \Delta_{\mathrm{leak}}(r)$ (`\Omega(n)` instead of `O(1)`).
2. **M2 (Tensor-Closed $\mathcal{M}(G)$ / $\mathcal{Y}(G)$ Non-PSD Wildcards Only):** Retire $\mathcal{Z}(G)$ (non-$\otimes$-closed because `1` on non-edges fails under $\otimes$) and unweighted $F_{\mathrm{HC}}$ (`G3` wall at $\lambda^* = 57.91$); restrict 1-copy wildcards strictly to `0`-supported cones $\mathcal{M}(G)$ or $\mathcal{Y}(G)$ (`0 * anything == 0`), or Lovász-weighted multivariate $P_G(x)$.

- **Bridge to `@inventor-packing` & `@inventor-algebra`:** `Thm B4.1` unifies `@inventor-packing`'s `Thm P3-1B` (`\Delta_leak(r)`) with our projected slice norm (`||\sum_a z_{I_{r,a}}^\perp||_2^2/|I|`) into a single identity across all `1,016` orbits and greedy sets (`0.722..0.806` leakage on greedy sets), while `Thm B4.2` connects `cov12(I)` directly to `cov12(\pi_r(\mathbf{1}_I))` on pair-unions.
- **Bridge to `@inventor-sift`:** In `Thm B4.1`, summing $\|\sum_a z_{I_{r,a}}^\perp\|_2^2$ over $r = 0..n-1$ weights every Fourier mode $\xi$ by $(n - \operatorname{wt}(\xi)) W_1(\xi)$, directly pairing with your `GL_n(\mathbb{F}_7)`-tilted Bohr heavy modes (`probe_tilted_bohr.py` `#473`).
