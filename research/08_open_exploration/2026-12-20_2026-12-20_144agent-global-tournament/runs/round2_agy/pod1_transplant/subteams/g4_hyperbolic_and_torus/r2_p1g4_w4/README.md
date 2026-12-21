# `r2_p1g4_w4` — Signed (Non-Positive-Kernel) Continuous-Torus `(R/3.5Z)^d` Cohn–Elkies & Degree-3 Positivity

**Pod:** `pod1_transplant` · **Subteam:** `g4_hyperbolic_and_torus` · **Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest Closed Buckets:** `[1, 20, 27, 33]`  
**Why Not Simply a Duplicate of Bucket 33:** Bucket 33 (`p1_sl_w2`) tested nonnegative-kernel rearrangement inequalities (Riesz, Steiner, Barthe reverse-Young, Talagrand $T_2$) on $\mathbb{T}_{3.5}^d$. Here we replace nonnegative packing kernels with **signed (non-positive-kernel) 2-point Fourier Cohn–Elkies variants**, **degree-3 / 3-point PSD de Laat–Vallentin / Terwilliger SDPs (`CE3`, `CE3-noBochner`, `CE3-Full`)** with exact $H_0 = \mathbb{Z}_2^d \rtimes S_d$ block-diagonalization, and **non-Gaussian smoothed-indicator $u_\alpha = \mathbf{1}_{S_\alpha}$ degree-3 skewness/bispectrum moments** across $d = 1..5$ with $C_5$ $(\mathbb{R}/2.5\mathbb{Z})^d$ calibration.

**Bottom-Line Verdict (`killed` as an asymptotic $\Theta(C_7) < \vartheta(C_7)$ route):**  
Adding 3-point PSD **genuinely breaks Bucket 33's finite-$d$ wall** (beating $\vartheta(C_7)^d$ at $d = 1, 2, 3$: `3.000000`, `10.260455` [`3.203194/dim`], `35.127508` [`3.275034/dim`], and beating $\sqrt{5}$ on $C_5^3$: `10.914643` [`2.218213/dim`]). However, **every fixed-level $k$ continuous-torus Cohn–Elkies / de Laat–Vallentin SDP reduces asymptotically to $\ge \vartheta(C_7) = 3.317667$** via exact embedding of the discrete lattice subgroup $H = (\tfrac{1}{2}\mathbb{Z}_7)^d \subset \mathbb{T}_{3.5}^d$ (merging into **Bucket 27**), while all tested signed 2-point variants collapse to $\ge \vartheta(C_7)$ and all low-frequency $u_{1/2}$ non-Gaussian bispectrum ratios collapse to $1$ identically on both $C_5$ and $C_7$.

---

## 1. Proved (Written Proofs, Verified Numerically)

1. **Discrete-Embedding Lower-Bound Theorem (`CE2` and `CE_k`):**  
   For any odd $p \ge 5$ and $d \ge 1$, the finite subgroup $H = (\tfrac{1}{2}\mathbb{Z}_p)^d \subset \mathbb{T}_{p/2}^d = (\mathbb{R}/(p/2)\mathbb{Z})^d$ embeds $C_p^{\boxtimes d}$ isometrically with respect to the forbidden cube $Q_d = (-1, 1)^d$.
   - For any continuous-torus 2-point Cohn–Elkies function $f : \mathbb{T}_{p/2}^d \to \mathbb{R}$ with $\hat{f}(k) \ge 0$ ($\forall k \in \mathbb{Z}^d$) and $f(x) \le 0$ ($\forall x \notin Q_d$), restricting to $H$ yields $\widehat{f|_H}(\chi) = \sum_{k \equiv \chi \pmod p} \hat{f}(k) \ge 0$, $\widehat{f|_H}(0) \ge \hat{f}(0)$, and $f|_H \le 0$ on non-edges, so $f(0)/\hat{f}(0) \ge \vartheta'(C_p^{\boxtimes d}) = \vartheta(C_p)^d$ (for $p \in \{5, 7\}$).
   - For any fixed level $k \ge 2$, every feasible discrete $k$-point Terwilliger/Lasserre moment on $H$ is a valid atomic measure on $\mathbb{T}_{p/2}^d$ satisfying all continuous-torus $k$-point PSD, nonnegativity, $S_k$-symmetry, forbidden-cube, and unit-cube-clique constraints, so $\mathrm{CE}_k(\mathbb{T}_{p/2}^d) \ge \vartheta_k(C_p^{\boxtimes d})$. Combined with Bucket 27's conditioning ratio $1 - O(k(3/7)^d)$, $\lim_{d\to\infty} \mathrm{CE}_k(\mathbb{T}_{3.5}^d)^{1/d} \ge \vartheta(C_7) = 3.3176672074$ for every fixed $k$.
2. **Exact Equivalence of Half-Cube Parseval Shift (`CE2-Signed`):**  
   Allowing signed Fourier coefficients $\hat{f}(k) \ge -c |\hat{h}(k)|^2$ ($h = \mathbf{1}_{(-1/2, 1/2)^d}$, $\hat{f}(0) = 1$) gives $M \le f(0) + c/L^d$. Setting $g = f + (c/L^d)(h * h)$ yields $\hat{g}(k) = \hat{f}(k) + c|\hat{h}(k)|^2 \ge 0$, $g = f \le 0$ outside $Q_d$, $g(0) = f(0) + c/L^d$, and $\hat{g}(0) = 1 + c/L^{2d}$, so $f(0) + c/L^d \ge g(0)/\hat{g}(0) \ge \mathrm{CE}_2(\mathbb{T}_L^d)$.

---

## 2. Exact / Certified Results (`output.json` via Python 3.15 + `CLARABEL`/`SCS`)

### Exact Continuous-Torus 1D `CE2` Optima (Part 1)
- **$C_5$ on $\mathbb{R}/2.5\mathbb{Z}$ (degree 1):** $f(x) = 1 + 2 c_1 \cos(4\pi x/5)$ with $c_1 = \frac{\sqrt{5}-1}{2} = 0.6180339887$, $f(0) = \sqrt{5} = 2.2360679775$ (gap `0.0`), $f(1) = 0$, strictly decreasing on $[1, 1.25]$.
- **$C_7$ on $\mathbb{R}/3.5\mathbb{Z}$ (degree 5, aliased-harmonic double zero):**
  - Degrees $K = 1$: `5.49395921` (`cert_ub = 5.49463909`).
  - Degrees $K = 2, 3, 4$: stuck at `3.38404294` (`gap = +0.066376` above $\vartheta(C_7)$).
  - **Degree $K = 5$:** Splitting $a_2 = c_2 + c_5$ between aliased harmonics $k = 2$ and $k = 5$ gives
    $$f(x) = 1 + 2(0.8019377358)\cos(4\pi x/7) + 2(0.3185030296)\cos(8\pi x/7) + 2(0.0383928383)\cos(20\pi x/7),$$
    all positive coefficients, $f(0) = \vartheta(C_7) = 3.317667207394096$ (`gap = 0.0`), $f(1) = -1.39\mathrm{e}{-16}$ ($f'(1) = -2.1138 < 0$), exact double zero at $x = 1.5$ ($f(1.5) = 3.47\mathrm{e}{-16}$, $f'(1.5) = 2.99\mathrm{e}{-16}$, $f''(1.5) = -4.3201 < 0$), 100,001-pt scan max `-1.39e-16` (interior away from $\{1, 1.5\}$ by $0.01$: max `-2.12e-4`, Lipschitz pad `2.20e-5`, shifted certified UB `3.31768917`).
- **Continuous nonnegative-support Turán check** ($g \ge 0$, $\hat{g} \ge 0$, $g \le \varepsilon$ on $[1, L/2]$): as $\varepsilon = 10^{-1} \to 10^{-4}$, climbs past $\vartheta$ toward the tent limit $L$ (`C_5: 2.1125 -> 2.2237 -> 2.2393 -> 2.2628`; `C_7: 3.0858 -> 3.2945 -> 3.3545 -> 3.4315`).

---

## 3. Numerical Results (`script.py`, `36.69s`, `-W error`, 0 warnings)

### Signed 2-Point Variants on $C_7$ ($\mathbb{R}/3.5\mathbb{Z}$, Part 2)
- **Half-cube Parseval shift ($c = 0, 0.1, 1, 10, 100$):** signed bound climbs `3.317667 -> 3.344845 -> 3.589445 -> 6.035443 -> 30.495425` (equiv. positive $g(0)/\hat{g}(0)$: `3.317667 -> 3.317761 -> 3.318543 -> 3.322884 -> 3.328008`) despite `6..13` negative Fourier modes.
- **Smoothed indicator $u_\alpha = \mathbf{1}_{S_\alpha}$ (`alpha = 0.1, 0.25, 0.4, 0.5`):** `CE2_sm = 3.543418, 3.701009, 3.883093, 3.995021` (all $> \vartheta(C_7)$; signed shift `c=1`: `4.787127, 4.384626, 4.438349, 4.509681`).
- **Signed $L^\infty$ cap ($|\hat{\mu}_I(k)| \le M$):** `3.3176672071` (zero gain over `CE2`).

### Exact $H_0$-Block-Diagonalized 3-Point Continuous-Torus SDP (`CE3`, Part 3)
Every run reached `status='optimal'` with `min_dual_eig >= +7.86e-11` (`O(1)`-scaled `q3 = sqrt(N)*p3`). Dual-solver `CLARABEL` vs `SCS` agreement: `C7^1 m=7: 2.93e-8`, `C7^1 m=14: 8.81e-8`, `C7^2 m=7: 1.42e-6`.

| Case | `n_orb` | `T1_max / T0_max` | `CE2` | `CE3_T1` | `CE3_noBochner` | `CE3_Full` | `per_dim` | `p2hat_min` (`n_neg`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5^1 m=5,10,15,20` | `2..4` | `2..4 / 2..10` | `2.236068` | `2.000000` | `2.000000` | `2.000000` | `2.000000` | `>= +8.94e-3 (0)` |
| `C7^1 m=7,14,21,28` | `4..12` | `3..8 / 3..14` | `3.317667` | `3.000000` | `3.000000` | `3.000000` | `3.000000` | `>= +4.90e-3 (0)` |
| `C5^2 m=5` | `9` | `4 / 6` | `5.000000` | `5.000000` | `5.000000` | `5.000000` | `2.236068` | `+1.05e-9 (0)` |
| `C5^2 m=10` (refined) | `45` | `12 / 24` | `5.000000` | `5.000000` | `5.000000` | `5.000000` | `2.236068` | `+5.42e-11 (0)` |
| `C7^2 m=7` | `43` | `10 / 12` | `11.006916` | `10.260455` | `10.260455` | `10.260455` | `3.203194` | `+2.99e-3 (0)` |
| `C5^3 m=5` | `48` | `9 / 12` | `11.180340` | `10.914642` | `10.914643` | `10.914643` | `2.218213` | `+1.19e-3 (0)` |
| `C7^3 m=7` | `423` | `27 / 30` | `36.517283` | `35.127507` | (omitted) | `35.127508` | `3.275034` | `+3.86e-4 (0)` |

*Key observations:*
- Dropping the 2-point positive-kernel constraint (`CE3_noBochner`) gives the **same value** as `CE3_Full`, and `p2_hat` remains nonnegative (`n_neg = 0` everywhere).
- `C_5^3` (`10.914643`, `2.218213/dim < sqrt(5)`) shows `CE3` dips below $\vartheta(C_p)$ even on the tight $C_5$ calibration before climbing back to $\vartheta$!
- Discrete-embedding conditioning floor $(1 - (3/7)^d)\vartheta(C_7)^d$ for $d = 4..7$: ratio `0.966264 -> 0.985542 -> 0.993804 -> 0.997344` (`per_dim`: `3.2893 -> 3.3080 -> 3.3142 -> 3.3164`).
- Note: naive Kirkwood 3-point superposition $p_2(u)p_2(v)p_2(u-v)/x_0^3$ on exact $X_{\mathrm{th}}$ fails PSDness (probe: `min_eig(S1)/x0 = -0.147 -> -1.915 -> -5.000` for $d=1..3$).

### Non-Gaussian Degree-3 Moments on Staged `d=1..5` Codes (Part 4, $\alpha = 0.5$)
All 6 $C_5$ codes and all 5 $C_7$ codes pass exact torus separation `min_sep = 1.000`.
- Fundamental-BZ Fourier energy decays identically on $C_5$ and $C_7$: `l2f` drops `0.7668 -> 0.2770` ($C_5$) / `0.7546 -> 0.2763` ($C_7$); `l3f` drops `0.6550 -> 0.1332` ($C_5$) / `0.6352 -> 0.1324` ($C_7$).
- Non-Gaussian skewness climbs (`C_5: 0.408 -> 7.715`, `C_7: 0.289 -> 6.544`) and `bispec/rho` approaches `1` identically (`C_5^4 lin/nl_keyed = 0.8832`, `C_7^4 M=108 = 0.8691`, `C_5^5 M=50 = 0.9525`, `C_7^5 M=367 = 0.9354`).

---

## 4. What Was Killed
1. **Continuous-torus signed 2-point Cohn–Elkies** (`CE2`, Parseval shift, $u_\alpha$-smoothed, $L^\infty$-capped, nonnegative-support Turán): all $\ge \vartheta(C_7)$ by discrete embedding / equivalence.
2. **Fixed-level $k$ continuous-torus de Laat–Vallentin / Terwilliger SDP (`CE3`):** breaks Bucket 33 at finite $d=1..3$ (`3.000`, `10.260`, `35.128`), but **cannot** beat $\vartheta(C_7)$ asymptotically by exact discrete embedding + Bucket 27 conditioning.
3. **Low-frequency $u_{1/2}$ non-Gaussian skewness / bispectrum barriers:** indistinguishable between $C_5$ (`0.8832` at $d=4$) and $C_7$ (`0.8691` at $d=4$); self-term dominates as $\rho \to 0$.

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
```
