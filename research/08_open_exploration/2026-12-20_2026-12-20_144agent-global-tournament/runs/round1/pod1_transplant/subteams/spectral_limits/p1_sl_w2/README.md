# `p1_sl_w2` — Continuous Torus `(R/3.5Z)^d` Rearrangement, Nonlinear Brascamp–Lieb, Brunn–Minkowski / Prékopa–Leindler & Optimal Transport

**Pod:** `pod1_transplant` · **Subteam:** `spectral_limits` · **Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Closest Closed Buckets:** `1` (Volume / Nonnegative Packing / Linear Brascamp–Lieb), `9` (Fourier Parseval / $N(e)^{\otimes d}$ Saddle), `12` ($U^2$ Additive Energy), `19` ($2^d$-Cube Hole-Counting), `20` ($\ell_\infty$ / Degree-2 Shor Optimal-Face Booleanity).  
**Prior Repo Art Referenced:** `ShannonC7/ContinuousTorusAndCatalytic.lean` (exact equivalence $M_{\max}((\mathbb{R}/3.5\mathbb{Z})^d) = \alpha(C_7^{\boxtimes d})$), `PRIOR_BARRIERS_INDEX.md` (`Thm W21.2'/W21.3`, `Thm W22.1'/W22.3'`, `Thm W22-2`), Stage 25 Cycles 5–6 (`Thm A1.0`, `Thms C6-A1.1–A1.3`).

## What We Tested
Using the exact torus identity $\Theta(C_p) = \lim_{d\to\infty} M_{\max}(\mathbb{T}_L^d)^{1/d}$ ($L = p/2$; $L = 3.5$ for $C_7$, $L = 2.5$ for $C_5$) where $S_\alpha = I + (-\alpha/2, \alpha/2)^d$ is a union of disjoint open cubes of side $\alpha \le 1$, we transplanted four **nonlinear, global-in-$d$** inequalities designed to break Bucket 1 (linear Brascamp–Lieb) and Bucket 9 (pure Fourier Parseval):

1. **Riesz Rearrangement & 1D Steiner Symmetrization** on $\mathbb{T}_L^d$ (`K_0 = 1_{(-1/2,1/2)^d}` on $S_{1/2}$, periodic Gaussian heat kernel $G_{0.5}$ on $S_1$, and exact 1D Steiner-slice histograms across all $d \cdot p^{d-1}$ unit $2^{d-1}$-cliques).
2. **Barthe Reverse-Young & Euclidean-Lifted Prékopa–Leindler** on $[0, L)^d \subset \mathbb{R}^d$ and $\mathbb{T}_L^d$ (`p in [0.001, 0.999]`, `r = p/(2-p)`).
3. **Continuous Brunn–Minkowski / Sumset & Difference Scaling** on $S_{1/4}$ (exact $\operatorname{vol}(2 S_{1/4}) = |C+C|(1/2)^d$, $\operatorname{vol}(S_{1/4}-S_{1/4}) = |C-C|(1/2)^d$, exact FFT additive energy $E(C)$ and $L_\infty$ non-DC bias, plus an off-lattice continuous shift test on $C_7^2$, $M=10$).
4. **Optimal-Transport Talagrand $T_2$ / Herbst Concentration + Exact Cube-Zador Lower Bound** on $\mathbb{T}_L^d$:
   $$\frac{\mathbb{E}_{x\sim\mathbb{T}_L^d}[d_2(x, S_1)]^2}{d} \le \frac{W_2^2(\mu_{S_1}, \mu_{\mathbb{T}})}{d} \le \frac{L^2}{2\pi^2} \ln\!\left(\frac{L}{M^{1/d}}\right).$$

All computations run deterministically via `script.py` (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`) across:
- **`C_5` calibration on $(\mathbb{R}/2.5\mathbb{Z})^d$**, $d=1..7$ (`M = 2, 5, 10, 25 [linear], 25 [nonlinear keyed-flat], 50, 125, 250`).
- **`C_7` records on $(\mathbb{R}/3.5\mathbb{Z})^d$**, $d=1..7$ (`M = 3, 10, 33, 108, 367, 1109, 3670, 3686`, including all 5 staged records) plus a `C_7^5` random maximal-IS null (`M = 234`).
- **Scope note:** `W32.3` and Haemers `G_27` are not continuous odd-cycle torus packings; no multiplicative functional beating $\vartheta(C_7)$ was produced.

## What Is Proved (Written Analytic Arguments, Verified Numerically)

1. **Riesz Rearrangement Direction Obstruction (`K_0`):** For any valid packing $S_{1/2} = I + (-1/4, 1/4)^d$, $\mathcal{I}_{K_0}(\mathbf{1}_{S_{1/2}}) = M \cdot (1/4)^d$ exactly (only diagonal self-terms survive), whereas a rearranged cube $S_{1/2}^*$ of side $b = M^{1/d}/2 \in (0.5, L - 0.5]$ achieves $\mathcal{I}_{K_0}(\mathbf{1}_{S_{1/2}}^*) = (b - 1/4)^d$. Thus Riesz gives $\mathcal{I}_{K_0}(\mathbf{1}_{S_{1/2}}) \le \mathcal{I}_{K_0}(\mathbf{1}_{S_{1/2}}^*)$ with per-dimension ratio $\frac{M^{1/d}}{2 M^{1/d} - 1} \to 0.588726$ at $\vartheta(C_7)$ (exponentially vacuous). Passing to the complement kernel $W = 1 - K_0$ reverses both sides identically and yields only $M(M-1) \ge \text{small}$.
2. **1D Steiner-Symmetrization Ceiling:** For any packing $S_1 \subset \mathbb{T}_L^d$, every 1D fiber has integer measure $m \in \{0, 1, \dots, \lfloor L \rfloor\}$ (at most $3$ for $C_7$, $2$ for $C_5$). Averaging gives $M \le \alpha(C_p) L^{d-1}$, whose asymptotic base is $L = 3.5$ (Bucket 1/7).
3. **Barthe Reverse-Young $\to$ Bucket 1 Collapse:** Lifting $S \subset \mathbb{T}_L^d$ to $[0, L)^d \subset \mathbb{R}^d$ and applying Barthe's sharp symmetric reverse Young inequality $\|f * g\|_r \ge C_{\mathrm{rev}}(p, p, r)^d \|f\|_p \|g\|_q$ ($r = p/(2-p)$) together with Hölder yields $\operatorname{vol}(S-S) \ge C_{\mathrm{rev}}^{d r/(1-r)} M$. As $p \to 0^+$, $C_{\mathrm{rev}}^{r/(1-r)} \to 2$ (exact Brunn–Minkowski limit; `1.996392` at $p = 0.001$, `1.539601` at $p = 2/3$, `1.414567` at $p = 0.999$). With $\operatorname{vol}(S-S) \le (2L)^d$, this caps $M^{1/d} \le 2L / 2 = L = 3.5$ (Bucket 1). On the compact torus $\mathbb{T}_L^d$ itself, constant functions force $C_{\mathrm{rev}}(\mathbb{T}_L^d) = 1$.
4. **Global-in-$d$ Talagrand $T_2$ / Herbst Concentration Inequality & Cube-Zador Gap:** Since $\rho_{\mathrm{LSI}}(\mathbb{T}_L^d) = (2\pi/L)^2$ independent of $d$ and $x \mapsto d_2(x, S_1)$ is 1-Lipschitz and vanishes on $S_1$, Herbst's inequality yields $\mathbb{E}_{\mathbb{T}}[d_2(x, S_1)]^2 / d \le \frac{L^2}{2\pi^2} \ln(L / M^{1/d})$ (`0.033202` for $C_7$ at $\vartheta$; `0.035327` for $C_5$ at $\sqrt{5}$). However, the exact Cramér/Legendre Cube-Zador lower bound on $\mathbb{E}[d_2(x, S_1)^2]/d$ over *all* unions of $M$ unit cubes in $\mathbb{T}_L^d$ is only $\rho_{\mathrm{CZ}}^2 = 7.485428 \times 10^{-6}$ at $\vartheta(C_7)$ (`4,436×` below the Talagrand threshold) and $7.061817 \times 10^{-5}$ for $C_5$ at $\sqrt{5}$ (`500×` below).

## Key Numerical Results (`output.json`)

| Case | $M$ | $M^{1/d}$ | `RieszK0` / dim | `HeatR` / dim ($\sigma=0.5$) | $\|C-C\|/N$ | `E/rand` | $L_\infty$ bias | $\mathbb{E}[d_2]^2/d$ | $\tau_{T_2}$ | $p(m=\alpha_1)$ | $p(m=0)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d1_M2` | 2 | 2.0000 | 0.6667 | 1.0000 | 0.6000 | 1.88 | 0.8090 | 0.000538 | 0.0076 | 1.0000 | 0.0000 |
| `C5_d2_M5` | 5 | 2.2361 | 0.6440 | 0.9881 | 0.2000 | 5.00 | 1.0000 | 0.000129 | 0.0036 | 1.0000 | 0.0000 |
| `C5_d4_lin_M25` | 25 | 2.2361 | 0.6440 | 0.9881 | 0.0400 | 25.00 | 1.0000 | 0.000273 | 0.0077 | 0.8000 | 0.2000 |
| `C5_d4_nl_keyed_M25` | 25 | 2.2361 | 0.6440 | 0.9878 | 0.1680 | 9.00 | 1.0000 | 0.000193 | 0.0055 | 0.7200 | 0.1200 |
| `C5_d6_M125` | 125 | 2.2361 | 0.6440 | 0.9881 | 0.0080 | 125.00 | 1.0000 | 0.000375 | 0.0106 | 0.6400 | 0.3600 |
| `C5_d7_M250` | 250 | 2.2007 | 0.6470 | 0.9912 | 0.0048 | 234.38 | 1.0000 | 0.000607 | 0.0150 | 0.5120 | 0.4880 |
| `C7_d1_M3` | 3 | 3.0000 | 0.6000 | 1.0000 | 0.7143 | 1.64 | 0.7490 | 0.000340 | 0.0036 | 1.0000 | 0.0000 |
| `C7_d2_M10` | 10 | 3.1623 | 0.5939 | 0.9917 | 0.6735 | 2.22 | 0.7115 | 0.000177 | 0.0028 | 0.8571 | 0.0000 |
| `C7_d3_M33` | 33 | 3.2075 | 0.5923 | 0.9908 | 0.8076 | 2.11 | 0.6198 | 0.000131 | 0.0024 | 0.7415 | 0.0000 |
| `C7_d4_M108_staged` | 108 | 3.2237 | 0.5918 | 0.9897 | 0.5177 | 4.54 | 0.6824 | 0.000126 | 0.0025 | 0.6042 | 0.0044 |
| `C7_d5_M367_staged` | 367 | 3.2579 | 0.5906 | 0.9913 | 0.5281 | 6.15 | 0.6810 | 0.000090 | 0.0020 | 0.5649 | 0.0051 |
| `C7_d6_M1109_staged` | 1109 | 3.2173 | 0.5920 | 0.9886 | 0.8675 | 2.91 | 0.5274 | 0.000149 | 0.0029 | 0.4118 | 0.0522 |
| `C7_d7_M3670_staged` | 3670 | 3.2303 | 0.5916 | 0.9917 | 0.3582 | 13.69 | 0.7113 | 0.000247 | 0.0050 | 0.4992 | 0.2199 |
| `C7_d7_M3686_staged` | 3686 | 3.2323 | 0.5915 | 0.9914 | 0.7795 | 8.35 | 0.6925 | 0.000214 | 0.0043 | 0.4665 | 0.1790 |
| `C7_d5_rand_MIS_M234` | 234 | 2.9774 | 0.6009 | 0.9614 | 0.9437 | 1.63 | 0.2249 | 0.000689 | 0.0069 | 0.1384 | 0.1090 |

*(Note: `E[d_2]^2/d`, `tau_T2`, and `E[d_2^2]/d` are Monte Carlo estimates with deterministic seed `20261220` and cross-checked against exact closed-form $d=1$ integrals: `C_5 d=1`: exact `0.025000` vs MC `0.023195`; `C_7 d=1`: exact `0.017857` vs MC `0.018441`. All other columns are exact.)*

- **Non-lattice continuous shift (`C_7^2`, `M=10`):** Sliding vertex `(0, 0)` continuously to `(0.25, 0)` preserves exact separation `min_sep = 1.0` and packing volume `vol(S_1) = 10.0` while strictly changing `vol(2 S_{1/4})` from `7.75` to `7.25` (`-0.50`).
- **Empirical vs Certified Distinction:** Even empirically across all Bohr-clustered staged records $d=4..7$, $\tau_{T_2} \in [0.0020, 0.0050] \ll 1$, and `mean_m = M / 3.5^{d-1}` decreases monotonically (`3.000 -> 2.857 -> 2.694 -> 2.519 -> 2.446 -> 2.112 -> 1.996 / 2.005`). Meanwhile `C_5` nonlinear keyed-flat (`d=4, M=25`) preserves exact density and `L_inf = 1.0000` while dropping `E/M^3` from `1.0000 -> 0.3600` and raising `|C-C|/N` from `0.0400 -> 0.1680`.

## What Was Killed
All four continuous-torus $(\mathbb{R}/3.5\mathbb{Z})^d$ transplants tested here are **killed** as routes to $\Theta(C_7) < \vartheta(C_7)$:
- Riesz rearrangement (`K_0` and Gaussian heat kernel `G_{0.5}`) runs in the wrong inequality direction and decays exponentially (`0.5915^d` / `0.9886^d–0.9917^d`).
- 1D Steiner symmetrization yields only `M <= 3 * 3.5^{d-1}` (rate `3.5`, Bucket 1/7).
- Barthe reverse-Young on $[0, L)^d$ recovers Brunn–Minkowski (`M <= 3.5^d`, Bucket 1); on $\mathbb{T}_L^d$ constants set `C_rev = 1`.
- Talagrand $T_2$ / Herbst concentration is a genuine nonlinear global-in-$d$ bound, but its Cube-Zador lower bound is `4,436×` too weak at $\vartheta(C_7)$ (and empirical $\tau_{T_2} \le 0.0050$ on staged $d=4..7$ records shows even real optimal packings sit orders of magnitude below the concentration ceiling).

Any future continuous-torus upper bound beating $\vartheta(C_7)$ must couple *signed* cancellation (escaping Bucket 1's nonnegative monotonicity) with non-Gaussian, non-2-point packing rigidity (escaping Bucket 9 and `Thm W21.2'/W21.3`).
