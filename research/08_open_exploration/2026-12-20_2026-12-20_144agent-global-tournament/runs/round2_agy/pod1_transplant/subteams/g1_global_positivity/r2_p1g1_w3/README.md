# `r2_p1g1_w3` — Non-Perturbative $L^1$ / Sifting with Physical $x \ge 0$ Coupled to $y \le 1$

- **Pod / Subteam:** `pod1_transplant` / `g1_global_positivity`
- **Status:** `killed` (`is_candidate: false`, `gate_passed: false` — honest kill as a Species-1 $\Theta(C_7) < \vartheta(C_7)$ candidate, with exact proved fixes to Bucket 35)
- **Closest Closed Buckets:** **35** (KM diagonal-spike dominance / odd-$j$ negative LB), **25** (degree-2 RLT-2 wall at $d \ge 4$), **12** ($U^2$ Cauchy–Schwarz), **20** ($\ell_\infty$/Shor), **21** ($g$-Parseval water-filling).
- **Files:** [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json).
- **Reproduce:**
  ```bash
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
  ```
  (Pinned Python 3.15, runtime `47.96s`, zero warnings, HiGHS LP only — no `cvxpy`/SDP dependency.)

---

## 1. What Is Proved (Written Proof + Exact Verification)

Coupling physical positivity $x \ge 0$ with $2^d$-clique packing $y = \mathbf{1}_Q * x \le 1$ ($Q = \{0,1\}^d$, mean $\tilde{\alpha} = (2\rho/n)^d$) and the **hole complement** $z = 1 - y \in [0, 1]$ (mean $1 - \tilde{\alpha}$) yields three exact all-$d$ theorems breaking Bucket 35's odd-$j$ negative LB and diagonal-spike dominance:

1. **Physical-Positivity Jensen Bound on $g_I$ (breaks odd-$j$ negative LB for all $p \ge 1, d \ge 1$):**
   Bucket 35 subtracted $g_I(0)^p / N = (N\alpha^p)^{-1}$ from $\mathbb{E}[(1+f_I)^p]$, producing `b35_odd3_lb` $= \beta_D - (1/\alpha-1)^3/N < 0$ for all $d \ge 2$ on $C_7@\vartheta$ (`-2.742119, -4.030901, -5.634520, -7.703989` at $d=4..7$; `-21.990400` to `-276.491237` on $C_5@\sqrt{5}$). Physical positivity $g_I(z) \ge 0$ on $E = \mathbb{Z}_n^d \setminus B$ directly gives
   $$\frac{1}{N}\sum_{z \in E} g_I(z)^p \ge (1 - \beta_B)\left(\frac{1 - \Phi_d/M}{1 - \beta_B}\right)^p > 0 \qquad \forall p \ge 1,\;\forall d \ge 1,$$
   yielding `1.044743, 1.021891, 1.010233, 1.004651` at $d=4..7$, $p=3$ on $C_7@\vartheta$ (all strictly $> 1$).

2. **Hole-Complement Two-Sided Bound on $f_y = g_y - 1$ (breaks diagonal-spike dominance):**
   For $g_y = N(\mu_y * \mu_{-y}) = \frac{1}{4^d}\mu_B * g_I$ and $g_z = N(\mu_z * \mu_{-z}) = 1 + \left(\frac{\tilde{\alpha}}{1-\tilde{\alpha}}\right)^2 f_y$, physical positivity $g_z(t) \ge 0$ and Cauchy–Schwarz $g_y(t) \le g_y(0) = \Psi_d/\tilde{\alpha} \le 1/\tilde{\alpha}$ enforce
   $$-\left(\frac{1 - \tilde{\alpha}}{\tilde{\alpha}}\right)^2 \le f_y(t) \le \frac{1 - \tilde{\alpha}}{\tilde{\alpha}} \qquad \forall t \in \mathbb{Z}_n^d \quad (\tilde{\alpha} \ge 1/2).$$
   - Diagonal-spike dominance threshold $p_{\text{crit}} = \ln N / \ln g(0)$ jumps from **`2.6062` → `36.3714`** on $C_7@\vartheta$ (and **`2.0000` → `14.4251`** on $C_5@\sqrt{5}$).
   - Odd-$p=3$ diagonal deficit $-f_y(0)^3/N$ drops 6–8 orders of magnitude: `-5.659e-6, -1.717e-6, -4.610e-7, -1.138e-7` at $d=4..7$ on $C_7@\vartheta$.
   - Spectral positivity $\mathbb{E}[f_y^p] \ge 0$ and $\mathbb{E}[f_z^p] \ge 0$ holds for all even and odd $p \ge 1$.

3. **Exact Hole-Positivity Shell-1 Sifting Bound:**
   For any Boolean independent set $I$ ($g_I(0) = 1/\alpha, g_I|_D = 0$), evaluating $g_z(e_1) \ge 0$ forces
   $$\mathbb{E}_{\tilde{\mu}}[g_I(2, w')] \ge \frac{2(3\tilde{\alpha} - 2)}{\tilde{\alpha}^2}, \qquad \tilde{\mu} = \left(\tfrac{1}{4}, \tfrac{1}{2}, \tfrac{1}{4}\right)^{d-1}.$$
   Exact `Fraction` checks confirm tightness on $C_7^1(3)$ (`14/9`), $C_5^1(2)$ (`5/4`), and $C_5^2(5)$ (`5/4`). At $C_7@\vartheta$, this evaluates to `+1.878002, +1.723108, +1.530551, +1.294971, +1.010337, +0.669878, +0.265986` for $d=1..7$ (turning negative for $d \ge 8$ since $\tilde{\alpha} = 0.947905^d < 2/3$).

---

## 2. Exact $D_{2n}^d \rtimes S_d$-Averaged Coupled $(g_I, g_y, g_z)$ Orbit LP Results

All orbit Fourier matrices satisfy orthogonality error `< 1e-10`; all `M_y` Markov operators satisfy row-sum error `< 1e-10` and nonnegativity; all solved LPs satisfy spectral violation `<= 5.24e-13`.

| System / $d$ | `E=0 + z>=0` | `frac max Phi_d` | `min E_edge` | `min L1(f_I)_E (z)` | `min L1(f_y) (z / noz)` | `min max_E g_I (z / noz)` |
|---|---:|---:|---:|---:|---:|---:|
| $C_7@\vartheta$, `d=1` | `INFEAS` | `0.506041` | `>0` | `INFEAS` | `INFEAS / 0.035283` | — |
| $C_7@\vartheta$, `d=2` | `INFEAS` | `0.671096` | `>0` | `INFEAS` | `INFEAS / 0.016665` | — |
| $C_7@\vartheta$, `d=3` | `INFEAS` | `0.940984` | `>0` | `INFEAS` | `INFEAS / 0.006975` | — |
| $C_7@\vartheta$, `d=4` | `FEAS` | `1.000000` | `0` | `0.054111` | `0.002780 / 0.002780` | `1.692021 / 1.692021` |
| $C_7@\vartheta$, `d=5` | `FEAS` | `1.000000` | `0` | `0.026335` | `0.001011 / 0.001011` | `1.692021 / 1.692021` |
| $C_7@\vartheta$, `d=6` | `FEAS` | `1.000000` | `0` | `0.012051` | `0.000369 / 0.000369` | `1.692021 / 1.692021` |
| $C_7@\vartheta$, `d=7` | `FEAS` | `1.000000` | `0` | `0.005533` | `0.000130 / 0.000130` | `1.692021 / 1.692021` |
| $C_5@\sqrt{5}$, `d=1` | `INFEAS` | `0.527864` | `>0` | `INFEAS` | `INFEAS / 0.076393` | — |
| $C_5@\sqrt{5}$, `d=2` | `FEAS` | `1.000000` | `0` | `0.800000` | `0.080000 / 0.046667` | — |
| $C_5@\sqrt{5}$, `d=3` | `FEAS` | `1.000000` | `0` | `0.126557` | `0.028867 / 0.028867` | — |
| $C_5@\sqrt{5}$, `d=4` | `FEAS` | `1.000000` | `0` | `0.089600` | `0.016206 / 0.016206` | `1.381966 / 1.381966` |
| $C_5@\sqrt{5}$, `d=5` | `FEAS` | `1.000000` | `0` | `0.059871` | `0.008512 / 0.008512` | `1.381966 / 1.381966` |
| $C_5@\sqrt{5}$, `d=6` | `FEAS` | `1.000000` | `0` | `0.038656` | `0.004596 / 0.004596` | `1.381966 / 1.381966` |
| $C_5@\sqrt{5}$, `d=7` | `FEAS` | `1.000000` | `0` | `0.024416` | `0.002313 / 0.002313` | `1.381966 / 1.381966` |

- **Exact integer $M = \lfloor \vartheta(C_7)^d \rfloor \in \{121, 401, 1333, 4424\}$** (no irrational $|I|$ assumption, no $B_0=0$ forced): `L1_E (z == noz)` = `0.053665, 0.025293, 0.011949, 0.005514`; `L1_y (z == noz)` = `0.002758, 0.000996, 0.000368, 0.000130`; `max_E g_I (z == noz)` = `1.688304, 1.685073, 1.690886, 1.691922`.

---

## 3. Exact Witness Verification (Numerical / Exact FFT)

All 8 witnesses pass exact zero-conflict independence, disjoint $2^d$-cube packing ($y \in \{0,1\}^N$), exact $g_z = 1 + (\tilde{\alpha}/(1-\tilde{\alpha}))^2 f_y$ identity (`err < 1e-10`), pointwise two-sided $f_y$ bounds, even/odd spectral positivity $\mathbb{E}[f_y^p], \mathbb{E}[f_z^p] \ge 0$ (`p=2,3,4,5,6,8`), Jensen $p=3$ LB, and Shell-1 hole-positivity LB:

- `C7_d4_108`: `fy in [-0.10183, +0.38947]`, `L1_E=1.16800`, `L1_y=0.03246`, `sh1=1.5961 >= +0.6143`, `gI_E_p3=29.0654 >= 1.0416` (`b35=-3.9528`).
- `C7_d5_367`: `fy in [-0.10555, +0.43111]`, `L1_E=1.28038`, `L1_y=0.03009`, `sh1=1.6080 >= +0.3943`, `gI_E_p3=64.3988 >= 1.0212` (`b35=-5.3339`).
- `C7_d6_1118`: `fy in [-0.09880, +0.64424]`, `L1_E=1.09526`, `L1_y=0.02489`, `sh1=1.6869 >= -0.9487`, `gI_E_p3=32.3622 >= 1.0098` (`b35=-9.6190`).
- `C7_d7_3686`: `fy in [-0.12039, +0.74550]`, `L1_E=1.14705`, `L1_y=0.03950`, `sh1=1.9711 >= -1.7141`, `gI_E_p3=202.8615 >= 1.0045` (`b35=-13.3591`).
- `C5_d4_lin` / `C5_d4_nl_keyed_flat`: `L1_E=1.75360 / 1.49760`, `L1_y=0.15500 / 0.10700`, `gI_E_p3=600.0 / 120.0`.
- `C5_d6_lin` / `C5_d6_nl_keyed_flat`: `L1_E=1.92947 / 1.66323`, `L1_y=0.18025 / 0.10991`, `gI_E_p3=15500.0 / 716.0`.

---

## 4. Why Killed as a Species-1 Candidate

1. **Zero $y \le 1$ tightening for $d \ge 4$:** Adding `g_z >= 0` produces `INFEAS` at $d=1,2,3$ on $C_7@\vartheta$ (and tightens $C_5^2$'s `min L1(f_y)` from `0.046667` to `0.080000`), then becomes **completely slack** across $d = 4..7$ on both $C_7@\vartheta$ and integer $M = \lfloor\vartheta(C_7)^d\rfloor$ (`|z_gain| <= 8.88e-16` on `L1_E`, `<= 1.76e-9` on `L1_y`, `0` on `max_E g_I`).
2. **Hits the Bucket 25 $d = 4$ wall:** `frac max Phi_d = 1.000000` and `min E_edge = 0` for all $d \ge 4$ on $C_7@\vartheta$ (and all $d \ge 2$ on $C_5@\sqrt{5}$).
3. **Fails Gate v8 `c5_control` ($\le 10^{-9}$) and decays asymptotically:** `min L1(f_I)_E` decays as $O(d(3/7)^d)$ (`0.054111..0.005533` at $d=4..7$) and is strictly positive on $C_5@\sqrt{5}$ (`0.089600, 0.059871, 0.038656, 0.024416`).
4. **Conclusion:** 2-point coupled $(g_I, g_y, g_z)$ Kelley–Meka / Bloom–Sisask sifting fixes Bucket 35 completely, but cannot break the $d \ge 4$ degree-2 barrier; breaking $d = 4$ requires genuine $\ge 3$-point / higher-order positivity.
