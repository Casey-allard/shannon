# p3_w11 — Coupled Bispectrum $S_3$ + ($x \ge 0$, $y \le 1$) Phase Obstruction

**Pod:** `pod3_globald`  
**Closest closed buckets:** **22** (primary: naive 3-point $S_3$-efficiency & macroscopic $B_0$-leakage), **21** (pure $g$-Parseval water-filling), **20** ($\ell_\infty$ & degree-2/Shor optimal-face Booleanity).  
**Verdict:** `numerical` (with one **proved (written proof)** global inequality on $P_d(\rho)$ and exact **refutation / kill** of naive and clique-weighted $S_3$ / $B_0^*$-leakage as a standalone Species 1 certificate beating $(3/7)^d$ at $d=5,6,7$).  
**Candidate status:** `is_candidate = false`, `gate_passed = false` (no honest all-$7^d$-coordinate certified margin strictly beats $(3/7)^d$ at $d=5,6,7$).

---

## 1. What Was Proved (Written Proof, Verified Numerically)

**Theorem (Lovász-Weighted $B_0^*$-Leakage Ceiling on $P_d(\rho)$).**  
For $q \in \{5, 7\}$, $N = q^d$, $e_{\mathrm{Lov}} = \frac{1}{2\cos(\pi/q)} > 0$, and $K_{\mathrm{Lov}} = (I + e_{\mathrm{Lov}} A_{C_q})^{\otimes d}$ with Fourier eigenvalues $q(\chi) = \prod_{j=1}^d \bigl(1 + \frac{\cos(2\pi\chi_j/q)}{\cos(\pi/q)}\bigr) \ge 0$ (vanishing iff $\chi \in B_{\ge 1}$), let $x \in P_d(\rho)$ satisfy:
- $x_v \ge 0$ and $y_v = (\mathbf{1}_{\{0,1\}^d} * x)_v \le 1$ for all $v \in \mathbb{Z}_q^d$,
- $\sum_v x_v = M = \rho^d \le \vartheta(C_q)^d$, and $\hat{x}(\chi) = 0$ for all $\chi \in B_0^*$.

Write $x = \frac{M}{N} + h_1$ with $h_1 = \mathcal{F}^{-1}(\hat{x}\,\mathbf{1}_{B_{\ge 1}})$, $r_v := x_v(1 - x_v)$, and $\Delta := 1 - \frac{\sum_v x_v^2}{\sum_v x_v} \in [0, 1]$. Then, using the unnormalized DFT $\widehat{f}(\chi) = \sum_v f(v) e^{-2\pi i \chi\cdot v / q}$:
$$E_q(h_1) := \frac{1}{MN} \sum_{\chi \in B_0^*} q(\chi) \left|\widehat{h_1^2}(\chi)\right|^2 \le \left(\frac{\rho}{\vartheta(C_q)}\right)^d \Delta(1 - \Delta) \le \frac{1}{4},$$
and by Bochner's inequality on $r \ge 0$:
$$\mathrm{boch\_lb}(h_1) := \frac{1}{M} \max_{\chi \in B_0^*} \left|\widehat{h_1^2}(\chi)\right| \le \Delta.$$

*Proof.* Since $0 \le x_v \le y_v \le 1$, we have $0 \le r_v \le x_v$ pointwise. Because $K_{\mathrm{Lov}}$ is entrywise nonnegative ($e_{\mathrm{Lov}} > 0$), $r^T K_{\mathrm{Lov}} r \le r^T K_{\mathrm{Lov}} x$. Since $\hat{x}|_{B_0^*} = 0$ and $q(0) = N/\vartheta^d$, $(K_{\mathrm{Lov}} x)_v = (\rho/\vartheta)^d$ for all $v$, so $r^T K_{\mathrm{Lov}} x = (\rho/\vartheta)^d \sum_v r_v = (\rho/\vartheta)^d M\Delta$. By Plancherel, $r^T K_{\mathrm{Lov}} r = \frac{q(0)}{N}(M\Delta)^2 + \frac{1}{N}\sum_{\chi \in B_0^*} q(\chi)|\hat{r}(\chi)|^2$, with $\frac{q(0)}{N}(M\Delta)^2 = (\rho/\vartheta)^d M\Delta^2$. Finally, $r = x - x^2$ implies $\hat{r}(\chi) = -\widehat{h_1^2}(\chi)$ for all $\chi \in B_0^*$ (since $\hat{x}|_{B_0^*} = 0$). Dividing by $M$ and subtracting the DC term yields $E_q(h_1) \le (\rho/\vartheta)^d \Delta(1 - \Delta) \le 1/4$. For the second bound, $r \ge 0 \implies |\hat{r}(\chi)| \le \hat{r}(0) = M\Delta$, and $\hat{r}(\chi) = -\widehat{h_1^2}(\chi)$ on $B_0^*$. $\square$

*Note on Bucket 22 departure:* Unlike Bucket 22's naive $|S_3| \le S_{3,\mathrm{abs}}$, this theorem couples the **signed** quadratic convolution $\widehat{h_1^2}|_{B_0^*}$ directly to physical positivity ($x \ge 0$), the clique bound ($y \le 1$), and the entrywise-nonnegative Lovász kernel ($K_{\mathrm{Lov}} x = \mathbf{1}$).

---

## 2. Numerical Verification (`script.py` -> `output.json`)

Exact reproduction command:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w11/script.py
```

### 2.1 Staged Record Codes (`C_7^{boxtimes d}`, Bucket 22 Reproduction + New Metrics)

| Record | $B_0\%$ | $b_1\%$ | `eff_0` | `eff_2` | `eff_W` | $\cos(h_0, h_1^2|_{B_0^*})$ | `leak_b0` | $(5/7)^d$ | `sup` | `qMean` | `eq_h1` | `eq_zp` | `eq_supp` | `neg/pos3` | $(3/7)^d$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d4_108` | 7.25 | 63.72 | 0.4062 | 0.6214 | -0.1323 | 0.9913 | 0.08335 | 0.26031 | 3.12× | 1.57 | 0.0827 | 0.0624 | 9.30e-03 | 0.01405 | 0.03374 |
| `C7_d5_367` | 6.06 | 53.27 | 0.2555 | 0.5018 | -0.0906 | 0.9974 | 0.06434 | 0.18593 | 2.89× | 1.47 | 0.0679 | 0.0339 | 2.32e-03 | 0.00528 | 0.01446 |
| `C7_d6_1109` | 4.44 | 38.66 | 0.0827 | 0.2253 | -0.0113 | 0.9969 | 0.04422 | 0.13281 | 3.00× | 3.83 | 0.1416 | 0.0169 | 5.78e-04 | 0.00169 | 0.00620 |
| `C7_d7_3670` | 1.75 | 19.67 | 0.1628 | 0.5014 | -0.0216 | 0.9997 | 0.01779 | 0.09486 | 5.33× | 9.79 | 0.1625 | 0.0082 | 1.26e-03 | 0.00039 | 0.00266 |
| `C7_d7_3686` | 2.05 | 24.19 | 0.1003 | 0.3332 | -0.0109 | 0.9992 | 0.02056 | 0.09486 | 4.61× | 8.19 | 0.1563 | 0.0083 | 5.53e-04 | 0.00043 | 0.00266 |

Key empirical observations (NOT certified all-$7^d$-coordinate bounds):
- Reproduces Bucket 22 exactly on `C7_d7_3686` (`eff_0 = 0.1003`, `B_0 = 2.05%`, `b_1 = 24.19%`, `4.61×` suppression below $(5/7)^7$).
- On every 0–1 staged record, $h_0$ and $\widehat{h_1^2}|_{B_0^*}$ are locked at cosine **0.9913–0.9997** (from projecting $x^2 = x$ onto $B_0^*$).
- Weighted phase suppression `eq_supp = E_q(h_1) / E_q(|h_{1,\mathrm{abs}}|)` drops from `9.30e-03` ($d=4$) to **`5.53e-04`** ($d=7, M=3686$, **1,808×** suppression).
- `eq_h1` is **18.7–19.8× larger** than the random-phase Gaussian baseline `eq_zp` ($\approx 2M/N$) at $d=7$, because 0–1 spiking gives $\sum h_1^4 \approx M$ instead of $2M^2/N$.
- Clique-kernel reweighting $|\hat{b}(\chi)/2^d|^\alpha$ ($\alpha = 2$) lifts efficiency on $d=7$ by **3.1–3.3×** (`0.1003 → 0.3332` on `3686`, `0.1628 → 0.5014` on `3670`, vs `0.0483` on greedy random $d=7$), but still drops to `0.2253` on `d6_1109` and leaves a 2–4× absolute surplus.

### 2.2 $C_5$ Calibration Controls & Greedy Random IS Controls

| Control | `eff_0` | `eff_2` | `eq_h1` | `eq_zp` | `eq_supp` | `lovDef` | Theorem holds? |
|---|---:|---:|---:|---:|---:|---:|---|
| `C5_d2_5` | 1.0000 | 1.0000 | 0.000000 | 0.0000 | 0.00e+00 | 0.0000 | `True` (tight) |
| `C5_d3_10` | 0.8851 | 0.8714 | 0.099219 | 0.0482 | 2.34e-01 | — | N/A ($B_0 \ne 0$) |
| `C5_d4_25_lin` | 1.0000 | 1.0000 | 0.000000 | 0.0000 | 0.00e+00 | 0.0000 | `True` (tight) |
| `C5_d4_25_kf` | 0.5982 | 0.7660 | 0.000000 | 0.0512 | **9.15e-33** | 0.0000 | `True` (tight) |
| `C5_d5_50` | 0.8735 | 0.8881 | 0.104286 | 0.0104 | 1.97e-01 | — | N/A ($B_0 \ne 0$) |
| `rand_d4_80` | 0.1959 | 0.2622 | 0.1979 | — | 9.51e-03 | 0.3397 | N/A ($B_0 \ne 0$) |
| `rand_d5_237` | 0.1039 | 0.1485 | **0.2562** | — | 3.22e-03 | 0.4104 | exceeds $1/4$ |
| `rand_d6_706` | 0.0579 | 0.0843 | **0.3248** | — | 1.17e-03 | 0.4706 | exceeds $1/4$ |
| `rand_d7_2033` | 0.0331 | 0.0483 | **0.4040** | — | 4.48e-04 | 0.5405 | exceeds $1/4$ |

### 2.3 Exact HiGHS LP Vertices of $P_d(\vartheta)$ ($d=1,2,3$)

| $d$ | $\Phi_d^{(2)}$ | $\Phi_d^{(3)}$ | $\Delta = 1 - \Phi_d^{(2)}$ | `eq_h1` | `delta_lb_eq` | `boch_lb` | $(3/7)^d$ | Theorem holds? |
|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 0.4918 | 0.2500 | 0.5082 | 0.00013 | 0.00013 | 0.00890 | 0.42857 | `True` |
| 2 | 0.4328 | 0.2016 | 0.5672 | 0.00317 | 0.00318 | 0.03729 | 0.18367 | `True` |
| 3 | 0.3639 | 0.1535 | 0.6361 | 0.00548 | 0.00551 | 0.02387 | 0.07872 | `True` |

All uniform flat controls $x = (\vartheta/7)^d \mathbf{1} \in P_d(\vartheta)$ for $d=1,\dots,7$ also satisfy the theorem trivially with `eq_h1 = 0` and `boch_lb = 0`.

---

## 3. What Was Killed (Honest Obstruction)

1. **Physical-space cubic sign cancellation is negligible:** On staged 0–1 records, `neg/pos3` decays from `0.01405` ($d=4$) to `0.00039`/`0.00043` ($d=7$), with $>99.95\%$ of $S_3$ concentrated on $I$ (`s3|I = 1.0004`). Thus the 10× surplus in $S_{3,\mathrm{abs}}$ is purely Fourier-space phase interference, not negative physical-space cancellation.
2. **Clique-coupled $S_{3,W}$ collapses even harder than $S_3$:** `eff_W = -0.1323 → -0.0906 → -0.0113 → -0.0216 → -0.0109` across $d=4..7$.
3. **Neither $E_q(h_1)$ nor `boch_lb` yields a certified all-$7^d$-coordinate margin $> (3/7)^d$:**
   - The flat point $x = (\vartheta/7)^d \mathbf{1} \in P_d(\vartheta)$ achieves `eq_h1 = 0`, `boch_lb = 0`, $S_3 = 0$.
   - The nonlinear keyed-flat control `C5_d4_25_kf` achieves $\Delta = 0$, `eq_h1 = 0`, `boch_lb = 0` by exact phase cancellation (`eq_supp = 9.15e-33`) despite `eq_zp = 0.0512 > 0`.
   - Even on the exact high-$\Phi_d^{(2)}$ LP vertices of $P_1, P_2, P_3$, `delta_lb_eq` (`0.00013, 0.00318, 0.00551`) and `boch_lb` (`0.00890, 0.03729, 0.02387`) are all strictly below $(3/7)^d$ (`0.42857, 0.18367, 0.07872`).
   - Consequently, **no** `manifest.json` or `gate_result.json` is emitted: empirical metrics on the 5 staged records (`eq_h1`, `eq_zp`, `eff_2`) must not be misrepresented as certified all-$7^d$-coordinate bounds.
4. **Takeaway for breaking Bucket 22 globally:** Any genuine global bound at $d \ge 4$ must rule out *exact* coherent phase cancellation of $\widehat{h_1^2}|_{B_0^*}$ on $C_7^{\boxtimes d}$ (which succeeds on $C_5^4$ keyed-flat!), not just control $S_{3,\mathrm{abs}}$ or the Gaussian baseline `eq_zp`.
