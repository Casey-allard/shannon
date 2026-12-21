# p3_w03 — Global Additive-Energy + $\Psi_d(x)$ Clique Coupling

- **Pod:** `pod3_globald`
- **Closest Closed Buckets:** **12** (Low-Order $U^2$ Cauchy–Schwarz Additive Energy), **21** (Pure $g$-Parseval Water-Filling), and **25** (Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero).
- **Status:** `killed` (as an asymptotic $\Theta(C_7) < \vartheta(C_7)$ / Species 1 candidate; Propositions 1–3 are written proofs verified numerically in [`script.py`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w03/script.py)).
- **Reproduce:**
  ```bash
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
  ```
  Runtime: `8.01s`, exit code `0`, zero warnings. Output captured in [`output.json`](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod3_globald/p3_w03/output.json).

---

## 1. What Is Proved (Written Proofs, Numerically Verified)

Let $x \in P_d(\rho)$ on $\mathbb{Z}_7^d$ with $\sigma = \sum_v x_v = \rho^d$, $p = x/\sigma$, $y = g * x \in [0,1]$ ($g = \mathbf{1}_{\{0,1\}^d}$), autocorrelation $r_x(\delta) = \sum_u x_u x_{u+\delta} \ge 0$ ($r_p = r_x / \sigma^2$), power spectrum $s(\chi) = |\hat{p}(\chi)|^2 \in [0,1]$, $w(\chi) = |\hat{g}(\chi)|^2 = \prod_{j=1}^d 4\cos^2(\pi\chi_j/7)$, $\Phi_d = \|x\|_2^2/\sigma$, $\Psi_d = \|y\|_2^2 / (2^d \sigma)$, and $E_{\text{edge}} = \Psi_d - \Phi_d \ge 0$.

1. **Proposition 1 — Exact 3-Term Global $(E_{\text{add}}, \Phi_d, \Psi_d)$ Coupling (Extends Bucket 12 to all of $P_d(\rho)$):**
   $$E_{\text{add}}(x) \ge \sigma^2 \Phi_d(x)^2 + \frac{\sigma^2 E_{\text{edge}}(x)^2}{(3/2)^d - 1} + \frac{\max\!\bigl(0,\; \sigma^2 - \sigma\Phi_d(x) - 2^d\sigma E_{\text{edge}}(x)\bigr)^2}{7^d - 3^d}.$$
   *Proof:* Split $E_{\text{add}}(x) = r_x(0)^2 + \sum_{Q_0\setminus\{0\}} r_x(\delta)^2 + \sum_{U} r_x(\delta)^2$ ($Q_0 = \{-1,0,1\}^d$, $U = \mathbb{Z}_7^d\setminus Q_0$). Apply Cauchy–Schwarz with weight $2^{-\|\delta\|_1}$ on $Q_0\setminus\{0\}$ (using $\sum_{Q_0\setminus\{0\}} 4^{-\|\delta\|_1} = (3/2)^d - 1$ and $\sum_{Q_0\setminus\{0\}} 2^{-\|\delta\|_1} r_x(\delta) = \sigma E_{\text{edge}}$), and bound $\sum_{Q_0\setminus\{0\}} r_x(\delta) \le 2^d \sigma E_{\text{edge}}$ before applying Cauchy–Schwarz on $|U| = 7^d - 3^d$.

2. **Proposition 2 — Termwise Redundancy of Upper $E_k(x), E_k(y)$ Bounds with Bucket 21:**
   For every $x \in P_d(\rho)$ and every integer $k \ge 2$, the universal physical-space bounds from $x, y \in [0, 1]$ (including Hausdorff–Young on $y$),
   $$E_k(x) \le \sigma^{2k-1}\Phi_d(x), \qquad E_k(y) \le (2^d\sigma)^{2k-1}\Psi_d(x),$$
   are equivalent in Fourier space to
   $$\sum_{\chi\ne 0} s(\chi)^k \le \sum_{\chi\ne 0} s(\chi), \qquad \sum_{\chi\ne 0} w(\chi)^k s(\chi)^k \le 4^{(k-1)d} \sum_{\chi\ne 0} w(\chi) s(\chi),$$
   both of which hold **term-by-term** from $0 \le s(\chi) \le 1$ and $0 \le w(\chi) \le 4^d$. Hence adding any upper bounds on $E_k(x)$ or $E_k(y)$ alone leaves Bucket 21's water-filling blowup identically unchanged (`Phi_ub = 1.000 -> 2.327 -> 8.386 -> 25.645 -> 77.498 -> 244.570 -> 709.463` for $d=1..7$, rate climbing to `5.3894` at $d=7$, limit `6.2526`).

3. **Proposition 3 — Physical Positivity $r_p \ge 0$ Breaks Bucket 21:**
   Adding $r_p(\delta) \ge 0$ (from $x \ge 0$) to Bucket 21's $g$-Parseval identity immediately yields
   $$\Phi_d(x) = \sigma r_p(0) \le \sigma r_p(0) + \sigma \sum_{\delta\in Q_0\setminus\{0\}} 2^{-\|\delta\|_1} r_p(\delta) = \Psi_d(x) \le 1,$$
   collapsing Bucket 21's rate from `5.3894` (`d=7`, limit `6.2526`) all the way down to `7/vartheta = 2.1099`.

---

## 2. Numerical Results

### Staged Record Codes ($d=4..7$) & $C_5$ Controls
All 5 staged records passed exact clique-sum independence verification (`max y = 1`), Proposition 1, Proposition 2 ($k=2,3,4$), and the `exp121` sign-flip identity (`h_identity_err < 1e-9`):

| Code | $M$ | $E_{\text{add}}/M^3$ | $E_{\text{add}}/\text{rand}$ | $E_{\text{add}}/\text{Prop1}$ | $\sum_{\chi\ne 0} s^2$ | $b=1$ $E_4$ share | $h^+$ ($w>2^d$) | $h^+/(2^d-1)$ | $E_2(y)/\text{HY}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `d4_108` | 108 | 0.20405 | 3.819 | 3.713 | 3.536 | 83.8% | 0.000 | 0.00% | 0.7211 |
| `d5_367` | 367 | 0.13428 | 5.494 | 5.423 | 5.150 | 78.6% | 0.049 | 0.16% | 0.6999 |
| `d6_1109` | 1109 | 0.02739 | 2.656 | 2.641 | 1.905 | 67.2% | 4.673 | 7.42% | 0.6037 |
| `d7_3670` | 3670 | 0.06099 | 12.905 | 12.873 | 12.687 | 42.9% | 31.104 | 24.49% | 0.5727 |
| `d7_3686` | 3686 | 0.03737 | 7.876 | 7.856 | 7.349 | 42.3% | 27.934 | 22.00% | 0.5745 |
| `C5_2_M5` | 5 | 1.00000 | 3.000 | 2.500 | 4.000 | 100.0% | 0.000 | 0.00% | 0.8125 |
| `C5_4_M25` | 25 | 1.00000 | 13.000 | 12.143 | 24.000 | 33.3% | 0.000 | 0.00% | 0.6602 |

Note that at $d=7$, the top spikes in both `d7_3670` (`|phat|=0.711`) and `d7_3686` (`|phat|=0.692`) sit on $b=1$ modes with $w(\chi)/2^7 = 5.145$ (i.e. weight pattern `(0,0,0,0,0,1,3)`), driving `h+` to `22%–24.5%` of $2^7 - 1 = 127$.

### Exact Slepian Minimal-$E_{\text{add}}$ Subspace Projection ($B_0=0$, edge$=0$, $\Phi_d=1$)
Solved exactly via SVD minimum-norm linear algebra in `script.py` (no solver warnings):

| $d$ | $v_{\text{lin}}$ | $B_0$-CS | Bucket 12 LB | $v_{\text{lin}}/(7/\vartheta^2)^d - 1$ | $(5/7)^d$ | $(3/7)^d$ | $\min r_p$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.615957 | 0.615957 | 0.489997 | -0.03146 | 0.71429 | 0.42857 | `8.20e-17` |
| 2 | 0.530712 | 0.496440 | 0.416974 | 0.31218 | 0.51020 | 0.18367 | `-4.60e-18` |
| 3 | 0.356490 | 0.323116 | 0.284024 | 0.38596 | 0.36443 | 0.07872 | `4.26e-18` |
| 4 | 0.221504 | 0.199391 | 0.181480 | 0.35410 | 0.26031 | 0.03374 | `-1.50e-17` |
| 5 | 0.134188 | 0.121752 | 0.113659 | 0.28989 | 0.18593 | 0.01446 | `-1.71e-07` |
| 6 | 0.080971 | 0.074573 | 0.070886 | 0.22386 | 0.13281 | 0.00620 | `-3.78e-06` |
| 7 | 0.049104 | 0.045987 | 0.044285 | 0.16706 | 0.09486 | 0.00266 | `-1.33e-06` |

$C_5^d$ calibration ($\rho = \sqrt{5}$): `d=2` gives `v_lin = 1.027109` (`b0_cs = 1.000000`, `v/norm - 1 = 0.02711`); `d=4` gives `v_lin = 1.094031` (`b0_cs = 1.058824`, `v/norm - 1 = 0.09403`).

### Bucket 25 Ablation (`s(chi) <= 1` + `C×C` RLT)
Adding `s(chi) <= 1` and clique$\times$clique RLT (`C×C`) to Bucket 25 still saturates at `Phi_ub = Psi_ub = 1.000000` for $d \ge 4$ at $\rho = \vartheta$ (`sum_s2 = 0.6557` at $d=4$, `0.5436` at $d=5$) and for $d \ge 3$ at $\rho = 3.30$ (`sum_s2 = 0.5523, 0.5429, 0.5193` at $d=3,4,5$).

---

## 3. What Was Killed (Honest Verdict)

- **Killed as a Species 1 candidate / $\Phi_d < 1$ certificate:** Although `r_p >= 0` breaks Bucket 21 (`6.2526^d -> 2.1099^d`) and the Slepian minimal-$E_{\text{add}}$ lower bound exceeds $(3/7)^d$ at $d=4..7$ (`0.354 -> 0.290 -> 0.224 -> 0.167` vs `0.034 -> 0.014 -> 0.006 -> 0.003`), **neither** certifies $\Phi_d < 1$, $\Psi_d < 1$, or $E_{\text{edge}} > 0$ at $d \ge 4$:
  1. Upper bounds on $E_k(x)$ and $E_k(y)$ from $x, y \in [0,1]$ are termwise redundant with Bucket 21 (Proposition 2).
  2. Bucket 25's degree-2 pseudo-moment satisfies `r_p >= 0`, `0 <= s <= 1`, `C×C`, `edge=0`, Proposition 1, Proposition 2, **and** the Slepian $E_{\text{add}}$ lower bound simultaneously while attaining $\Phi_d = \Psi_d = 1.000000$ for all $d \ge 4$.
  3. The Slepian excess over random decays like $(5/7)^d$ (driven by $|B_0|/7^d = (5/7)^d$), holds equally on $C_5^2$ and $C_5^4$, and every staged record sits `2.6x–12.9x` above Proposition 1 (and `20x–150x` above `v_lin`).
  4. On $P_d(\vartheta - \varepsilon)$, `B_0` leakage scales as $(7/(\vartheta \cdot 0.75302))^d ((\vartheta/\rho)^d - 1) \approx 2.802^d ((\vartheta/\rho)^d - 1)$, eroding any pure $B_0 = 0$ Slepian bound as $d$ grows.
  5. Therefore breaking $d \ge 4$ requires a genuine **non-degree-2 / $\ge$ 3-point moment coupling** (or inverse theorem on the flat-spectrum branch of Bucket 18), not $(E_{\text{add}}, E_k, \Psi_d)$ global energy inequalities alone.
