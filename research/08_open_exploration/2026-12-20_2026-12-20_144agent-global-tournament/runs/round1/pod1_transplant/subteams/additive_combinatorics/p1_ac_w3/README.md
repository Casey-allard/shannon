# `p1_ac_w3` — Multi-scale $L^p$ Schoen–Shkredov Energy–Clique Coupling on $\mathbb{Z}_7^d$

**Status:** `killed` (as a $\Theta(C_7) < \vartheta(C_7)$ separator) — **contains one exact proved all-$d$ theorem breaking Buckets 9 and 12, killed by $C_5$ calibration and fractional $P_d(\vartheta)$ collapse.**  
**Candidate:** `is_candidate = false`, `gate_passed = false` (no Species 1/2 breakthrough claimed).

## Closest Closed Buckets & Which Assumptions Break
- **Buckets 9 & 12 (broken):** Single-kernel Parseval and $U^2$ Cauchy–Schwarz see only the elementary Hölder excess $(1 - (3/7)^d)^{-(k-1)} - 1 \sim (k-1)(3/7)^d$. Lifting to higher-order additive energy $E_k(A)$ ($k \ge 3$), $L_\infty$, and multi-scale smoothing (`Q = {0,1}^d`, `B = {-1,0,1}^d`, $K_L = (I + u_1 A_{C_7})^{\otimes d}$) strictly beats the $(3/7)^d$ floor.
- **Buckets 20, 21, 25 (still block fractional $P_d(\vartheta)$):** Pure autocorrelation $E_k$ / $L^p$ constraints cannot bound $\Phi_d(\vartheta) < 1$ because constant $r(z) \equiv M^2/N$ is feasible (`min_E3_frac_over_rand = 1.000000`, `max_Phi_d_from_r_only = 1.000000` at $d=1,2$).

## 1. What Is Proved (Exact, All $d \ge 1$, Zero Symmetry Assumption)

### Theorem A — Exact Lovász Shell-1 Autocorrelation Bump
For any odd cycle $C_n$ ($n \ge 5$), set $u_1 = \frac{1}{2\cos(\pi/n)}$ and $K_L = (I + u_1 A_{C_n})^{\otimes d}$. For any independent set $A \subset C_n^{\boxtimes d}$ of size $M = \vartheta(C_n)^d$ (so $\hat{x}(\chi) = 0$ on $B_0 \setminus \{0\}$, $r_{A-A}(0) = M$, $r_{A-A}|_{B\setminus\{0\}} = 0$), evaluating $(K_L * r_{A-A})(e_1) = M$ gives the exact identity
$$\sum_{w' \in \{-1,0,1\}^{d-1}} u_1^{|w'|_H} r_{A-A}(2, w') = M \frac{1 - u_1}{u_1}.$$
Normalizing by the product probability measure $q(w') = u_1^{|w'|_H} / (n/\vartheta(C_n))^{d-1}$ yields:
$$\frac{\mathbb{E}_q[r_{A-A}(2, w')]}{M^2 / n^d} = \gamma(C_n) := \frac{1 - u_1}{u_1}\cdot \frac{n}{\vartheta(C_n)}.$$
- **$C_7$:** $\gamma(C_7) = 1.692021471630096$ ($L_\infty$ excess $\gamma(C_7) - 1 = 0.692021471630096 > 0$; single-peak forces $\widetilde{E}_k(A)/(M^{2k}/7^{d(k-1)}) > 1$ exponentially for $k/d > \ln 7 / \ln \gamma(C_7) = 3.7000$).
- **$C_5$:** $\gamma(C_5) = \frac{5-\sqrt{5}}{2} = 1.381966011250105$ (threshold $k/d > 4.9750$).
- Exact finite-$d$ normalized shell-1 floor $\tilde{\gamma}_d(C_n) = \gamma(C_n)\frac{1-(3/n)^d}{1-\vartheta(C_n)^{-d}}$ matches the full $D_{2n}^d \rtimes S_d$ LP `min_max_s_nondiag` to machine precision (`diff <= 1.04e-14`) across all $d=1\dots 8$ on $C_7$ and $d=1\dots 4$ on $C_5$.

### Theorem B — Cube-Packing $B$-Core Dominance of $E_k(S)$
For $S = A + \{0,1\}^d$, $r_{S-S}(u) \ge \mu_B(u)|A|$ on $B = \{-1,0,1\}^d$ implies $E_k(S) \ge |S|^k (1 + 2^{1-k})^d$. This beats a random subset of $\mathbb{Z}_n^d$ exponentially for fixed $k \ge 37$ on $C_7$ (`ratio_base = 0.9803` at $k=36$, `1.0342` at $k=37$), **and** for fixed $k \ge 15$ on tight $C_5$. Thus it detects only disjoint $2^d$-cube packing, not a $C_7$-vs-$C_5$ gap.

## 2. What Is Numerical

### A. $D_{14}^d \rtimes S_d$ Autocorrelation $E_k$ Sweep ($d=1\dots 8$, `autocorr_ek_sweep.py`)
Non-diagonal $E_k$ excess over the elementary Hölder floor scales as $\Theta(d(3/7)^d)$ (strictly beating $(3/7)^d$ by a linear factor in $d$, but still decaying exponentially to $0$):

| $d$ | $(3/7)^d$ | `min_max_s` | `E2_exc / (3/7)^d` | `E3_exc / (3/7)^d` | `E4_exc / (3/7)^d` | `E3_exc / (d*(3/7)^d)` |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.033736 | 1.648547 | 1.1655x | 4.2662x | 10.3497x | 1.0665 |
| 5 | 0.014458 | 1.671717 | 1.4064x | 5.2831x | 13.0078x | 1.0566 |
| 6 | 0.006196 | 1.682799 | 1.6238x | 6.2139x | 15.4785x | 1.0357 |
| 7 | 0.002656 | 1.687910 | 1.8201x | 7.1171x | 17.7483x | 1.0167 |
| 8 | 0.001138 | 1.690211 | 2.0096x | 7.9804x | 20.1931x | 0.9976 |

### B. Staged `C_7` Records vs Random-MIS vs `C_5` Controls (`script.py`, `shell_bump_check.py`)
Every record code, random-MIS control, and $C_5$ control was verified independent via exact $2^d$-clique packing $y = \mathbf{1}_{\{0,1\}^d}*x \le 1$. (Note: `d3_30` is a deterministic 30-vertex greedy+local-search independent set in $C_7^{\boxtimes 3}$, not the known max 33.)

| Code | $d$ | $M$ | rMIS $M$ | $E_2$/rand (rMIS) | $E_3$/rand (rMIS) | $E_6$/rand (rMIS) | $T_3$ | `B0(L2,L4,L6)` | `S1_q` | `S1_max` |
|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|
| `d4_108` | 4 | 108 | 81.0 | 4.331 (1.419) | 29.07 (2.47) | 2.46e4 (28.8) | 117.8 | (0.072,0.023,0.011) | 1.591 | 12.76 |
| `d5_367` | 5 | 367 | 237.0 | 6.025 (1.317) | 64.40 (2.07) | 3.19e5 (16.3) | 774.1 | (0.061,0.031,0.020) | 1.600 | 25.83 |
| `d6_1109` | 6 | 1109 | 705.0 | 2.810 (1.252) | 17.19 (1.82) | 5.73e4 (11.0) | 430.3 | (0.044,0.097,0.205) | 1.617 | 31.19 |
| `d7_3670` | 7 | 3670 | 2009.0 | 13.63 (1.210) | 433.3 (1.68) | 1.50e8 (8.19) | 2.83e4 | (0.017,0.014,0.013) | 1.760 | 134.70 |
| `d7_3686` | 7 | 3686 | 2009.0 | 8.289 (1.210) | 202.9 (1.68) | 3.44e7 (8.19) | 1.26e4 | (0.020,0.027,0.038) | 1.734 | 110.92 |
| `C5_d4_lin` | 4 | 25 | — | 24.00 | 600.0 | 9.38e6 | — | (0,0,0) | 1.382 | 25.00 |
| `C5_d4_nl` | 4 | 25 | — | 8.000 | 120.0 | 1.57e6 | — | (0,0,0) | 1.382 | 25.00 |

Shell-1 identity residual across all records: `<= 9.09e-13`. At `d=7`, `S1_unif` drops to `0.671`/`0.818` while `S1_q` jumps to `1.760`/`1.734` (axis-aligned concentration of record codes).

## 3. What Was Killed (Exact Failure Modes)
1. **Fixed-$k$ non-diagonal $E_k(A)$ excess:** Decays as $\Theta(d(3/7)^d) \to 0$ (beats raw $(3/7)^d$ by only a factor of $d$, not $c > 0$).
2. **$L_\infty$ / $k \ge 4d$ shell-1 bump as a $\Theta(C_7) < \vartheta(C_7)$ proof:** Tight $C_5^d$ (linear and nonlinear keyed-flat) satisfies the identical identity with $\gamma(C_5) = 1.381966 > 1$ and $k \ge 5d$.
3. **Pure autocorrelation $E_k$ / $L^p$ bounds on fractional $P_d(\vartheta)$:** Collapses completely (`min_E3_frac_over_rand = 1.000000`, `max_Phi_d_from_r_only = 1.000000`) because constant $r = M^2/N$ is feasible.
4. **Cube-packing $E_k(S)$ $B$-core dominance:** Beats random $\mathbb{Z}_n^d$ on both $C_7$ ($k \ge 37$) and tight $C_5$ ($k \ge 15$); blind to $C_7$-vs-$C_5$.
5. **High-$E_k$ empirical blow-up as an obstruction:** Non-monotone across staged records (`d6_1109` drops below `d5_367`, with `B0` $L^6$ share spiking to `20.5%`), mirroring Bohr-structure fluctuations rather than a universal ceiling.

## Files
- `script.py` → `output.json` (102.83s): full staged records, small `C_7`, random-MIS, `C_5` controls, analytic checks, and fractional $E_3$ LP.
- `autocorr_ek_sweep.py` → `autocorr_ek_sweep.json` (16.60s): exact $D_{14}^d \rtimes S_d$ autocorrelation $E_k$ ($k=2,3,4$) and $L_\infty$ sweep ($d=1\dots 8$).
- `shell_bump_check.py` → `shell_bump_check.json`: exact Shell-1 identity verification and scaling vs $d(3/7)^d$.
- `submission.json`: valid tournament submission matching `SUBMISSION_TEMPLATE.json`.
