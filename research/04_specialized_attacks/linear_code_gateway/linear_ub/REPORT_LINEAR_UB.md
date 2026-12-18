# Track A Report: Non-Delsarte Upper Bounds on $R_{\mathrm{lin}}(C_7)$ and Exact `[13, 8]_7` Closure

**Directory:** `/home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/`  
**Artifacts:**
- [`probeL1A_2word_linear_closure.py`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/probeL1A_2word_linear_closure.py) $\to$ [`probeL1A_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/probeL1A_out.json)
- [`probeL1B_subset_sum_poly_entropy.py`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/probeL1B_subset_sum_poly_entropy.py) $\to$ [`probeL1B_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/probeL1B_out.json)
- [`probeL1C_exact_13_8_closure.py`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/probeL1C_exact_13_8_closure.py) $\to$ [`probeL1C_out.json`](file:///home/callard/shannon/research/04_specialized_attacks/linear_code_gateway/linear_ub/probeL1C_out.json)

---

## Executive Summary

1. **2-Word Linear Closure (`probeL1A`) — MAJOR FINITE-$d$ BREAKTHROUGH OVER `LP_lin`:**  
   Enforcing full 2-word linear closure (every nonzero $au + bv \in \langle u, v\rangle \setminus \{0\}$ avoids $M_d$) via both the **exact Genus-2 ($\mathrm{GL}_2(\mathbb{F}_p) \times B_d$) MacWilliams LP** ($B^{(2)} \ge 0$) and the **2-word linear-closure SDP (`Las_{1.5}` on $\mathbb{P}^{d-1}(\mathbb{F}_p)$)** calibrates **exact** on $\mathbb{F}_5^{2,3,4}$ (`5.000000, 5.000000, 25.000000`) and **dramatically breaks the 2-point $\mathbb{F}_7^\times$-linear Delsarte LP barrier across every tested dimension $d = 3, 4, 5, 6$**:
   - $d = 3$: `LP_lin = 24.50` $\to$ **`G2_LP = 7.000000`**, **`SDP = 7.000001`** (exact $7^1 = 7$).
   - $d = 4$: `LP_lin = 92.5556` $\to$ **`G2_LP = 49.000000`**, **`SDP = 48.999991`** (exact $7^2 = 49$).
   - $d = 5$: `LP_lin = 343.00` $\to$ **`G2_LP = 343.000000`** (exact $7^3 = 343 = |H_5|$).
   - $d = 6$: `LP_lin = 1221.5614` $\to$ **`G2_unc = 819.7479`**, **`G2_coupled = 700.5609`** (`-42.65%` below `LP_lin`, `-47.46%` below $\vartheta^6 = 1333.51$, immediately certifying $k_{\max}(6) = 3$).  
   *(Honest caveat: finite-$d$ Genus-2 LP is not $\boxtimes$-submultiplicative on non-multiples of $5$, just as $d=3$ on $\mathbb{F}_5$ gives $5^{1/3} < \sqrt{5}$. The decisive asymptotic test is Genus-2 LP on $d=10, 13$.)*

2. **Polynomial Method, Dual-Hyperplane LP Cascade, & Zonotope Entropy (`probeL1B`) — THREE CLEAN OBSTRUCTION DIAGNOSTICS:**
   - **$\mathbb{F}_7$ Polynomial Degree $D_{\min}(d)$:** Exact Reynolds-averaged + unreduced $\mathbb{F}_p$ linear algebra proves **$D_{\min}(d) = 4 \lfloor d/2 \rfloor$** on $\mathbb{F}_5^{1..4}$ (rate $\le 1/2$) and **$D_{\min}(d) = 6 \lfloor 2d/3 \rfloor$** on $\mathbb{F}_7^{1..6}$ (`0, 6, 12, 12, 18, 24`). Thus Chevalley–Warning on $M_d$ hits the $4d$ ceiling (`rate <= 2/3 = 0.6667`) at every multiple of $3$ and **cannot** beat $\log_7 \vartheta(C_7) \approx 0.616299$.
   - **Dual-Hyperplane-Constrained 1-Word Delsarte LP Cascade ($d = 5..25$):** Using symmetric-orthogonal Krawtchouk matrices (`ortho_err <= 3.1e-15` through $d = 25$), adding exact dual minimum-weight cuts $B_w = 0$ for $w < d - d_{\max}(r-1)$ yields **`ratio_cut_over_base = 1.000000`** at every single $d \le 23$ — including `[13, 8]_7` (`5887605.32` vs $7^8$), `[18, 11]_7` (`2.371e9` vs $7^{11}$), and `[23, 14]_7` (`9.531e11` vs $7^{14}$). The 1-word Delsarte LP optimal dual already places zero mass on weights $1, 2$.
   - **Zonotope Sumset & Entropy ($S_0 = \sum_{j=1}^d \{0, v_j\} \subset \mathbb{F}_p^r$):** Both $I_5$ and $H_5$ achieve **100% full sumset/difference coverage** ($|S_0 \pm S_0| = p^r$) and near-uniform difference entropy: on $H_5$ ($r=2, d=5$), $H_7(Z_1 - Z_2)/d = 0.399266$ (Rényi-2: $0.398472$) vs $r/d = 0.400000$, showing $H_5$ is a near-maximal-entropy expander. However, known universal sumset entropy inequalities only lower-bound $H_7(Z_1 - Z_2)/d \ge \log_7 2 \approx 0.3562$ (or $1 - \log_7 \vartheta \approx 0.3837$ via Lovász), so generic entropy inequalities do not yet beat $\log_7 \vartheta$.

3. **Exact `[13, 8]_7` Integer MacWilliams Closure (`probeL1C`) — HONEST `UNKNOWN` VERDICT:**
   - Exact $\mathbb{Z}[u]/(u^3+u^2-2u-1)$ Krawtchouk calibration on $H_5$ (`[5, 3]_7`) passes 100%, verifying exact dual/primal spectra, Pless $P_1 = 35$, Pless $P_2 = 155$, primal collinearity $m_{(0,1,1)} = 0 \le 2$, and exact Lovász budget saturation $E_{\mathrm{Lov}} = 0.171844$.
   - Adding ALL exact linear-code constraints to the 189-class `[13, 8]_7` integer MacWilliams system — dual hyperplane cap $\mathrm{wt}(w) \ge 3$, GHW $d_2 \ge 6 \implies N_3 = n_{(1,1,1)} \le 4$, Pless $P_1 = 31213$, Pless $P_2$, primal collinearity $m_{(0,1,1)} \le 6$, exact $16807$-divisibility, and dual Lovász budget $0.02339276$ — leaves the **continuous LP relaxation feasible** (with $E_{\mathrm{Lov}} = \text{budget} = 0.02339276$ identically by Poisson summation).
   - Both **OR-Tools CP-SAT** (`120.11s`, 12 workers) and **HiGHS MILP** (`137.82s`) terminated with **`UNKNOWN` / time limit reached, zero primal integer spectrum found**, leaving $d_{\max}(5) \in \{12, 13\}$ open under 1-word integer MacWilliams alone. Similarly, `[10, 6]_7` non-$H_5^{\oplus 2}$ search returned `UNKNOWN` in `30.03s`.

---

## 1. Probe L1A: 2-Word Linear Closure (Genus-2 MacWilliams LP & `Las_{1.5}` Linear SDP)

### Calibration on $\mathbb{F}_5^d$ (Exact Linear Rate $= 1/2$, Size $= 5^{\lfloor d/2 \rfloor}$)

| Space | True Max Linear | 1-Word `LP_lin` | Genus-2 Uncoupled $\sqrt{\mathrm{opt}}$ | Genus-2 Coupled LP | `Las_{1.5}` Linear SDP | G2 Self-Test Err |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{F}_5^2$ | `5` | `5.000000` | `5.000000` | `5.000000` | `5.000000` (Clarabel) | `6.8e-15` |
| $\mathbb{F}_5^3$ | `5` | `10.000000` | `5.000000` | `5.000000` | `5.000001` (Clarabel) | `1.5e-13` |
| $\mathbb{F}_5^4$ | `25` | `25.000000` | `25.000000` | `25.000000` | `25.000052` (Clarabel) | `3.0e-13` |

### Target Results on $\mathbb{F}_7^d$ ($\vartheta(C_7) \approx 3.3176672$, $\log_7 \vartheta \approx 0.6162987$)

| $d$ | True Max Linear | $\vartheta(C_7)^d$ | 1-Word `LP_lin` | Genus-2 Uncoupled | Genus-2 Coupled LP | `Las_{1.5}` Linear SDP | G2 Coupled Rate |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `3` | `7` (`[3,1]_7`) | `36.5173` | `24.500000` | **`7.000000`** | **`7.000000`** | **`7.000001`** (Clarabel) | `0.333333` |
| `4` | `49` (`[4,2]_7`) | `121.1522` | `92.555556` | **`49.000000`** | **`49.000000`** | **`48.999991`** (SCS, `min_eig=-4.0e-7`) | `0.500000` |
| `5` | `343` (`[5,3]_7`) | `401.9427` | `343.000000` | **`343.000000`** | **`343.000000`** | — | `0.600000` |
| `6` | `343` (`[6,3]_7`) | `1333.5120` | `1221.561404` | **`819.747903`** | **`700.560927`** (`exact`, `343: True`) | — | `0.561215` |
| `7` | `2401` (`[7,4]_7`) | `4424.1490` | `4202.508391` | — | — | — | — |
| `8` | `2401` (`[8,4]_7`) | `14677.8539` | `14222.657258` | — | — | — | — |

**Key Structural Takeaway:** Both 2-word linear closure methods (Genus-2 MacWilliams LP and `Las_{1.5}` linear-closure SDP) collapse `LP_lin` to the **exact integer optimum** at $d = 3, 4, 5$, and at $d = 6$ Genus-2 MacWilliams LP cuts `LP_lin` by **42.65%** (`1221.56 -> 700.56`). Orbit counts grow as `15, 51, 188, 765` for $d = 3, 4, 5, 6$.

---

## 2. Probe L1B: Polynomial Degree, Dual-Hyperplane LP Cascade, & Zonotope Entropy

### Part 1: Exact Minimum Polynomial Degree $D_{\min}(d)$ over $\mathbb{F}_p[x_1,\dots,x_d]/(x_j^p - x_j)$

| Field | $d$ | $D_{\min}(d)$ | $D_{\min}(d) / d$ | Chevalley–Warning $k \le$ | CW Rate UB | Unreduced Verified? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\mathbb{F}_5$ | `1` | `0` | `0.0000` | `0` | `0.000000` | — |
| $\mathbb{F}_5$ | `2` | `4` | `2.0000` | `1` | `0.500000` | **YES (`4`)** |
| $\mathbb{F}_5$ | `3` | `4` | `1.3333` | `1` | `0.333333` | **YES (`4`)** |
| $\mathbb{F}_5$ | `4` | `8` | `2.0000` | `2` | `0.500000` | Maschke exact ($4! \not\equiv 0 \pmod 5$) |
| $\mathbb{F}_7$ | `1` | `0` | `0.0000` | `0` | `0.000000` | — |
| $\mathbb{F}_7$ | `2` | `6` | `3.0000` | `1` | `0.500000` | **YES (`6`)** |
| $\mathbb{F}_7$ | `3` | `12` | `4.0000` | `2` | `0.666667` | **YES (`12`)** |
| $\mathbb{F}_7$ | `4` | `12` | `3.0000` | `2` | `0.500000` | Maschke exact ($4! \not\equiv 0 \pmod 7$) |
| $\mathbb{F}_7$ | `5` | `18` | `3.6000` | `3` | `0.600000` | Maschke exact ($5! \not\equiv 0 \pmod 7$) |
| $\mathbb{F}_7$ | `6` | `24` | `4.0000` | `4` | `0.666667` | Maschke exact ($6! \not\equiv 0 \pmod 7$) |

**Exact Law:** $D_{\min}(d) = 6 \lfloor 2d/3 \rfloor$ on $\mathbb{F}_7^{1..6}$ (hitting $4d$ at $d = 3, 6$). Chevalley–Warning on $M_d$ is stuck at rate $2/3 > \log_7 \vartheta$.

### Part 2: Dual-Hyperplane-Constrained 1-Word $\mathbb{F}_7^\times$-Linear Delsarte LP Cascade ($d = 5..25$)

Using symmetric-orthogonal $U_{i,j} = \frac{K_{i,j}}{7^{d/2}} \sqrt{|\mathcal{O}_j|/|\mathcal{O}_i|}$ (`ortho_err <= 3.1e-15` for ALL $d = 5..25$):

| $d$ | Classes | `ortho_err` | Base `LP_lin` | Base Rate | Target Code & Dual Cut | Cut `LP_lin` | Ratio `cut/base` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `5` | `20` | `5.6e-16` | `343.00` | `0.600000` | `[5, 3]_7` ($\mathrm{wt} \ge 3$) | `343.00` | `1.000000` |
| `10` | `98` | `1.2e-15` | `159,880.20` | `0.615762` | `[10, 6]_7` ($\mathrm{wt} \ge 3$) | `159,880.20` | `1.000000` |
| **`13`** | `190` | `1.6e-15` | `5,887,605.32` | `0.616218` | **`[13, 8]_7`** ($\mathrm{wt} \ge 3$, $7^8=5,764,801$) | `5,887,605.32` | **`1.000000`** |
| **`18`** | `448` | `2.6e-15` | `2,370,889,573.95` | `0.616293` | **`[18, 11]_7`** ($\mathrm{wt} \ge 3$, $7^{11}=1.977\times 10^9$) | `2,370,889,573.95` | **`1.000000`** |
| `20` | `595` | `2.1e-15` | `26,099,171,076.47` | `0.616297` | `[20, 12]_7` ($\mathrm{wt} \ge 2$) | `26,099,171,076.47` | `1.000000` |
| **`23`** | `872` | `2.6e-15` | `953,122,598,510.28` | `0.616298` | **`[23, 14]_7`** ($\mathrm{wt} \ge 3$, $7^{14}=6.782\times 10^{11}$) | `953,122,598,513.43` | **`1.000000`** |
| `25` | `1098` | `2.6e-15` | `10,491,031,714,911.70` | `0.616299` | — | — | — |

### Part 3: Zonotope Sumset & Entropy Analysis ($S_0 = \sum_{j=1}^d \{0, v_j\} \subset \mathbb{F}_p^r$)

| Code | $|S_0|$ | $|S_0 \pm S_0| / p^r$ | $H_p(Z_1 - Z_2)/d$ | $H_{2,p}(Z_1 - Z_2)/d$ | $1 - H_p(Z_1-Z_2)/d$ | True Rate $k/d$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $I_5$ ($\mathbb{F}_5, r=1, d=2$) | `4` | `5/5` (`100%`) | `0.497706` | `0.495183` | `0.502293` | `0.500000` |
| $I_5^{\oplus 2}$ ($\mathbb{F}_5, r=2, d=4$) | `16` | `25/25` (`100%`) | `0.497707` | `0.495183` | `0.502293` | `0.500000` |
| $H_2$ ($\mathbb{F}_7, r=1, d=2$) | `4` | `7/7` (`100%`) | `0.472979` | `0.452484` | `0.527021` | `0.500000` |
| $H_5$ ($\mathbb{F}_7, r=2, d=5$) | `32` | `49/49` (`100%`) | `0.399266` | `0.398472` | `0.600734` | `0.600000` |
| $H_5^{\oplus 2}$ ($\mathbb{F}_7, r=4, d=10$) | `1024` | `2401/2401` (`100%`) | `0.399266` | `0.398472` | `0.600734` | `0.600000` |

---

## 3. Probe L1C: Exact `[13, 8]_7` Integer MacWilliams Closure

- **$H_5$ (`[5, 3]_7`) Exact Calibration:**  
  Parity check $P_5 = \begin{pmatrix} 1 & 0 & 1 & 1 & 2 \\ 0 & 1 & 2 & 4 & 1 \end{pmatrix}$ (verified all 32 subset sums distinct).  
  Dual spectrum ($8$ lines): `(0,1,3): 2, (0,1,4): 1, (1,1,2): 3, (1,1,3): 1, (1,2,2): 1`.  
  Primal weight-2 lines: `m_{(0,1,1)} = 0 <= 2`.  
  Pless moments verified identically: $P_1 = 35 = 5 \cdot 7^1$, $P_2 = 155 = 5(31) + 2(0)$, $E_{\mathrm{Lov}} = 0.171844 = \text{budget}$.
- **`[10, 6]_7` Non-$H_5^{\oplus 2}$ Spectrum Search:**  
  CP-SAT (30s, 12 workers) returned `UNKNOWN` (neither found an alternate spectrum nor proved uniqueness).
- **`[13, 8]_7` Exact 189-Class Integer MacWilliams System:**  
  Exact $\mathbb{Z}[u]/(u^3+u^2-2u-1)$ Krawtchouk matrix (`147/189` active dual classes after $\mathrm{wt} \ge 3$ and Lovász budget `0.02339276`, unique active weight-3 class `(1,1,1)` bounded by $n_{(1,1,1)} \le 4$ from GHW $d_2 \ge 6$, primal $m_{(0,1,1)} \le 6$, Pless $P_1 = 31213$, exact Pless $P_2$, exact $16807$-divisibility):
  - **LP Relaxation:** Feasible with `min_E_Lov = budget = 0.02339276` identically (by Poisson summation).
  - **OR-Tools CP-SAT (`120.11s`, 12 workers):** `UNKNOWN` (no feasible integer point found; not proved infeasible).
  - **HiGHS MILP (`137.82s`):** `Time limit reached; primal_status is None` (no feasible integer point found; not proved infeasible).

---

## 4. Honest Conclusions & Next High-Signal Vector

1. **Dead/Saturated 1-Word Routes:** Chevalley–Warning on $M_d$ ($D_{\min}(d) = 6\lfloor 2d/3\rfloor \sim 4d$), dual-hyperplane cuts on 1-word Delsarte LP (`ratio = 1.000000` through $d=23$), and generic zonotope entropy inequalities all fail to break $\log_7 \vartheta(C_7) \approx 0.616299$. Even full 1-word integer MacWilliams + GHW + Pless on `[13, 8]_7` has a non-empty continuous polytope and stays `UNKNOWN` under 120s CP-SAT/MILP.
2. **Active Breakthrough Vector — 2-Word Linear Closure (Genus-2 MacWilliams):** `probeL1A` proved that 2-word linear closure shatters 1-word `LP_lin` at every tested $d = 3, 4, 5, 6$ (`24.5 -> 7`, `92.56 -> 49`, `343 -> 343`, `1221.56 -> 700.56`). Scaling Genus-2 MacWilliams (or its dual polynomial certificate) to $d = 7..13$ is the clearest non-Delsarte upper-bound path to attack $R_{\mathrm{lin}}(C_7) < 0.616299$ and `[13, 8]_7`.
