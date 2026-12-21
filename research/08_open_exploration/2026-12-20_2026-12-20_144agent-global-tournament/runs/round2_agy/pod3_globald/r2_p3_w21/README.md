# `r2_p3_w21` — 3-Point $S_3$-Coupled Gibbs KL Dual (`d=4..7`, Integer $M$)

**Verdict:** **`killed`** under Gate v8 (`2026-12-20-v8`, `passed: false`, `failed_checks: ["species1.c5_null_separation"]`, exit code `2`).  
**Closest obstruction buckets:** `10, 12, 21, 22, 25, 27, 35, 36`.

Extends Round-1 `P3-W23-EDGE-SHELL-GIBBS-KL` (degree-2 $e_1, \dots, e_d$ at irrational $M = \vartheta(C_7)^d$) to **integer** $M \in \{\lceil \vartheta^d \rceil, \lfloor \vartheta^d \rfloor\}$ and explicit **3-point / $S_3$-symmetric bispectrum** constraints on $B(\chi_1, \chi_2) = \hat{p}(\chi_1)\hat{p}(\chi_2)\hat{p}(-\chi_1-\chi_2)$ over $\Omega_3 = \{(\chi_1,\chi_2,\chi_3) \in \Omega^3 : \chi_1+\chi_2+\chi_3=0\}$, with explicit `C_5 @ sqrt(5)` null-separation testing.

---

## 1. Proved / Exact Results

1. **Integer $M = \lceil \vartheta(C_7)^d \rceil$ is already infeasible at degree 2 (Lovász alone):**
   For $R = q^d/M - 1$, the exact edge-zero equalities $\mathbb{E}_q[e_r] = -\binom{d}{r}2^r/R$ force
   $$\mathbb{E}_q\!\left[\hat{K}_{\mathrm{Lov}}^{\otimes d}\right] = \frac{q^d}{M}\cdot\frac{1 - M/\vartheta(C_q)^d}{q^d/M - 1}.$$
   - At $M = \lceil \vartheta(C_7)^d \rceil \in \{122, 402, 1334, 4425\}$ ($d=4..7$), this expectation is strictly negative, contradicting $\hat{K}_{\mathrm{Lov}}^{\otimes d} \ge 0$ (`full_feasible_deg2: false`, dual unbounded above at degree 2 — no 3-point constraint needed).
   - At $M = \lfloor \vartheta(C_7)^d \rfloor \in \{121, 401, 1333, 4424\}$, restricting $\operatorname{supp}(q) \subseteq B_{\ge 1}$ is **false** (since $M < \vartheta^d$ forces positive $B_0 \setminus \{0\}$ mass), while the full-band problem on $\mathbb{Z}_7^d \setminus \{0\}$ is strictly feasible.
   - For $C_5$, $M = \sqrt{5}^d$ is an exact integer at even $d$ (`25, 125`), so $\lceil \sqrt{5}^d \rceil = \sqrt{5}^d$ is feasible; odd $d$ (`56, 280`) is infeasible at degree 2.

2. **Exact $C_5 @ \sqrt{5}$ null-separation impossibility for raw $D_{\mathrm{KL}}(q \| u)$:**
   For any valid constraint set $\mathcal{C}_{2+3} \subseteq \mathcal{C}_2$ extending degree-2 $e_1, \dots, e_d$ with 3-point / $S_3$ constraints holding for all $0$-$1$ independent sets, monotonicity gives
   $$D_{2+3}^*(C_5) \ge D_2^*(C_5) = \begin{cases} 0.152622,\ 0.092649,\ 0.056365,\ 0.034297 & (\text{full band } \mathbb{Z}_5^d \setminus \{0\},\ d=4..7), \\ 0.015421,\ 0.012019,\ 0.008650,\ 0.005916 & (\text{band } B_{\ge 1},\ d=4..7). \end{cases}$$
   All exceed Gate v8's `<= 1e-9` tolerance by $10^6$–$10^8\times$.

3. **Exact $S_3$-bispectrum identities (verified to $\le 4.3\times 10^{-9}$ across all 8 codes):**
   - $S_3 := \sum_{\Omega_3} B = R(R - 1)$.
   - $S_3^{(e_r)} := \sum_{\Omega_3} e_r(\chi_1) B = -\binom{d}{r}2^r (R - 1)$, so $S_3^{(e_r)} / S_3 = \bar{e}_r(M)$ identically.
   - $S_3^{(e_a,e_b)} := \sum_{\Omega_3} e_a(\chi_1) e_b(\chi_2) B = e_a(0)e_b(0) - R\,\mathbb{E}_q[e_a e_b]$.
   - **Complex clique-weighted identity:** Because $|I \cap (x - \{0,1\}^d)| \le 1$, for any $\alpha \in \mathbb{C}$ with $a_v = \alpha^{|v|}$ on $\{0,1\}^d$ ($\hat{a}(\chi) = \prod_j (1 + \alpha \omega^{-\chi_j})$),
     $$\sum_{\Omega_3} \hat{a}(\chi_1)\hat{a}(\chi_2)\hat{a}(\chi_3) B = \frac{q^{2d}}{M^2}(1 + \alpha^3)^d - (1+\alpha)^{3d} - 3(1+\alpha)^d\!\left(\frac{q^d}{M}(1+\alpha^2)^d - (1+\alpha)^{2d}\right).$$

4. **Physical-space 3-point support KL (`physical_r3_support_kl`):**
   Exact inclusion-exclusion on $\{(u,v) \in \mathbb{Z}_q^{2d} : u, v, u-v \notin \{-1,0,1\}^d \setminus \{0\}\}$ yields $D_{\mathrm{KL}}(r_3 \| u_{\mathbb{Z}_q^{2d}}) \sim 3(3/q)^d$ (`0.102035..0.007975` on $C_7$ vs larger `0.416088..0.085261` on $C_5$ at $d=4..7$), failing `C_5` null separation and matching the trivial $(3/7)^d$ exponent.

---

## 2. Numerical Results (`output.json`, `runtime = 10.471 s`)

### A. 3-Point / $S_3$ Modulus Constraints on $q_2^*$ (`rhs / lhs > 1.0` required to cut $q_2^*$)

| Suite | $d=2$ max ratio | $d=3$ | $d=4$ | $d=5$ | $d=6$ | $d=7$ |
|---|---:|---:|---:|---:|---:|---:|
| `C7_floor_full` | **`1.9068`** (`exp(i*pi/7)`) | `0.3074` | `0.1374` | `0.0651` | `0.0337` | `0.0175` |
| `C7_th_b1` | **`2.1379`** (`exp(i*pi/7)`) | `0.4886` | `0.1488` | `0.0672` | `0.0340` | `0.0176` |
| `C5_th_full` | **`1.4083`** (`exp(i*pi/5)`) | `0.4106` | `0.2438` | `0.1536` | `0.1001` | `0.0660` |
| `C5_th_b1` | **`1.4083`** (`exp(i*pi/5)`) | `0.4106` | `0.2438` | `0.1536` | `0.1001` | `0.0660` |

- **Exact $d=2$ active cut (`d2_active_s3_solve`):**
  - `C_7^2` (`th^2`, `b1`, $\alpha = e^{i\pi/7}$): $D_2 = 0.035637 \to D_{2+S_3} = 0.164853$ (`delta = +0.129216`, `converged = true`, `eq_err = 1.5e-15`, `s3_res = -2.2e-16`).
  - `C_5^2` (`M=5`, `b1`, $\alpha = 1$): `delta = 0.000000` (slack `+0.067`); $\alpha = e^{i\pi/5}$: `0.013965 -> 0.042750` (`delta = +0.028784`, `eq_err = 1.7e-16`, `s3_res = -8.0e-11`, SLSQP stopped at `ftol` with `converged = false`).
- **For all $d = 3..7$:** every tested 3-point / $S_3$ constraint (`1`, `e_r`, `e_r e_r`, clique-weighted $\alpha$, `r^2`/`r^3` Jensen bounds, `r*(r*A_1)^2 >= 0`, `(r*A_1)^3 >= 0`) is strictly slack on $q_2^*$, so the pure 3-point increment is **`delta = 0.000000`**.
- **Asymptotic exponential slack (`asymptotic_s3_slack_rates`):**
  Modulus-relaxed clique-weighted $S_3$ ratios decay per dimension as at most `0.549014` on $C_7$ (`1/sqrt(vartheta(C_7))`; best 1D factor `1.000000`, best 2D `{0,1}^2` factor `1.000000 < 3.317667`) and `0.681098` on $C_5$ (best 1D factor `1.018479` at $r=1, \theta=110^\circ$, best 2D factor `1.019422 < 2.236068`).

### B. 2-Point Delsarte Ablation (`k_2, k_3 >= 0`, NOT 3-Point!)

On `C_7`, the degree-2 Gibbs minimizer $q_2^*$ first goes negative at non-edge `(3,0,...,0)` at $d=6,7$ (`step3` = `-0.0434, -0.0704` full; `-0.0483, -0.0713` b1):
- `C7_floor_full`: `delta = 0.0, 0.0, 0.000080, 0.000180` (`d=4..7`, far below `(3/7)^d = 0.006196, 0.002656`).
- `C7_th_b1`: `delta = 0.0, 0.0, 0.000100, 0.000185` (`d=4..7`).
- `C5_th_full`: `delta = 0.0, 0.0, 0.0, 0.0` (`d=4..7`, `step2 > 0`).
*(Still pure 2-point Delsarte — Bucket 10, satisfied by $X_{\mathrm{th}}^{\otimes d} \ge 0$.)*

### C. Staged Record-Code Bispectrum Audits (Empirical, Zero-Conflict Verified)

| Code | $q, d, M$ | $D_{\mathrm{KL}}^{\mathrm{obs}}$ | `s3_err` | `s3_e1_err` | `s3_e1e1_err` | `s3_alpha_err` | `eff = S3/S3_abs` | `T3 / rand` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_d2_M5` | `5, 2, 5` | `1.7918` | `7.1e-15` | `1.1e-14` | `1.1e-14` | `1.8e-14` | `1.0000` | `4.50x` |
| `C5_d4_keyed_flat_M25` | `5, 4, 25` | `1.9169` | `5.7e-13` | `2.8e-13` | `1.4e-14` | `1.3e-12` | `0.5982` | `5.42x` |
| `C7_d4_M108` | `7, 4, 108` | `1.9138` | `2.8e-13` | `8.5e-14` | `5.0e-14` | `5.3e-12` | `0.3294` | `5.53x` |
| `C7_d5_M367` | `7, 5, 367` | `2.3429` | `2.7e-12` | `5.7e-14` | `4.0e-13` | `5.8e-11` | `0.2236` | `10.03x` |
| `C7_d6_M1109` | `7, 6, 1109` | `1.3676` | `1.8e-11` | `2.3e-13` | `1.4e-12` | `4.6e-10` | `0.0748` | `2.09x` |
| `C7_d6_M1118` | `7, 6, 1118` | `1.4900` | `1.8e-11` | `6.8e-13` | `1.6e-12` | `4.0e-10` | `0.0774` | `3.30x` |
| `C7_d7_M3670` | `7, 7, 3670` | `3.4400` | `5.1e-11` | `2.7e-12` | `6.4e-12` | `4.0e-09` | `0.1554` | `30.14x` |
| `C7_d7_M3686` | `7, 7, 3686` | `2.7435` | `5.1e-11` | `2.3e-12` | `5.0e-12` | `4.3e-09` | `0.0936` | `14.47x` |

---

## 3. Gate v8 Result & Reproduction

- `manifest.json` + `evaluate.py` -> `gate_result.json`: **`passed: false`**, **`failed_checks: ["species1.c5_null_separation"]`**.
- `values` (`C_7`, integer $M = \lfloor \vartheta^d \rfloor$, full band): `d4=0.339174, d5=0.234288, d6=0.171663, d7=0.123168`.
- `c5_control` (`C_5`, $M = \sqrt{5}^d$, full band): `d4=0.152622, d5=0.092649, d6=0.056365, d7=0.034297` (all `>> 1e-9`).

```bash
DIR="research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w21"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error "$DIR/script.py" > "$DIR/output.json"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/checks/verify_candidate.py \
  --manifest "$DIR/manifest.json" --json-out "$DIR/gate_result.json"
```
