# `r2_p1g1_w1` — 3-Point Hypergraph Entropy & Han-Style Global-in-$d$ Coupling on $P_d(\rho)$

**Pod:** `pod1_transplant` / **Subteam:** `g1_global_positivity`  
**Status:** `proved (written proof)` (exact structural theorems & inequalities verified to machine precision; **NOT** a $\Theta(C_7) < \vartheta(C_7)$ proof — `is_candidate: false`, `gate_passed: false`).

## Scope & Exclusions Honored
- Directly targets $x \ge 0$, $\sum_v x_v = M = \rho^d$, $y = 1_{\{0,1\}^d} * x \le 1$, and Lovász optimality $B_0 = 0$ (Model I) vs. relaxed Lovász energy (Model II) past the $d=5$ $w(\chi) > 2^d$ sign flip (Buckets 21, 25, 35).
- Explicitly avoids `T4-SHEARER-TC-1118` (cube-injection $k$-body Shearer on $U = X - V \pmod 7$), single-vertex $P_3^d$ local Lovász fields $\Phi_I(x)$, Bucket 21 pure $g$-Parseval water-filling (dropping $x \ge 0$), Bucket 25 degree-2 RLT-2/Shor LP, and Bucket 35 constant-$r$ autocorrelation collapse.
- Zero protected files touched; zero subagents spawned; zero git commands.

---

## 1. Proved Theorems (`proved (written proof)`)

Let $n \ge 3$ be odd, $d \ge 1$, $N = n^d$, $M = \rho^d$, $e_{\mathrm{Lov}} = \frac{1}{2\cos(\pi/n)}$, $\vartheta = \frac{n\cos(\pi/n)}{1+\cos(\pi/n)}$, and $M_n = I + e_{\mathrm{Lov}} A_{C_n}$. Define $B_0 = \{\chi \neq 0 : \lambda(\chi) > 0\}$ and $B_{\ge 1} = \{\chi : \lambda(\chi) = 0\}$ where $\lambda(\chi) = \prod_{j=1}^d (1 + 2e_{\mathrm{Lov}}\cos(2\pi\chi_j/n)) \ge 0$.

### Theorem 1 — Exact Pointwise Lovász Identity & All-$k$ Moment Tower (Model I: Exact $B_0 = 0$)
For every $x \in P_d(\rho) := \{x \ge 0 : \sum x = M,\; \hat{x}|_{B_0} = 0,\; y = 1_{\{0,1\}^d} * x \le 1\}$:
1. $(M_n^{\otimes d} x)_v = c_d := (\rho/\vartheta)^d$ **pointwise** for every $v \in \mathbb{Z}_n^d$ (since $\lambda|_{B_{\ge 1}} = 0$ and $\hat{x}|_{B_0} = 0$, only $\chi = 0$ survives).
2. Since $x \ge 0$ and $e_{\mathrm{Lov}} > 0$, $0 \le x_v \le c_d$ for all $v$.
3. Multiplying by $x_v^k$ ($k \ge 1$) and summing gives the exact tower (including 3-point $k=2$):
   $$\Phi_d^{(k+1)}(x) + E_{\mathrm{Lov}}^{(k+1)}(x) = c_d \, \Phi_d^{(k)}(x), \qquad \Phi_d^{(k)} = \frac{1}{M}\sum_v x_v^k,\; E_{\mathrm{Lov}}^{(k+1)} = \frac{1}{M}\sum_{u \sim v} e_{\mathrm{Lov}}^{\mathrm{Ham}(u,v)} x_u x_v^k \ge 0.$$
4. At $\rho = \vartheta - \varepsilon$ **under exact $B_0 = 0$**, this trivially forces $1 - \Phi_d^{(2)}(x) \ge 1 - (\rho/\vartheta)^d$ and $h_0(x) = -\frac{1}{M}\sum_v x_v \log_2 x_v \ge d\log_2(\vartheta/\rho) > 0$ for **all** $d \ge 1$, while giving $0$ identically on $C_5 @ \sqrt{5}$.

**Critical limitation (why Model I $\neq \Theta(C_7)$):** A real independent set $I$ of size $M = (\vartheta - \varepsilon)^d$ does **not** satisfy $B_0 = 0$; its exact $B_0$-energy is $e_{B_0}(1_I) = \frac{1}{NM}\sum_{\chi \in B_0} \lambda(\chi)|\hat{x}(\chi)|^2 = 1 - M/\vartheta^d > 0$ (Model II).

### Theorem 2 — Global-in-$d$ Cube-Hypergraph Han/Shearer Entropy Hierarchy & Sign-Flip-Free 3-Point Coupling (Valid for ALL $x \ge 0, y \le 1$)
Let $X \sim x/M$, $U \sim \mathrm{Unif}(\{0,1\}^d)$ independent, $Y = X + U \sim y/(2^d M)$, and for $S \subseteq [d]$ let $y_S = 1_{\{0,1\}^S} * x \in [0, 1]$, $h_k(x) := \binom{d}{k}^{-1} \sum_{|S|=k} \big(-\frac{1}{2^k M}\sum_w y_S(w)\log_2 y_S(w)\big)$. Let $D_r(w) := y_w^r - \sum_{u \in \{0,1\}^d} x_{w-u}^r \ge 0$. Then for **every** $d \ge 1$:
1. **Exact Han/Shearer cube sandwich:** $H(X \mid Y) = h_0 - h_d = \mathbb{E}_Y[H(U \mid Y)] \ge 0$ (zero iff $\operatorname{supp}(x)$ is an independent set), and
   $$0 \le d(h_0 - h_1) \le \frac{d}{k}(h_0 - h_k) \le H(X \mid Y) \le \frac{d}{d-k}(h_k - h_d) \le d(h_{d-1} - h_d) \le d.$$
2. **Exact 3-point concavity ($d \ge 2$):** $I(U_i; U_j \mid U_{-\{i,j\}}, Y) = -h_0 + h_1^{(i)} + h_1^{(j)} - h_2^{(i,j)} \ge 0$.
3. **Exact 3-point physical coupling** (via $-\ln p \ge (1-p) + \frac{1}{2}(1-p)^2$ and $0 < y_w \le 1$):
   $$H(X \mid Y) \ge \frac{1}{2^d M \ln 2} \sum_{w : y_w > 0} \left(\frac{2 D_2(w)}{y_w} - \frac{D_3(w)}{2 y_w^2}\right),$$
   $$H(X \mid Y) \ge \frac{1}{\ln 2}\left(E_{\mathrm{edge}}^{(2)}(x) + \frac{1}{2^d M}\sum_w (1 - y_w) D_2(w)\right) \ge 0.$$
4. **Exact 3-point cube-triangle functional:**
   $$\mathcal{K}_3(x) := \frac{1}{2^d M}\sum_w \Big(y_w^3 - 3 y_w \sum_{u \in \{0,1\}^d} x_{w-u}^2 + 2\sum_{u \in \{0,1\}^d} x_{w-u}^3\Big) \ge 0,$$
   with exact Fourier kernel $K_3(\chi_1,\chi_2,\chi_3) = \hat{g}(\chi_1)\hat{g}(\chi_2)\hat{g}(\chi_3) - (w(\chi_1)+w(\chi_2)+w(\chi_3)) + 2\cdot 2^d$ ($\chi_1 + \chi_2 + \chi_3 = 0$).
5. **Exact sign-flip-free Cube-Lovász decomposition & bound:** With $p = \cos(\pi/n) \in (0, 1)$, $M_n = e_{\mathrm{Lov}} G_1 - (2e_{\mathrm{Lov}}-1)I$ inverts to $G^{\otimes d} = 2^d \sum_{S \subseteq [d]} p^{|S|}(1-p)^{d-|S|} (M_n^{\otimes S} \otimes I^{\otimes S^c})$, giving
   $$\Psi_d(x) = \sum_{S \subseteq [d]} p^{|S|}(1-p)^{d-|S|} A_S(x), \qquad A_S(x) := \frac{1}{M}\langle x, (M_n^{\otimes S} \otimes I^{\otimes S^c}) x\rangle \ge \Phi_d^{(2)}(x),$$
   where **every** operator $M_n^{\otimes S} \otimes I^{\otimes S^c} \succeq 0$ has nonnegative eigenvalues (completely bypassing the $d=5$ $w(\chi) > 2^d$ sign flip), and
   $$E_{\mathrm{edge}}^{(2)}(x) = \Psi_d(x) - \Phi_d^{(2)}(x) \ge \cos(\pi/n)^d \, E_{\mathrm{Lov}}^{(2)}(x) \qquad \forall d \ge 1.$$
   On $P_d(\vartheta)$ (exact $B_0 = 0$), $E_{\mathrm{Lov}}^{(2)}(x) = 1 - \Phi_d^{(2)}(x)$, so $H(X \mid Y) \ge \frac{\cos(\pi/n)^d}{\ln 2}(1 - \Phi_d^{(2)}(x))$.

### Theorem 3 — Exact $I_{1/2}$ Threshold Reduction (Directional Warning: Not Circularly Claimed!)
For any $x \ge 0$ with $\sum x = M$ and $y = 1_{\{0,1\}^d} * x \le 1$, the set $I_{1/2}(x) := \{v : x_v > 1/2\}$ is **always** an independent set of $C_n^{\boxtimes d}$ (if $u \sim v$ both have $x > 1/2$, their shared $2^d$-cube violates $y_w \le 1$). Therefore:
$$1 - \Phi_d^{(2)}(x) \ge \frac{1}{2}\left(1 - \frac{|I_{1/2}(x)|}{M}\right), \qquad h_0(x) \ge 1 - \frac{|I_{1/2}(x)|}{M}.$$
This maps $\alpha(C_n^{\boxtimes d})/\vartheta^d < 1$ to non-Booleanity on $P_d(\vartheta)$ (and vanishes on tight $C_5^{2k}$); it is **not** a proof that $\alpha(C_7^{\boxtimes d})/\vartheta^d < 1$.

---

## 2. Exact Numerical Verification (`script.py` -> `output.json`, Python 3.15 `-W error`)

### Machine-Precision Identity Checks (All Passed)
| Check | Max Error / Violation |
|---|---:|
| `k3_fourier_rel_err_c7_d1` / `d2` | `1.115e-13` / `1.575e-14` |
| `max_lovasz_pointwise_err_model1` | `2.557e-11` |
| `max_mom2_id_err` / `max_mom3_id_err` | `0.000e+00` / `1.388e-17` |
| `max_cube_lovasz_decomp_err` ($d \le 4$) | `2.220e-16` |
| `max_han_lower_violation` / `max_han_upper_violation` | `6.217e-15` / `2.665e-15` |
| `max_3pt_cmi_violation` | `2.665e-15` |
| `max_K3_negativity_violation` | `1.862e-16` |
| `max_inv_y_3pt_bound_violation` / `max_pinsker3_bound_violation` | `0.0` / `0.0` |
| `max_signflip_free_ineq_violation` | `1.665e-16` |
| `max_real_record_e_B0_vs_pred_err` | `1.110e-15` |

### Exact `d=4..7` $C_7$ Model I (`B_0=0`, $\rho = \vartheta$) vs. Model II Real Records
| Instance | $\Phi_2$ | $E_{\text{edge}}^{(2)}$ | $e_{B_0}$ | $H(X \mid Y)$ | $\mathcal{K}_3$ | `pinsker3_lb` | `sf_free_lb` | `w>2^d` excess |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C7_d1_max_x0` (LP) | `0.491760` | `0.457908` | `0.00000` | `0.973979` | `0.000000` | `0.869453` | `0.457908` | — |
| `C7_d2_max_x0` (LP) | `0.321921` | `0.588101` | `0.00000` | `1.626913` | `0.205747` | `1.251723` | `0.550427` | — |
| `C7_d3_max_x0` (LP) | `0.193163` | `0.671466` | `0.00000` | `2.424824` | `0.365444` | `1.576189` | `0.590086` | — |
| `C7_d4_single_mode` ($B_0=0$) | `0.081540` | `0.750429` | `0.00000` | `3.418733` | `0.521000` | `1.884313` | `0.605201` | `0.000000` |
| `C7_d5_single_mode` ($B_0=0$) | `0.038646` | `0.749981` | `0.00000` | `4.418733` | `0.550433` | `2.022217` | `0.570732` | `0.008610` |
| `C7_d6_single_mode` ($B_0=0$) | `0.018316` | `0.729227` | `0.00000` | `5.418733` | `0.533748` | `2.092639` | `0.525086` | `0.015143` |
| `C7_d7_single_mode` ($B_0=0$) | `0.008681` | `0.699919` | `0.00000` | `6.418733` | `0.497676` | `2.128218` | `0.477729` | `0.017663` |
| `C7_record_d4_M108` | `1.000000` | `0.000000` | `0.10856` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.000000` |
| `C7_record_d5_M367` | `1.000000` | `0.000000` | `0.08693` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.0011` |
| `C7_record_d6_M1118` | `1.000000` | `0.000000` | `0.16161` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.0460` |
| `C7_record_d7_M3670` | `1.000000` | `0.000000` | `0.17046` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.1386` |
| `C7_record_d7_M3686` | `1.000000` | `0.000000` | `0.16685` | `0.000000` | `0.000000` | `0.000000` | `0.000000` | `0.125028` |

### `C_5 @ sqrt(5)` Calibration Nulls & `w(\chi) > 2^d` Sign-Flip Refutation
| Instance | $\Phi_2$ | $E_{\text{edge}}^{(2)}$ | $H(X \mid Y)$ | $\mathcal{K}_3$ | `w>2^d` share in $B_{\ge 1}$ | `w>2^d` excess | `sf_free_lb` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C5_d2_tight_01` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0000` |
| `C5_d4_tight_01` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0833` | `0.0000` | `0.0000` |
| `C5_d5_frac_B0_0` | `0.4472` | `0.4472` | `1.0000` | `0.0000` | — | `0.1431` | `0.1916` |
| `C5_d6_tight_01` | `1.0000` | `0.0000` | `0.0000` | `0.0000` | `0.0968` | **`0.2880`** | `0.0000` |
| `C5_d7_frac_B0_0` | `0.4472` | `0.4472` | `1.0000` | `0.0000` | — | `0.3005` | `0.1254` |

---

## 3. Classification: Proved / Exact / Numerical / Killed

- **Proved (written proof):** Theorems 1, 2(1)–(5), and 3 above (complete all-$d$ proofs, zero $w(\chi) > 2^d$ sign-flip dependence in Theorem 2).
- **Numerical / Computer-verified:** Machine-precision verification (`<= 2.56e-11`) in `script.py` / `output.json` on `C7` ($d=1..3$ CLARABEL LPs, $d=4..7$ exact $B_0=0$ waves, and real records $M=108,367,1118,3670,3686$) plus `C5@sqrt(5)` ($d=2,4,5,6,7$).
- **Killed / Refuted:**
  1. Any claim that suppressing `w(chi) > 2^d` excess is required or sufficient on $P_d(\rho)$: the exact tight `C5^6` independent set (`M=125`) carries `gt_excess = 0.288000` (`9.68%` of $B_{\ge 1}$ power) yet achieves `E_edge2 = H(X|Y) = K_3 = 0` and `Phi_6 = 1`.
  2. Any claim that Model I's trivial `1 - (3.30/vartheta)^d` margin (`0.0211, 0.0263, 0.0315, 0.0367` at `d=4..7`) certifies $\Theta(C_7) < 3.30$: real independent sets below $\vartheta^d$ violate $B_0 = 0$ with exact energy $e_{B_0} = 1 - M/\vartheta^d$ (`0.0869..0.1705` on the staged records).
- **Open gap (why `is_candidate: false`):** Theorem 2's exact 3-point entropy & sign-flip-free bounds still vanish identically on any hypothetical $0$-$1$ independent set of size $(\vartheta - \varepsilon)^d$; closing $\Theta(C_7) < \vartheta(C_7)$ requires a positive lower bound on $1 - \Phi_d^{(2)}(x)$ or $H(X \mid Y)$ under **Model II** ($e_{B_0} \le 1 - (\rho/\vartheta)^d$) rather than exact $B_0 = 0$.
