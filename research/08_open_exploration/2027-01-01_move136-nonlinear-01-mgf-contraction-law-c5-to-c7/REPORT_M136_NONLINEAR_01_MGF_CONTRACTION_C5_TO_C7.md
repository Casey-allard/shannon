# Move 136 Report — Nonlinear $\{0,1\}$ Rigidity: Exact $C_5$ Joint MGF & Weight-2 Contraction Law · Port to $C_7$ (`2n : n` Conservation & `p_mix` Scaling) · Adversarial Switching & Anti-Mixture Coherence Firewall

_Verified 2027-01-01 UTC. All three verifiers passed single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings (`wick` CPU strictly `0%`)._

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`1.52s PASS`, `0` warnings): [`check_track1_c5_nonlinear_mgf_contraction_and_m6.py`](checks/check_track1_c5_nonlinear_mgf_contraction_and_m6.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`0.21s PASS`, `0` warnings): [`check_track2_c7_2n_n_conservation_and_pmix_separation.py`](checks/check_track2_c7_2n_n_conservation_and_pmix_separation.py) · [`track2_results.json`](data/track2_results.json)
  - Track 3 (`0.16s PASS`, `0` warnings): [`check_track3_adversarial_01_switching_bridge.py`](checks/check_track3_adversarial_01_switching_bridge.py) · [`track3_results.json`](data/track3_results.json)

---

## 1. Track 1 (`Theorem 136.1` — Exact Nonlinear $C_5$ Joint MGF, Weight-2 Contraction, & `CLARABEL` SDP)

For any (linear or arbitrarily nonlinear) maximum independent set $S \subseteq C_5^{\boxtimes m}$ ($m = 2k, |S| = 5^k$), with $c_r(x) = 2\cos(2\pi r x/5)$, $\omega_5 = e^{2\pi i/5}$, and $U_{ij} = \mathbb{E}_S[\omega_5^{X_i - 2X_j}]$, $V_{ij} = \mathbb{E}_S[\omega_5^{X_i + 2X_j}]$:
- **(a) Exact Joint MGF & Elementary Symmetric Vanishing (`proved (written)` + verified `<= 1.1e-15`):** $\mathbb{E}_S[\prod_{j=1}^m (1 + t c_1(X_j))] = \mathbb{E}_S[\prod_{j=1}^m (1 + t c_2(X_j))] = 1$ for all $t \in \mathbb{R}$, hence $\mathbb{E}_S[e_r(c_1(X_1),\dots,c_1(X_m))] = 0$ for all $1 \le r \le m$.
- **(b) Exact Zero-Free Tilted Identity (`<= 2.2e-16`):** $\mathbb{E}_S[\mathbf{1}_{Z_0=0}\varphi^{\pm \Phi}] = (2/\sqrt{5})^m$, and $(2/\varphi)^m \le |\{x \in S : Z_0(x+s) = 0\}| \le 2^m$ for all shifts $s$.
- **(c) Weight-2 Contraction & Exact Shift-Min $\operatorname{Var}(Z_0)$ (`<= 1.1e-16`):** The $2m \times 2m$ block matrix $\mathcal{U} = \begin{pmatrix} U & V \\ \bar V & \bar U \end{pmatrix}$ satisfies $U_{ii} = V_{ii} = 0$, $\|\mathcal{U}\|_{\mathrm{op}} \le 1$, $W_2(S) = \|\mathcal{U}\|_F^2 \le 2m$, and $25\operatorname{Var}_S(Z_0) = 4(m + \sum_{i,j}\operatorname{Re}(U_{ij}+V_{ij}))$.

| Code | $m$ | Affine? | $W_2 / 2m$ | $\|\mathcal{U}\|_{\mathrm{op}}$ | Exact `Var(Z_0)` `[min, mean, max]` | `min/m` | Max err (`mgf, tilt, pmarg`) |
| :--- | ---: | :---: | :---: | ---: | :---: | ---: | :---: |
| `C5_2_I1`, `I1_s10` | `2` | `True` | `4.00 / 4` | `1.0000` | `[0.2400, 0.3200, 0.6400]` | `0.1200` | `2.2e-16` |
| `C5_4_lin` | `4` | `True` | `8.00 / 8` | `1.0000` | `[0.4800, 0.6400, 1.2800]` | `0.1200` | `6.7e-16` |
| `C5_4_kf2` (quad) | `4` | `False` | `4.80 / 8` | `1.0000` | `[0.4800, 0.6400, 1.0400]` | `0.1200` | `6.7e-16` |
| `C5_4_kf3` (cubic) | `4` | `False` | `4.00 / 8` | `1.0000` | `[0.5600, 0.6400, 0.9600]` | `0.1400` | `6.7e-16` |
| `C5_4_nonprod` | `4` | `True` | `4.00 / 8` | `1.0000` | `[0.5600, 0.6400, 0.9600]` | `0.1400` | `6.7e-16` |
| `C5_6_prod` | `6` | `True` | `12.00 / 12` | `1.0000` | `[0.7200, 0.9600, 1.9200]` | `0.1200` | `1.1e-15` |
| `C5_6_kf2` (quad) | `6` | `False` | `5.60 / 12` | `1.0000` | `[0.7200, 0.9600, 1.4400]` | `0.1200` | `1.1e-15` |
| `C5_6_kf3` (cubic) | `6` | `False` | `4.16 / 12` | `1.0000` | `[0.8640, 0.9600, 1.3440]` | `0.1440` | `1.1e-15` |
| `C5_6_nonprod` | `6` | `True` | `4.00 / 12` | `1.0000` | `[0.8800, 0.9600, 1.2800]` | `0.1467` | `8.9e-16` |
| `C5_6_switched` | `6` | `False` | `11.62 / 12` | `1.0000` | `[0.7200, 0.9600, 1.9040]` | `0.1200` | `4.4e-16` |

### `CLARABEL` Contraction + Pairwise-Nonnegativity SDP (`m = 2, 4, 6`)
Minimizing $\frac{4}{25}(m + \sum\operatorname{Re}(U+V))$ subject to $\|\mathcal{U}\|_{\mathrm{op}} \le 1$, $U_{ii} = V_{ii} = 0$, and exact pairwise marginal nonnegativity $P_{ij}(a, b) \ge 0$ (`\forall i<j, a,b \in \mathbb{Z}_5`):
- **`m = 2`:** `min Var(Z_0) = 0.240000` (`0.120000/m`, `W_2 = 0.1250`, **exact!**)
- **`m = 4`:** `min Var(Z_0) = 0.160000` (`0.040000/m`, `W_2 = 0.7500`, `max Var(phi)/m = 1.4000`)
- **`m = 6`:** **`min Var(Z_0) = 0.000000`** (`0.000000/m`, `W_2 = 1.2000`, `op = 1.000000`, `max Var(phi)/m = 1.6000`)!
- **Sharp diagnostic:** Degree-2 contraction + pairwise marginal nonnegativity alone **cannot** prove `Conjecture 120.3` at `m >= 6` — proving `Var(Z_0) >= c_0 m` requires the **Galois non-rationality / higher-order $\{0,1\}$ constraints** (e.g., `(b)`'s exact zero-free tilted law `(2/sqrt(5))^m`).

---

## 2. Track 2 (`Theorem 136.2` — Port to $C_7^{\boxtimes n}$: `2n : n` Conservation, Product-Test MGF, & `p_mix` Scaling)

Verified exact `49 Var(Z_0) == Var(C_1 + C_2 + C_3)` (`<= 7.1e-15`), exact Move 114 split `g_n = V_wake + Delta_dec` (`I_3: 0.10065 = 0.03397 + 0.06668, H_2 = 0.04029`), and exact Product-Test MGF $\sum_{x\in I}\prod_j (L_{u_1} q)_{x_j} = (\sum q)^d + \sum_w q^{\otimes d}(w)(m_{u_1}(w)-1)$ (`<= 5.6e-17` on zero-free $v_0 = 0$ test!).

| Code | $d$ | $M$ | $g_n$ | $\Delta_{\mathrm{dec}}$ | $H_2^{\mathrm{fiber}}$ | `G12_dev` | $\|B_{12,3}\|_{\mathrm{op}}$ | `Var(Z_0)/d` | Zero-free `[min, max]` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| `C7_I3` | `1` | `3` | `0.10065` | `0.06668` | `0.04029` | `0.5651` | `0.7355` | `0.2222` | `[2, 3]` |
| `C7_I10` | `2` | `10` | `0.04797` | `0.03768` | `0.02868` | `0.2689` | `0.8013` | `0.2200` | `[6, 9]` |
| `C7_I33` | `3` | `33` | `0.03376` | `0.02835` | `0.02342` | `0.1600` | `0.6763` | `0.0973` | `[16, 25]` |
| `C7_I108` | `4` | `108` | `0.02873` | `0.02559` | `0.02269` | `0.0737` | `0.3200` | `0.1209` | `[53, 64]` |
| `C7_I367` | `5` | `367` | `0.01819` | `0.01697` | `0.01591` | **`0.0273`** | **`0.0995`** | `0.1195` | `[160, 178]` |
| `C7_d6_M1120` | `6` | `1,120` | `0.02908` | `0.02683` | `0.02475` | `0.0531` | `0.3146` | `0.1232` | `[389, 508]` |
| `C7_d7_3670` | `7` | `3,670` | `0.02670` | `0.02289` | `0.01956` | `0.1456` | `0.8013` | `0.1482` | `[972, 1593]` |
| `C7_d7_3564` | `7` | `3,564` | `0.03088` | `0.02678` | `0.02301` | `0.1186` | `0.6763` | `0.1108` | `[901, 1488]` |

- **Direct `p_mix` comparison (`GAMMA0 = 0.364036`, `ALPHA_MIX = 0.268750` matching Move 117 verbatim):** `n = 2..50` decays smoothly `g_n: 0.087209 -> 0.006260`, `H_2^{fiber}: 0.019037 -> 0.006086` (`~0.313/n -> 0`), while `I_367` sits near-isotropic (`G12_dev = 0.0273`, `B_op = 0.0995`, `Var(Z_0)/d = 0.1195` vs uniform `6/49 = 0.12245`).

---

## 3. Track 3 (`Theorem 136.3` — Adversarial $C_5^{\boxtimes 6}$ Switching & $C_7$ Anti-Mixture Coherence Firewall)

- **3A — Adversarial Nonlinear 2D-Fiber Switching on $C_5^{\boxtimes 6}$ (`125`-ISs):** `39` valid switches across `prod_I1x3` + `4` non-product linear `[6,3]_5` codes: **global `min_s Var_{S+s}(Z_0) = 0.720000` (`0.120000/m`, `breaks_0.72 = False`)**. `nonprod_0` dropped `0.8800 -> 0.8320`, `nonprod_2` dropped `0.8800 -> 0.8480`, and `nonprod_1, nonprod_3` stayed identically flat at `W_2 = 0.00` (`Var(Z_0) == 0.9600` across all `15,625` shifts!).
- **3B — Exact $\{0,1\}$ Anti-Mixture Coherence Firewall (`C_7`):**
  - Disjoint-union coherence identity $p_I - p_{\mathrm{inc}} = \frac{2}{|I|\cdot 7^n}\operatorname{Re}(F_A\overline{F_B})$ verified `<= 3.5e-17` on `I_10, I_33, I_108, I_367`, with large `L^1` coherence (`0.5748 – 0.7062`) and exact autocorrelation integrality (`<= 1.7e-13`).
  - Move 117's `p_mix` fails Boolean autocorrelation integrality $M_{\mathrm{int}} A_{\mathrm{mix}}(2e_1) \in \mathbb{Z}$ across every tested `n = 2..10` (`gap ∈ [0.02265, 0.31530]`).

---

## 4. What Changes Next

- **For `Conjecture 120.3` on $C_5^{\boxtimes 2k}$:** Weight-2 contraction + pairwise marginal nonnegativity hits `0.0` at `m = 6` (`W_2 = 1.2`), while real linear, keyed-flat, and switched codes all obey **`min_s Var(Z_0)/m >= 0.120000`** and **`(2/sqrt(5))^m` zero-free tilted exactness**. The proof target is now crystal clear: couple `Theorem 136.1(b)`'s exact Galois/zero-free tilted law (or $\ge 3$-wise constraints) directly to `Var(Z_0)`.
- **For $\Theta(C_7) < \vartheta(C_7)$ (`S1`):** Real codes (`I_367`) already flatten `G_{12}` (`0.0273`) and `B_{12,3}` (`0.0995`), so pure weight-2 Gram bounds cannot separate real codes from `p_mix` — the exact gap-forcing obstruction lies in **`{0,1}` coherence / integrality** (Track 3B) plus **`C_7`'s zero-free `u_1` law** (`M133/M134`).
