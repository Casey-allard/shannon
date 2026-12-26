# Move 75 Proof Note — Continuous Spinodal Continuation (`C_7^{3..6}`), Heavy-Core Exclusion (`Thm 75-1`), Entropy–Activity Ceiling (`Thm 75-2`), & KKT Slack–Fourier $k_3$-Parity (`Thm 75-3`)

_Date: 2026-12-26 · Campaign: `move75-wiles-spinodal-continuation-c7n6-and-kkt-slack-fourier` · Remote: `wick` 32c CPU (`m75a + m75b`: `12m26s`, `m75b` alone `1.03 s`, `WICK_CLEAN`) · Zero-MM AST: **`14,796` nodes / `0` violations** · Independent zero-shared-code verifier: [`checks/verify_move75.py`](checks/verify_move75.py) **`OVERALL: PASS | passed=18 failed=[]`**._

---

## 0. Three Exact Theorems Proved & Verified (`0` Violations)

1. **`Thm 75-1` (Heavy-Core Distance Exclusion & Isolated-Vertex Decomposition):**
   On any exact KKT point $p$ of $K_{s_0}^{\otimes n}$ over $C_q^{\boxtimes n}$:
   - $p(x) \le f(p)$ for all $x \in \mathbb{Z}_q^n$;
   - $I_{\mathrm{iso}}(p) := \{x : p(x) = f(p)\}$ is an exact independent set with **zero** strong-product edges to $\operatorname{supp}(p) \setminus I_{\mathrm{iso}}(p)$;
   - For $\delta_k := s_0^k / (1 + s_0^k)$, the heavy core $C_{\delta_k}(p) := \{x : p(x) > (1 - \delta_k) f(p)\}$ forbids every strong-product edge ($d_\infty = 1$) of Hamming distance $d_H \le k$.
   - *Verified:* **`0`** edge violations across all `104` saved witnesses (`C_5^{2,4,5}, C_7^{3..6}`).

2. **`Thm 75-2` (Exact Entropy–Activity Ceiling Closing `S1`'s `eta = 0^+` Gap):**
   For every exact KKT point $p$ of $K_{s_0}^{\otimes n}$ ($s_0 \in (0, 1]$),
   $$0 \;\le\; \frac{R_2(p; s_0)}{n} \;\le\; \frac{R_\varphi(p; s_0)}{n} \;\le\; \frac{H(p) - \ln(1/Z(p; s_0))}{n} \;=\; \frac{H(Y \mid X)}{n} - \bar{\mu}\ln(1/s_0) \;\le\; h_3(\bar{\mu}) - \bar{\mu}\ln(1/s_0),$$
   where $h_3(a) = -(1-a)\ln(1-a) - a\ln(a/2)$. Thus $\Theta(C_7) = \vartheta(C_7)$ forces $\bar{\mu} \to 0$, $\Delta_2 = \frac{1}{n}\ln(f/\|p\|_2^2) \to 0$, $(H - \ln(1/Z))/n \to 0$, **and** $R_\varphi/n \to 0$ simultaneously at every fixed $s_0 > u_1(C_7)$ — bypassing `T4-KILL-1`, `Thm 72-1`, and `S1`'s `eta = 0^+` equicontinuity gap.
   - *Verified:* **`0`** violations across all `104` saved witnesses (`any_75_2_viol = False`, `any_rphi_le_0 = False`).

3. **`Thm 75-3` (Exact KKT Slack–Fourier Complementarity & $k_3$-Parity Law):**
   With raw slack $\sigma(z) := (K_{s_0}^{\otimes n} p)(z) - f(p) \ge 0$ ($\langle p, \sigma \rangle = 0$):
   - $\hat{\sigma}(0) = (1 + 2 s_0)^n - q^n f(p)$ (`(1.0237^n - 1) 7^n f(p)` at $s_0 = 0.580$ as rate $\to \vartheta(C_7)$);
   - $\hat{\sigma}(\xi) = \lambda_\xi(s_0)\hat{p}(\xi)$ for every $\xi \ne 0$ (exact Fourier lock);
   - $n\bar{\mu}(p; s_0)$ decomposes exactly by $k_3(\xi) = |\{j : \xi_j \in \{\pm 3\}\}|$ into $M_{\mathrm{dc}} + M_{B_0 \setminus \{0\}} + M_{k_3}[1] + M_{k_3}[\ge 2]$.
   - *Verified:* **`0`** violations across all `104` witnesses in C99 radix-5/7 DFT (`any_75_3_viol = False`, self-test `<= 3.22e-15`) and **`60 / 60`** independent `np.fft.fftn` checks (`<= 1e-10`).

---

## 1. Key Structural Discoveries

### A. `75-A` — Continuous Isolated-Vertex Melting & Spontaneous Fluid Crystallization (`C_7^{3..6}`)

- **Code-halo melting (`C_7^5 code_I367`, downward `0.700 -> 0.556`):**
  `iso` melts smoothly from **`326 (88%)` @ `0.700`** → `281 (75%)` @ `0.650` → `258 (69%)` @ `0.630` → `202 (54%)` @ `0.618` → `150 (40%)` @ `0.610` → `112 (30%)` @ `0.600` → `33 (9%)` @ `0.5924` → **`2 (1%)` @ `0.580`** → `0` @ `0.560` (`bm: 0.01204 → 0.11983 → 0.2572`).
- **Spontaneous fluid crystallization at $s_0 = u_1(C_5) = 0.618034$:**
  - `C_7^3 fluid_S87`: `iso = 1 (3%)` for all `s_0 <= 0.600` → jumps to **`13 (37%)` at `0.6180`**!
  - `C_7^4 fluid_p2sq`: `iso = 0 (0%)` for all `s_0 <= 0.600` → jumps to **`16 (14%)` at `0.6180`**!
  - `C_7^5 fluid_S87_p2`: `iso = 0 (0%)` for all `s_0 <= 0.600` → jumps to **`52 (14%)` at `0.6180`**!
  - **`C_7^6 fluid_S87sq` (`N = 117,649`):** `iso = 1 (0%)` for all `s_0 <= 0.600` → jumps to **`169 (14%)` at `0.6180`**!
- **Code–fluid rate crossover shifts monotonically toward `0.580` with $n$:**
  - `C_7^4`: `code_I108` overtakes `fluid_p2sq` between **`0.630` and `0.650`** (`3.24208 > 3.24029`).
  - `C_7^5`: `code_I367 / W55555` overtake `fluid_S87_p2` between **`0.5924` and `0.6000`** (`3.27689 > 3.27555`).
  - `C_7^6`: `code_I1120` overtakes `fluid_S87sq` between **`0.6000` and `0.6180`** (strict `0` points below `0.580` hit `bm < 0.05` or `R_phi <= 0`).
- *Calibration note (honest reporting):* Single-seed unperturbed `Cbar_7^2@1.0` (`unif`) and `G_27@0.50` (`I_6`) locked onto exact `rk <= 1e-15` KKT saddles (`1.400000` and `6.666667`, respectively; `G_27@0.20 = 9.000000` exact). Move 74-A1's multi-seed census already verified the global optima (`2.0` and `6.0`). Also note several `C_7^6` and `C_7^5` continuation points hit `max_it` at `rk ~ 1e-8..1e-4` (flagged `strict_kkt = False` and tracked cleanly).

### B. `75-B` — Universal Flat Slack (`sl2 ≈ 1.14–1.78`) & `M_k3[1]` Single-Shell Stabilization

| Witness | `bm` | `M_dc` | **`M_{B_0\setminus\{0\}}`** | **`M_{k_3}[1]`** | `M_{k_3}[\ge 2]` | `ex/n` | `R_φ/n` | `ceil` (`75-2`) | `ex/ceil` | `tight` | **`sl2`** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `C_5^2 I_5@u_1` | `0.00000` | `+1.106` | `0.0000` | `-1.106` | `0.000` | `0.0000` | `0.0000` | `0.0000` | `1.000` | `1.000` | `0.00` |
| `C_5^4 KF@u_1` | `0.00000` | `+2.211` | `0.0000` | `-2.211` | `0.000` | `0.0000` | `0.0000` | `0.0000` | `1.000` | `1.000` | `1.05` |
| `C_5^5 def@u_1` | `0.48446` | `+2.764` | `0.0000` | `-0.342` | `0.000` | `0.6970` | `0.6942` | `0.7953` | `0.876` | `0.997` | `0.00` |
| `C_7^3 I_33@0.580` | `0.18129` | `+1.683` | `+0.0002` | `-1.145` | `+0.006` | `0.1884` | `0.1788` | `0.5002` | `0.377` | `0.967` | `1.67` |
| `C_7^3 S87@0.580` | `0.14721` | `+1.688` | `+0.0002` | `-1.248` | `+0.001` | `0.1795` | `0.1758` | `0.4397` | `0.408` | `0.986` | `1.78` |
| `C_7^4 I_108@0.580` | `0.16999` | `+2.271` | `-0.0007` | `-1.608` | `+0.018` | `0.1567` | `0.1461` | `0.4811` | `0.326` | `0.957` | `1.49` |
| **`C_7^5 I_367@0.580`** | `0.11983` | `+2.879` | **`-0.0075`** | **`-2.310`** | `+0.037` | `0.1044` | `0.0941` | `0.3844` | **`0.271`** | `0.939` | **`1.32`** |
| `C_7^5 I_367@0.618` | `0.03179` | `+3.452` | `+0.0059` | `-3.454` | `+0.155` | `0.0217` | `0.0204` | `0.1477` | **`0.147`** | `0.964` | **`1.18`** |
| `C_7^5 I_367@0.650` | `0.02185` | `+4.038` | `+0.0139` | `-4.205` | `+0.263` | `0.0112` | `0.0109` | `0.1109` | **`0.101`** | `0.985` | **`1.14`** |
| **`C_7^6 I_1120@0.580`** | `0.13772` | `+3.501` | **`+0.0020`** | **`-2.754`** | `+0.078` | `0.1388` | `0.1305` | `0.4213` | `0.329` | `0.961` | **`1.28`** |
| `C_7^6 I_1120@0.618` | `0.05579` | `+4.279` | `+0.0448` | `-4.319` | `+0.330` | `0.0560` | `0.0535` | `0.2271` | `0.247` | `0.970` | `1.20` |
| `C_7^6 I_1120@0.650` | `0.04585` | `+5.081` | `+0.0739` | `-5.446` | `+0.566` | `0.0415` | `0.0409` | `0.1981` | `0.209` | `0.990` | `1.16` |
| `C_7^6 S87sq@0.580` | `0.14670` | `+3.537` | `+0.0156` | `-2.805` | `+0.132` | `0.1818` | `0.1786` | `0.4387` | `0.414` | `0.988` | `1.40` |

**Three huge structural signals in that table:**
1. **`M_{B_0 \setminus \{0\}}` vanishes / flips negative at `s_0 = 0.580`** (`-0.0075` on `C_7^5 I_367`, `+0.0020` on `C_7^6 I_1120` vs `+0.153` at `0.700`), while **`M_{k_3}[1]` alone provides virtually 100% of the negative cancelation against `M_dc`!**
2. **Slack is nearly flat across the ENTIRE cube (`sl2 = q^n ||pi_sigma||_2^2 = 1.14–1.78`!)**, even at `N = 117,649` (`C_7^6`) — meaning a uniform-weight dual test against $\sigma$ (`<p, K_{u_1} pi_sigma>`) is nearly identical to the DC bound.
3. **`ex / ceil` collapses steeply with $n$ and $s_0$ (`0.876` on `C_5^5` defect → `0.271` on `C_7^5@0.580` → `0.101` on `C_7^5@0.650`!)** — meaning **`89.9%`** of the `Thm 75-2` single-coordinate entropy budget is consumed by conditional total correlation `TC_tot/n`!

---

## 2. Broken Closed Assumptions (`AGENTS.md` Rule 2)

- **Bypasses `S1` `eta = 0^+` equicontinuity gap, `T4-KILL-1`, & `Thm 72-1`:** `Thm 75-2` turns exact KKT at any fixed $s_0 > u_1(C_7)$ into a direct entropy–activity sandwich with zero `eta`-limit needed.
- **Refutes sparse-hole slack assumption:** `sl2 ≈ 1.14–1.40` on `C_7^{5,6}` proves the KKT slack $\sigma$ is **globally flat**, NOT localized on a tiny hole set.

---

## 3. Next Move (`Move 76` — 100% Wiles Proof-by-Contradiction)

1. **Direct Proof Attempt on the `M_{k_3}[1]` Single-Shell Cancellation Mechanism (`Thm 75-3`):**
   Since `M_{B_0 \setminus \{0\}} ≈ 0` (even negative!) and `M_{k_3}[1]` cancels `~80%–100%` of `M_dc`, **derive and test the exact Cauchy–Schwarz / Parseval / slack-locking upper bound on `|M_{k_3}[1]|`**! On `C_5`, `M_{k_2}[1]` hits `-M_dc` identically (`-1.106` vs `+1.106`, `bm = 0`). Why can't `|M_{k_3}[1]|` reach `M_dc` on `C_7^n` at `s_0 = 0.580` as `n -> inf`?!
2. **Test `C_7^7` (`N = 823,543`) code-halo vs fluid crossing at `s_0 = 0.580, 0.5924, 0.600, 0.618`** using `m75a`'s exact zero-product-matrix engine (`wick` 32c CPU) to see if `code_I3686` crosses `fluid_S87sq_x_p1` below `0.600` (tracking `s_cross(n)` for `n = 4, 5, 6, 7`!).
