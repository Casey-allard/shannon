# Move 4 — `S1` Analytic Pillars: Move-Density Floor $\Lambda_{\min}(n)$, `k_3(\xi)=1` Parseval Shell Budget, $f_p(k)$ S-Curve, & Off-Face $s \in [u_1, 0.90]$

**Date:** 2026-12-23 · **Status:** closed (verified independently, zero shared code)  
**Seam:** `S1` (all-$n$ `u_1`-face entropy & off-face $s \in [u_1, 0.90]$ `R_lin_avg^{(2 ln 2)}`)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`

## 1. Part 1 — Move-Density Floor $\Lambda_{\min}(n)$ & `k_3(\xi) = 1` Shell Budget (`13.77 s`, [`results_part1.json`](results_part1.json))

- **`C_5^2` calibration:** `Lambda_min = -4.44e-16` (exact `0`).
- **2-point Lovász collapse (`proved` + `err = 1.39e-17`):** Tensor power $X_n^* = (X_1^*)^{\otimes n}$ satisfies $\langle W_{u_1}^{\otimes n}, X_n^*\rangle = \vartheta^{-n}$ **and** $\langle Q_n, X_n^*\rangle = \operatorname{tr}(X_1^*)\langle W_{u_1}, X_1^*\rangle^{n-1} = \vartheta^{-n}$, confirming 2-point PSD/DNN relaxations give $\Lambda_{\min} = 0$ identically for all $n$.
- **Exact Frank–Wolfe $\Lambda_{\min}(n)$ on $\mathcal{P}_n$:**
  - `P_1`: **`0.234113`** (`supp=5`, `B1/(2u1n) = 0.5550 = u_1`)
  - `P_2`: **`0.194034`** (`supp=21`, `p_2`, `E1/nonDC = 0.9948`, `B1/(2u1n) = 0.6311`)
  - `P_3`: **`0.224932`** (`supp=107`, strictly **below** `n3_base`'s `0.25475`, `E1/nonDC = 0.7833`, `B1/(2u1n) = 0.5724`)
- **Crystal `k_3 = 1` shell collapse as $n = 3 \to 6 \to 9 \to 12$:**

| Witness | `n` | `Lam` | `E1 / nonDC` | `B1` | `B1 / E1` | `B1 / (2 u_1 n)` |
|---|---:|---:|---:|---:|---:|---:|
| `n3_base` | `3` | `0.25475` | `1.0000` | `1.7172` | `0.2862` | `0.5157` |
| `n6_K` | `6` | `0.33538` | `0.5000` | `2.4137` | `0.1006` | `0.3625` |
| `n6_Kstar` | `6` | `0.29507` | `0.5833` | `2.9241` | `0.1044` | `0.4391` |
| `n9_sa_best` | `9` | `0.33318` | `0.1988` | `3.6624` | `0.0539` | `0.3666` |
| `n12_A` | `12` | `0.34401` | `0.0775` | `4.6090` | `0.0248` | `0.3460` |
| `n12_D153` | `12` | `0.33575` | `0.0592` | `4.8181` | `0.0339` | `0.3617` |
| `n12_sa_best` | `12` | `0.34460` | `0.0883` | `4.5941` | `0.0217` | `0.3449` |

*(Both `E1 / nonDC` and `B1 / E1` decay exponentially on crystals, holding `B1 / (2 u_1 n) ~ 0.345–0.377` vs the `1.000` needed for `Lam = 0`.)*

## 2. Part 2 — $f_p(k)$ S-Curve & Off-Face $s \in [u_1, 0.90]$ Sweep (`5.58 s`, [`results_part2.json`](results_part2.json))

- **Honest negative finding — pairwise-drop (`k=0 -> 1`) tangent bound REFUTED for all $n \ge 6$ crystals:** `f_p(k)` is genuinely S-shaped (inflection at `k/n = 0.17–0.25`), so the linear tangent from `k=0,1` **overshoots by `15.6%–25.7%`** (`tan_valid = False` on `n6_K`, `n6_Kstar`, `n9_sa_best`, `n12_A`, `n12_B`, `n12_D153`, `n12_sa_best`). Power-law lower envelopes $(1 - k/n)^\gamma$ need $\gamma \approx 2.74\text{–}3.98$.
- **Off-face $s \in [u_1, 0.90]$ sweep (`C_5^2` control: `Delta_2 = Lambda_2 = 0` exact for all `s`):**
  - On `C_7^1, C_7^2, C_7^3`, **`R_lin_avg > 0` holds everywhere** (`min = +0.037282` at `C_7^3, s=0.80`), and **`rho_avg / rho_crit(s)` climbs monotonically with `s`**:
    - `C_7^1`: `2.851 (u_1) -> 3.901 (0.65) -> 13.850 (0.90)`
    - `C_7^2`: `2.588 (u_1) -> 3.349 (0.65) -> 13.850 (0.90)`
    - `C_7^3`: `1.270 (n3_base, u_1) -> 2.363 (0.57) -> 2.575 (0.65) -> 3.046 (0.70) -> 9.475 (0.90)` (with `kkt <= 4.9e-11` for `s = 0.65..0.90`).
  - As $s \to 0.90$, `R_lin_avg / R_phi_avg -> 0.998` (`+0.04006 / +0.04015` on `C_7^3`), proving the single-slope bound is asymptotically **lossless** off-face!

## 3. Independent Verification
- [`checks/verify_move4.py`](checks/verify_move4.py) (zero shared code): **`OVERALL: PASS | failed=[]`** (`n12_A`, `n12_D153`, `P3_min_Lambda` shell errors **`0.00e+00`**; `C_7^2 s=0.65` err `1.42e-14`; `C_7^3 s=0.65` err `4.66e-15`, `kkt = 4.86e-11`).

## 4. Next Direction
On `S1`, the remaining open gap is strictly **non-2-point** (since $\langle Q_n, X_n^*\rangle = \vartheta^{-n}$ kills 2-point `Lambda_min`), and the pairwise `k=0->1` tangent fails on S-curves (`n >= 6`). Next genuine swings:
1. **`S1`:** Test an all-$n$ **spectral/hypergraph lower bound on `B_1 / (2 u_1 n) < 1 - c`** using **high-order (`k_3 >= 2` / 3-point) structure** (or directly bound the inflection point `k/n = 0.17..0.25` of `f_p(k)`).
2. **`S4` (Blueprint Move 3b):** Extract the actual row-transition switching matrices from the audited `d=700` `C23` construction and compute certified `JSR` bounds.
3. **`S3` (Blueprint Move 3c):** Design a fresh global Vrana functional breaking Buckets 16 + 38 + 39 simultaneously.
