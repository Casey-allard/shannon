# `r2_p3_w19` — $d=4$ Terwilliger 3-Point SDP & Optimal-Face Gate v8 Package

**Pod:** `pod3_globald` | **Candidate ID:** `R2-P3-W19-TERWILLIGER3-RLT2` | **Status:** `numerical`  
**Gate v8 verdict:** `passed: false` (25/28 checks pass; only `species1.beats_local_decay.d5,d6,d7` fail honestly at `0.0 < (3/7)^d`).  
**Finite-$d$ vs all-$d$:** **Finite-$d$ bounds only — NOT an all-$d$ $\Theta(C_7)$ theorem.**

---

## 1. Summary Table (Python 3.15, CVXPY 1.9.4, CLARABEL 0.11.1)

### Exact $H_0$-reduced 3-point Terwilliger SDP $\vartheta_3(C_n^{\boxtimes d})$ (plain & `+3c` 3-point $2^d$-clique cuts)

| Graph | Mode | `n_vars` | Status | Primal | Dual | Per-dim | Ratio $/ \vartheta^d$ | $1 - r$ | $(1-r)/(3/7)^d$ | `min_deig` | `max_eq_res` | `gap` |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_7^1$ | plain | 4 | `optimal` | `3.00000001` | — | `3.000000` | `0.904250` | `0.095750` | `0.2234` | — | — | — |
| $C_7^2$ | plain | 43 | `optimal` | `10.25928283` | `10.25928283` | `3.203012` | `0.932076` | `0.067924` | `0.3698` | `+1.59e-11` | `2.92e-09` | `4.71e-11` |
| $C_7^3$ | plain | 423 | `optimal_inaccurate` | `35.12730621` | `35.12730621` | `3.275027` | `0.961936` | `0.038064` | `0.4835` | `+1.09e-12` | `1.27e-09` | `4.30e-12` |
| **$C_7^4$** | **plain** | **3,161** | **`AlmostSolved` (offline, 901s)** | **`119.53809503`** | — | **`3.306561`** | **`0.986677`** | **`0.013323`** | **`0.3949`** | — | `pres=2.32e-7, dres=4.58e-10` | **`2.61e-11`** |
| $C_7^2$ | `+3c` | 43 | `optimal` | `10.02358362` | `10.02358362` | `3.166004` | `0.910662` | `0.089338` | `0.4864` | `+3.78e-11` | `1.01e-08` | `1.61e-10` |
| **$C_7^3$** | **`+3c`** | **423** | **`optimal` (in Gate v8, 18.9s)** | **`34.72910580`** | **`34.72910580`** | **`3.262605`** | **`0.951032`** | **`0.048968`** | **`0.6221`** | **`+1.32e-12`** | **`5.01e-09`** | **`9.47e-12`** |
| $C_5^2$ | plain / `+3c` | 9 | `optimal` | `5.00000000` | `5.00000000` | `2.236068` | `1.000000` | `0.000000` | — | `+7.08e-11` | `2.31e-09` | `6.95e-11` |
| $C_5^3$ | plain | 48 | `optimal` | `10.91444738` | `10.91444738` | `2.218199` | `0.976218` | `0.023782` | — | `+2.36e-11` | `1.65e-09` | `4.55e-12` |
| $C_5^3$ | `+3c` | 48 | `optimal` | `10.76655362` | `10.76655362` | `2.208135` | `0.962991` | `0.037009` | — | `+1.92e-11` | `2.52e-09` | `1.16e-11` |
| $C_5^4$ | plain / `+3c` | 214 | `optimal_inaccurate` | `25.00000074` | `25.00000075` | `2.236068` | `1.000000` | `0.000000` | — | `+3.30e-10` | `4.50e-06` | `1.27e-08` |

*(Bucket 27 lower bound at $d=4$: $(1 - (3/7)^4)\vartheta(C_7)^4 = 117.065010 < 119.538095 < 121.152193 = \vartheta(C_7)^4$.)*

**Exact scientific note on $C_7^4$:** This sharpens `MASTER_OBSTRUCTION_MAP_2026-12-20.md` Bucket 27's printed `1.0000` ratio at $d=4$ to `0.986677` (`119.538095`, `per_dim = 3.306561`), **and** simultaneously confirms Bucket 27's asymptotic kill: `(1 - ratio) / (3/7)^d` turns **down** from `0.4835` ($d=3$) to `0.3949` ($d=4$).

---

## 2. $C_5 @ \sqrt{5}$ Null-Separation & Gate v8 Results

- **Optimal-face 2-point RLT-2 + Shor + $B_0=0$ (no `edge=0`, no $x_v^2=x_v$, no irrational-size assumption):**
  - `C7@vartheta`: `1 - Phi_d = 0.0` at $d=4,5,6,7$ (`Phi_d = 1.0`).
  - `C5@sqrt(5)`: `1 - Phi_d = 0.0` at $d=4,5,6,7$ (passes `species1.c5_null_separation <= 1e-9`).
- **3-point Terwilliger $\vartheta_3$ on $C_5 @ \sqrt{5}$:**
  - Exact null (`0.0`) at **even** $d=2, 4$ (`5.000000`, `25.000000`).
  - **Strictly positive** at **odd** $d=1, 3$ (`C5^3`: `10.914447` plain, `10.766554` `+3c` vs $5^{3/2} = 11.180340$).
- **Trap caught and excluded:** Setting both $B_0=0$ and `edge=0` on $P_d(3.30)$ gives $\Phi_d = (3.30/\vartheta(C_7))^d$ identically (algebraic consequence of $\langle I + e_{\mathrm{Lov}}A, X\rangle = c^2$ vs $\operatorname{Tr}(X) = N X_{0,0}/\vartheta^d$). That is **invalid** for general $3.30^d$ independent sets because $B_0=0$ is only forced at $\rho = \vartheta(C_7)$.

---

## 3. Classification of Claims

- **Proved (prior repo, Buckets 25 & 27):** Fixed-level $\vartheta_k(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1 - O(k(3/7)^d) \to 1$; degree-2 RLT-2+Shor saturates at $\Phi_d = 1$ for $d \ge 4$.
- **Exact algebraic identity:** Under `B_0=0` + `edge=0` on $P_d(\rho)$, $\Phi_d(\rho) = (\rho/\vartheta(C_7))^d$ identically (excluded as invalid at $\rho = 3.30$).
- **Numerical (CLARABEL dual-certified in Gate v8):** $\vartheta_3^{+3c}(C_7^3) = 34.72910580$ (`optimal`, `min_dual_eig = +1.32e-12`, `max_eq_residual = 5.01e-09`, `duality_gap = 9.47e-12`, `18.94s`).
- **Numerical (`AlmostSolved`, offline 901s):** Plain $\vartheta_3(C_7^4) = 119.53809503$ (`gap = 2.61e-11`, `pres = 2.32e-7`, `dres = 4.58e-10`). **Not** claimed as a formal proof of $\alpha(C_7^{\boxtimes 4}) \le 119$ because CLARABEL terminated `AlmostSolved` without a saved dual-matrix certificate.
- **Killed / excluded as $\Theta(C_7)$ upper bounds:** Fixed-level $\vartheta_3$ (Bucket 27), `+3c` (still fixed-level $k=3$), and 2-point RLT-2+Shor `1 - Phi_d` (Bucket 25).

## 4. Files

- `manifest.json` — Gate v8 Species 1 manifest (`R2-P3-W19-TERWILLIGER3-RLT2`, `closest_buckets: [20,25,26,27]`)
- `evaluate.py` — live Gate v8 evaluator (`22.3s`, no hardcoded tables, exact dual receipt on `C7^3 + 3c`)
- `gate_result.json` — fresh Gate v8 output (`25/28` checks pass, `passed: false`)
- `script.py` — full benchmark (`C5^1..4`, `C7^1..3` plain & `+3c`, `RLT-2+Shor d=1..7`, offline `C7^4` record; `--include-c7-d4` recomputes `C7^4`)
- `output.json` — JSON output from `script.py`
- `submission.json` — tournament submission record
