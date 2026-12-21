# `r2_p1g1_w2` — Fourier-Space SOS Coupled to Physical `x >= 0` on `Z_7^d`

**Pod:** `pod1_transplant` / **Subteam:** `g1_global_positivity`  
**Status:** `killed` (`is_candidate: false`, `gate_passed: false`)  
**Environment:** Python 3.15 (`numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`), `CUDA_VISIBLE_DEVICES=""`, `-B -W error`

## Summary

We formulated and tested three non-degree-2 Fourier-space SOS families directly paired with physical-space nonnegativity (`x >= 0`, `B_0 = 0`, and `2^d`-cube packing `y = 1_{0,1}^d * x <= 1`) on `Z_7^d` (`d = 1..7`) with `C_5 @ sqrt(5)` null separation and staged record-code verification (`M = 108, 367, 1118, 3686`), using `CLARABEL` with explicit dual-eig, equality-residual, and duality-gap receipts.

All outputs are reproduced by `script.py` -> `output.json` (runtime `110.28s`, exit code `0`, zero warnings under `-W error`).

---

## 1. Proved (Written Proof)

1. **No-Go Theorem 1 — Degree-4 Even-Trispectrum Rank-1 Delsarte Collapse (`FSOS-4-even`):**  
   For any odd `n >= 5` and any `d >= 1`, let `r^*` be Delsarte's optimal solution on `C_n^{⊠d}` (`r^*(0) = M = vartheta(C_n)^d`, `r^*|_{B_0} = 0`, `r^* >= 0`, `rhat^* >= 0`). Then its rank-1 lift `Q^* = rhat^* (rhat^*)^T` satisfies `Q^* >= 0`, `Q^* ⪰ 0`, `S^* = F^{-1} Q^* F^{-1} = r^* (r^*)^T >= 0`, `S^*|_{B_0} = 0`, and the squared `g`-Parseval inequality `sum_{i,j != 0} m_i m_j w_i w_j Q^*_{i,j} <= B_d^2`. Consequently, **every** even-trispectrum Fourier-SOS relaxation coupled to physical `S >= 0`, `S|_{B_0} = 0`, and `g`-Parseval collapses identically to `Phi_max = 1.000000` for all `d >= 1`.  
   Moreover, on `C_7^{⊠d}`, `min_{a ∈ B^c} r^*(a) = 1.184, 1.605, 1.962, 2.861, 4.535, 5.836, 8.702 > 1` (`d = 1..7`), so even the Boolean additive-energy inequality `r(a)^2 >= r(a)` on `B^c` is already satisfied by `r^*` for all `d >= 1`.

2. **Lovász-Nullspace Self-Convolution Vanishing (`W^{(e_1)}`):**  
   At exact equality `M = vartheta(C_n)^d`, the Lovász dual matrix forces `xhat(chi) = 0` for every `chi != 0` with `c_h(chi) = 0` (`h = (n-1)/2`). Booleanity `xhat * xhat = n^d xhat` at `alpha = e_1` therefore forces
   $$\sum_{\chi' \in \mathbb{Z}_n^{d-1}} \hat{x}(n - h, \chi')\,\hat{x}(n - h, -\chi') = 0.$$
   For odd `n`, `chi' = -chi'` holds iff `chi' = 0`. Thus a `D_{2n}^d`-averaged degree-4 matrix `W^{(e_1)}` can only enforce a positive diagonal lower bound `>= mu(n-h, 0)^2` at the single mode `chi' = 0` (which is already `0` on `I_5^k` and tiny on `C_7` records: `max_{hw=1}|xhat|/M <= 0.2135`).

3. **Constant-`r` Non-Feasibility (Breaks Bucket 35):**  
   The `r(0)=M, r|_{B_0}=0, r|_{B^c}=c` profile violates `rhat >= 0` at `chi = (1, 0, ..., 0)` for all `d = 1..7` on both `C_5` and `C_7` (e.g., `C_7`: `-265.8, -1379, -6980, -34630` for `d = 4..7`), while `FSOS-4-even` still collapses via Delsarte's non-constant `r^*`.

---

## 2. Exact / Computer-Verified Record Codes

All 6 codes verified `0`-conflict (`valid_0_conflict: true`):

| Code | `c_h=0` share | `c_h=1` share | `max\|xhat\|/M` | `max_{c_h=0}\|xhat\|/M` | `S_3(c_h=1)/S_3` | `kurt(f_1)` |
|---|---:|---:|---:|---:|---:|---:|
| `C5^2 (M=5)` | `0.0000` | `1.0000` | `1.0000` | `0.0000` | `1.0000` | `3.25` |
| `C5^4 (M=25)` | `0.0000` | `0.3333` | `1.0000` | `0.0000` | `0.0435` | `3.12` |
| `C7^4 (M=108)` | `0.0725` | `0.6372` | `0.6824` | `0.4281` | `0.2477` | `9.08` |
| `C7^5 (M=367)` | `0.0606` | `0.5327` | `0.6810` | `0.4896` | `0.1524` | `13.38` |
| `C7^6 (M=1118)` | `0.0459` | `0.3721` | `0.6438` | `0.3501` | `0.0580` | `16.73` |
| `C7^7 (M=3686)` | `0.0205` | `0.2419` | `0.6925` | `0.5327` | — | — |

---

## 3. Numerical Results (`CLARABEL`)

### 3a. Bucket 21 Repair (`FSOS-2` + physical `r >= 0, r[B_0] = 0`)
Adding physical nonnegativity and `B_0 = 0` eliminates Bucket 21's exponential water-filling blow-up identically to `1.000000` (Delsarte wall):

| Graph | `d=1` | `d=2` | `d=3` | `d=4` | `d=5` | `d=6` | `d=7` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `C_5` Bucket 21 | `1.0000` | `1.6833` | `4.3265` | `9.1765` | `20.2816` | `44.0290` | `94.0156` |
| `C_5` `+x>=0+B_0=0` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` |
| `C_7` Bucket 21 | `1.0000` | `2.3267` | `8.3857` | `25.6449` | `77.4978` | `244.5702` | `709.4633` |
| `C_7` `+x>=0+B_0=0` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` | `1.000000` |

### 3b. Explicit `FSOS-4-even` SDP (`CLARABEL` Receipts)
Note exact verbatim solver statuses (tight tolerance `1e-9`):

| Case | `m` | Status | `Phi_max` | `min_dual_eig` | `max_eq_residual` | `duality_gap` | Time |
|---|---:|---|---:|---:|---:|---:|---:|
| `C_5 d=1` | 3 | `optimal` | `1.000000` | `1.423e-10` | `3.453e-13` | `3.919e-11` | `0.041s` |
| `C_5 d=2` | 6 | `optimal` | `1.000000` | `1.454e-10` | `3.059e-11` | `2.204e-11` | `0.100s` |
| `C_5 d=3` | 10 | `optimal_inaccurate` | `1.000000` | `1.177e-08` | `4.388e-13` | `1.058e-09` | `0.090s` |
| `C_5 d=4` | 15 | `optimal_inaccurate` | `1.000000` | `2.116e-08` | `7.557e-13` | `3.488e-10` | `1.528s` |
| `C_5 d=5` | 21 | `optimal_inaccurate` | `1.000000` | `1.149e-07` | `7.010e-12` | `6.297e-10` | `7.790s` |
| `C_7 d=1` | 4 | `optimal` | `1.000000` | `2.502e-10` | `1.898e-14` | `1.001e-09` | `0.081s` |
| `C_7 d=2` | 10 | `optimal` | `1.000000` | `1.290e-11` | `2.623e-11` | `3.459e-10` | `0.138s` |
| `C_7 d=3` | 20 | `optimal_inaccurate` | `1.000000` | `4.344e-10` | `1.923e-13` | `1.268e-08` | `4.123s` |
| `C_7 d=4` | 35 | `optimal_inaccurate` | `1.000000` | `2.399e-09` | `1.287e-12` | `2.603e-08` | `85.769s` |

### 3c. Triple-Convolution / Bispectrum + `x >= 0` (`AS-3` and Full-Parity `d=1`)
- **Full-parity `d=1`:** `C_5` feasible (`optimal_inaccurate`) at `M=2`, `infeasible` at `sqrt(5)`; `C_7` feasible (`optimal_inaccurate`) at `M=3`, `infeasible` at `vartheta(C_7)`.
- **Orbit-averaged `AS-3` (`E^d`, Boolean mode, exact diagonal cap, `M_0, M_1 ⪰ 0`, `2^d`-cube localizers):**
  - `C_5 d=1`: `infeasible`; `d=2`: `Phi_max = 0.999999999496` (`min_dual_eig = 1.735e-11`); `d=3`: `Phi_max = 0.999999999975` (`min_dual_eig = 3.560e-12`).
  - `C_7 d=1`: `infeasible`; `d=2`: `Phi_max = 1.000000000001` (`min_dual_eig = 3.189e-11`); `d=3`: `Phi_max = 0.999999999997` (`min_dual_eig = 2.628e-11`).

### 3d. Lovász-Nullspace `(rhat*rhat)(e_1)/M^4` on `X_th^{\otimes d}`
- `C_5` (`d=1,2,4,5,6,7`): `0.381966, 0.673762, 2.096381, 3.697874, 6.522798, 11.505773`.
- `C_7` (`d=1,2,4,5,6,7`): `0.307979, 0.497680, 1.299601, 2.100099, 3.393669, 5.484024`.

---

## 4. What Was Killed

- **`FSOS-4-even` (degree-4 even trispectrum + `S >= 0`, `S[B_0]=0`, `g`-Parseval^2):** **Killed** (exact rank-1 Delsarte collapse to `Phi_max = 1.000000` for all `d >= 1`).
- **`AS-3` (orbit-averaged triple convolution + `M_0, M_1 ⪰ 0` + `2^d`-cube localizers):** **Killed** for all `d >= 2` (collapses to `Phi_max = 1.000000` on both `C_5` and `C_7`). Full-parity fixed-level triple convolution reduces to Bucket 27's Terwilliger `vartheta_3 >= (1-(3/7)^d) vartheta^d`.
- **`W^{(e_1)}` `D_{2n}^d`-averaged Lovász-nullspace self-convolution:** **Killed** as a standalone bound because `chi' != -chi'` for all `chi' != 0` on odd `n`, leaving only the trivial `chi' = 0` diagonal lower bound.
- **No Gate v8 candidate submitted** (`is_candidate: false`, `gate_passed: false`).
