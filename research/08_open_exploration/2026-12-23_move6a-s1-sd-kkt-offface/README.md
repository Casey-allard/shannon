# Move 6a — `SD-KKT` Exact Tensor-Power Off-Face Shadow-Defect Scaling (`S1`)

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS | failed=[]` (`13/13` checks); clean `KILL / REFRAME` of `SD-KKT` on `[0.65, 0.95]` (`g_3(0.70) = 0.006984 < 0.015`, `g_3/g_2 = 0.371..0.410 <= 0.55`)** |
| Date | 2026-12-23 |
| Seam | **`S1`** (Convocation 2 `#1` Move 6a — exact tensor-power $W_s^{\otimes n} = (I_q + s A_{C_q})^{\otimes n}$) |
| Question | Does the exact tensor-power off-face shadow-defect gap $g_n(s) = \frac{1}{n}\ln\frac{1}{\alpha_n m_n(s)}$ hold steady or decay from $C_7^2$ to $C_7^3$ across $s \in [0.60, 0.95]$, and what is the exhaustive `I_33` shadow-degree spectrum? |
| Closed assumptions tested | Bucket 45 (`u_1`-face degeneracy) + A2's `SD-KKT` conjecture ($g_n(s) \ge c > 0$ on $[0.65, 0.95]$). |
| Verifier | [`checks/verify_move6a.py`](checks/verify_move6a.py) — **`OVERALL: PASS | failed=[]`** (`13/13` zero-shared-code checks, worst error `8.19e-16`, worst KKT `1.11e-16`). |

## Headline Verdict (Pre-Committed A2 Branching Rule Fired Cleanly)

1. **`SD-KKT` on $s \in [0.65, 0.95]$ is cleanly KILLED / REFRAMED:**
   - `g_3(0.70) = 0.006984` (**`< 0.015` promote bar**).
   - `g_3(s) / g_2(s) = 0.4101 (0.65), 0.3706 (0.70), 0.3758 (0.75), 0.3823 (0.80), 0.3884 (0.85), 0.3940 (0.90), 0.3992 (0.95)` (**all `<= 0.55` kill bar**).
   - **Exact mechanism exposed:** For $s \ge 0.70$, the global KKT minimizer is pure **local $O(1)$-cluster surgery** on an optimal IS:
     - On **`C_7^2`** (`supp = 13` for all $s \in [0.70, 0.95]$): 9 isolated vertices + one $K_4$ clique (`{2,3} × {1,2}`), giving the exact closed form **`m_2(s) = 1 / (9 + 4 / (1+s)^2)`** (strictly beating A1's `S14` basin at every `s`!).
     - On **`C_7^3`** (`supp = 36` for all $s \in [0.75, 0.95]$): 31 isolated vertices + one 5-vertex cluster (4 internal edges, `deg_seq = [1,1,2,2,2]`), so $\Lambda_3 \approx 0.019..0.020$ vs $\Lambda_2 \approx 0.051..0.055$.
2. **Exact phase-transition window pinned to $s \in [u_1, 0.65]$:** `Lam_3 / Lam_2 = 1.0143` at `u_1 = 0.5550` and **`1.0052` at `s = 0.60`**, then collapses at `s = 0.65` (`0.6276`) and `s = 0.70` (`0.3978`).
3. **Exhaustive `1,016`-orbit `I_33` shadow audit:** `deg1` min/med/max = `0 / 5.0 / 9` (`1,014 / 1,016` have `deg1 > 0`; **`orb 928`** has **`deg1 = 0`**, `deg2 = 128`!). `deg2` min/med/max = `102 / 116.0 / 128`. At `s = 0.70`, `#(d_s < 1)` min/med/max = `14 / 22.0 / 30` (`1,016 / 1,016 > 0`).
4. **Control `G_27` (`alpha=6, vartheta=9`)** confirms `g_1(s) = 0.000000` identically for ALL `s >= 0.70` (`supp = 6 = I_6`), proving $g_n(s) = 0$ on $[0.70, 1]$ does **not** contradict $\Theta(G) < \vartheta(G)$! Control `C_5^2` (`alpha=5`) gives `g_2(s) = 0.000000` for all $s \ge u_1(C_5) = 0.6180$.

## 1. Exact Scaling Table: $C_7^{\boxtimes 2}$ vs $C_7^{\boxtimes 3}$ (True Tensor Power $W_s^{\otimes n}$)

| `s` | `m_2` | `g_2` | `Lam_2` | `supp_2` | `m_3` | `g_3` | `Lam_3` | `supp_3` | `g_3 / g_2` | `Lam_3 / Lam_2` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.5550` (`u_1`) | `0.0908520` | `0.047969` | `0.25115` | 24 | `0.0273843` | `0.033759` | `0.25475` | 49 | `0.7038` | `1.0143` |
| `0.6000` | `0.0932571` | `0.034905` | `0.14990` | 20 | `0.0285775` | `0.019542` | `0.15069` | 69 | `0.5599` | `1.0052` |
| `0.6500` | `0.0952430` | `0.024369` | `0.11698` | 16 | `0.0294080` | `0.009994` | `0.07342` | 55 | **`0.4101`** | `0.6276` |
| `0.7000` | `0.0963012` | `0.018845` | `0.05488` | 13 | `0.0296747` | **`0.006984`** | `0.02183` | 37 | **`0.3706`** | `0.3978` |
| `0.7500` | `0.0970297` | `0.015077` | `0.05431` | 13 | `0.0297923` | `0.005666` | `0.01888` | 36 | **`0.3758`** | `0.3476` |
| `0.8000` | `0.0977081` | `0.011593` | `0.05361` | 13 | `0.0299028` | `0.004432` | `0.01933` | 36 | **`0.3823`** | `0.3606` |
| `0.8500` | `0.0983406` | `0.008366` | `0.05281` | 13 | `0.0300091` | `0.003249` | `0.01968` | 36 | **`0.3884`** | `0.3727` |
| `0.9000` | `0.0989312` | `0.005373` | `0.05192` | 13 | `0.0301112` | `0.002117` | `0.01994` | 36 | **`0.3940`** | `0.3839` |
| `0.9500` | `0.0994833` | `0.002590` | `0.05098` | 13 | `0.0302092` | `0.001034` | `0.02011` | 36 | **`0.3992`** | `0.3944` |

*(Every point satisfied `kkt_residual <= 4.16e-17` and second-order optimality `so_ok = True`; Danskin trapezoid max `|g_n - trapz|`: `C_7^2 = 0.002287`, `C_7^3 = 0.001109`. Full `R_lin_avg`, `eta_kkt`, `dnn_gap`, `C_5^2`, `G_27` in [`move6a_results.json`](move6a_results.json).)*

## 2. Discrepancy Audit vs. Chair A1's `S14` Tensor Basin (`C_7^2`)

| `s` | A1 `S14` tensor `m` | Move 6a tensor `m` (`supp=13`) | Move 6a flat `I+sA` `m` (`supp=12`) | `S14` flat `m` |
|---:|---:|---:|---:|---:|
| `0.70` | `0.096525` | **`0.096301`** | `0.096591` | `0.097111` |
| `0.80` | `0.098425` | **`0.097708`** | `0.097826` | `0.098639` |
| `0.90` | `0.099602` | **`0.098931`** | `0.098958` | `0.099634` |

*(Note: A1's memo cited `0.096525 / 0.098425` from the tensor `S14 = I_10 + 4` deg-1 shadow basin; Move 6a's `supp=13` `9 + K_4` solution strictly beats `S14` at every `s`.)*

## 3. Next Move (From Convocation 2 Blueprint)

- Do **not** promote `SD-KKT` on `[0.65, 0.95]` to `wick` `C_7^4`.
- Proceed straight to **Move 6b (`S4`, valid-matrix-only `G_{C5}` `L=3, 4` + `C_5 ⊠ C_5bar ⊠ Q_H` `L=2`)** or **Move 6c (`S6 × S1`, repaired dual Marton Track W on `P_6`/`P_5`)**.
