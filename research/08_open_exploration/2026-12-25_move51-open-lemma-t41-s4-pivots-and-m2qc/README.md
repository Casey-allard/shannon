# Move 51 — `Open Lemma T4-1` Proof Sprint (`51-C`), `S4-PIVOT-1/2` (`51-A/B`), and `[EXT-CONIC]` `m_2^{qc}(s)` (`51-D`)

| Field | Value |
| :--- | :--- |
| **Status** | **closed — `OVERALL: PASS | passed=39 failed=[]`** (`33,073` AST nodes, `0` zero-matmul violations, `WICK_CLEAN`) |
| **Date** | 2026-12-25 |
| **Seams** | **`S1`** (`Open Lemma T4-1` proof sprint) · **`S4`** (`S4-PIVOT-1/2` triggered by Move 50's `-106.64σ / -95.73σ` anomaly) · **`S1×S2`** (`[EXT-CONIC]` `m_2^{qc}(s)` diagnostic) |
| **Corridor** | **Unchanged** (both `<` and `=` remain open): `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ |
| **Compute** | `51-C` (`224.2s`) & `51-A/B` (`255.1s`): `wick` 32c CPU, pure zero-matmul C99/OpenMP (`uint64` bitsets/popcount, `uint8 Z/256Z`, 1D stencils), zero conic solvers. `51-D`: local 1t `[EXT-CONIC]` `CLARABEL 0.11.1` (`chordal_decomposition_enable=False`, fixed-$k$ `S29-A1.5` diagnostic only). |
| **Proof note** | [`PROOF_NOTE_T41.md`](PROOF_NOTE_T41.md) |
| **Verifier** | [`checks/verify_move51.py`](checks/verify_move51.py) — **`OVERALL: PASS | passed=39 failed=[]`** |

## Broken Assumptions vs Move 50 & Prior Art

1. **`51-C` (`Open Lemma T4-1`):** Move 50 tested `M-T4-1` primarily in the `p_2^*` fluid regime (`s_0 = 0.580`, `3.29216 > C23`), lacked recursive `p_{n-1,k}^* ⊗ u_1` monotonicity seeding at `s_0 = 1.0`, and did not seed `W6_B3`'s exact rational `S87` witness for `C_7^3@0.60`.
2. **`51-A` (`S4-PIVOT-1`):** Moves 5, 6B, 40B, and 49A all fixed a single linear 3D subgroup $H$. `51-A` rotates across **all `8` `Q_26` lines** $H_0,\dots,H_7 \subset \mathbb{Z}_7^3$.
3. **`51-B` (`S4-PIVOT-2`):** Triggered by Move 50's `z = -106.64 / -95.73` `loc_sadd_cond` anomaly; replaces linear cosets $H_0$ with **nonlinear chiral `p = 1` foliations** of $\mathbb{Z}_7^3$ minimizing `|E(Q_F)|` or `S_add` edges, and runs matched unbiased vs `S_add`-penalized free ILS on `C_7^{4,5,6}`.
4. **`51-D` (`T2-C12-1`, `[EXT-CONIC]`):** Tests the `P_0`-localizing binary `Tracial-NPA_2` relaxation `m_2^{qc}(s)` (`P_x^2 = P_x, \sum P_x = \lambda I, L \succeq 0, M^{(1)}-L \succeq 0, L, M^{(1)}-L \ge 0`) across `C_5^2, C_7^2, Cbar_7^2, Q_H, G_27`.

---

## Headline Results

### 1. Part `51-C` — `Open Lemma T4-1` Proof Sprint ([`m51c_open_lemma_t41_wick.py`](m51c_open_lemma_t41_wick.py) · [`PROOF_NOTE_T41.md`](PROOF_NOTE_T41.md))

- **`C1` — Exact `W6_B3` `S87` Closure (`6/6` `m49b` rows closed!) + New `C_7^6@0.60` Minimum:**
  - Verified exact integer KKT (`D = 623,985,576`, `M = 2,218,112,000`, `on_max_abs_err = 0`, `off_min_slack = 73,344,760`, `m_* = 2218112/77998197 = 0.028437990688 < m_B = 0.028438620866`).
  - `C_1 = +0.395918`, **`C_1^{opt} = +0.462439`** (`c^* = 1.5565`), **`Phi_3 = +2.033425`** (`cg_res = 2.48e-13`, confirming exact Cauchy–Schwarz `Phi_3 >= C_1^{opt} >= C_1`).
  - **`S87 ⊗ S87`** lowered `C_7^6@0.60` strictly below Move 50 (`0.0008110457`) to **`0.0008087193`** (`supp = 7,569`, `kkt = 3.53e-14`); `p_2^* ⊗ S87` on `C_7^5@0.60` gave `0.0026520437` (above Move 50's `0.0026467`).
- **`C2` — Product-Monotonic `M-T4-1` Staircase (`0` monotonicity violations, `ineq_ok = True` `30/30`):**
  - **Multi-coordinate `(s_0, u_1^{n-1})` entanglement (new!):** At `k = 1`, `Psi_norm = Psi_n(s_0, u_1^{n-1}) / vt_7^n` strictly climbs past `p_{2,1}^* ⊗ u_1^{n-2}` and **saturates at an `O(1)` gap below `1`**:
    - `s_0 = 0.580`: `0.98976 -> 0.99292 -> 0.99292 -> 0.99370 -> 0.99377 (n=5..7)` (`m/m_prod = 0.99596`, `bar_mu = 0.1381`).
    - `s_0 = 0.620`: `0.97495 -> 0.98348 -> 0.98600 (n=3..7)` (`m/m_prod = 0.98880`).
    - `s_0 = 1.000`: `0.90425 -> 0.93738 -> 0.95473 (n=3..7)` (`m/m_prod = 0.94713`, `bar_mu = 0.0253`).
  - **Sharp fluid-to-code crossover at `s_0 ~ 0.620`:** At `0.580` (`Psi_2^{1/2} = 3.29216`), `p_2^*` dominates (`B_half = 0.1009–0.1602`); at `0.620` (`3.25952`), **`I_367`'s halo (`3.27248`, `mu = 0.0303`) overtakes `p_2^*`**, even `k = 2` entangles (`r = 0.99958`), and `B_half` drops to `0.0412 / 0.0426` (`0.0203..0.0240` at `0.650`, `0.0119..0.0158` at `0.700`, `0.0007..0.0009` at `1.000`).
- **`C3` — Exact Galois Impossibility Theorem & Outside-Invasion Census:**
  - On $C_7$, $\sigma_2(u_1) = 1/(2\cos(3\pi/7)) = 2.2469796037 > 1$, proving $\sum_{a=1}^n c_a u_1^a = 1$ has **0** nonnegative integer solutions for **all** $n$ and **all** degrees (`Q(u_1)` enum `a <= 8, deg <= 10`: `0` sols vs `C_5`: `167` sols, `min_deg = 2`, $\sigma_2(u_1) = -1.618034 < 0$). Does *not* alone rule out $|I_n| = \vartheta_7^n e^{-\varepsilon_n n}$ where $\delta(x) \ne 0$.
  - **Calibration `PASS`:** `C_5^2 I_5`, `p=1 KF_chiral`, and `p=1 I_3^{ch}(f)` all have `frac_invaded = 0.0000`, `dm_rel = 0.00000` at every `(s_0, k)`.
  - **`C_7^{1..8}`:** `(0.580^{n//2}, u_1^{n-n//2})` gives `frac_invaded = 0.6326–0.7458`, `dm_rel = 0.451–0.509`; `(1, u_1^{n-1})` gives `0.0513–0.3422`, `dm_rel = 0.114–0.439`. (Defect control `C_5^3 / C_5^5` also has `0.4348 / 0.4065`, `dm_rel = 0.3820`.)

### 2. Parts `51-A` & `51-B` — `S4-PIVOT-1/2` ([`m51ab_s4_pivots_wick.py`](m51ab_s4_pivots_wick.py))

- **`51-A` (`NO_BEAT_C23`):** All `8` `Q_26` lines verified (`[[1,2,3],[1,2,4],[1,3,2],[1,3,5],[1,4,2],[1,4,5],[1,5,3],[1,5,4]]`, pairwise coset overlap `= 1`). Rotating `H_i -> H_{(i+1)%8}` yields **`0` compatible 28-IS template pairs (`JSR = 0.0000`)** vs same-line diagonal `32` (`JSR = 1.0000`). Both fixed-`H_0` and rotating-`H_{0,1,2}` `C_7^4` `84`-point seeds stay at `84` under greedy fill. *(Honest erratum: `torus_8_13_benchmarks` labeled `367 × 134,753 = 49,454,351` as `d = 13` instead of `d = 5 + 10 = 15`; its true rate is `49,454,351^(1/15) = 3.257969 < C23`. Zero corridor movement.)*
- **`51-B` (`NO_BEAT_QH_OR_FREE`):** Both `p = 1` nonlinear chiral foliations of $\mathbb{Z}_7^3$ (`49` disjoint `7`-IS fibers, verified `0` intra-fiber edges and `periods = 1`) **strictly hurt** packing capacity despite slashing quotient edges and `S_add` edges:
  - `min_edges`: **`|E(Q_F)| = 490` (`20`-regular!, vs `637`), `sadd_e = 53` (vs `147`), `p = 1`**, `alpha(Q_F) = 3`, `cnt_4 = 0`, `alpha(Q_F^2) = 10` (vs `21`), `alpha(Q_F × C_7^2) = 33` (vs `48`, lift `231`).
  - `min_sadd_edges`: **`|E(Q_F)| = 576`, `sadd_e = 0` (`0` `S_add` edges!), `deg in [21, 33]`, `p = 1`**, `alpha(Q_F) = 3`, `cnt_4 = 0`, `alpha(Q_F^2) = 10`, `alpha(Q_F × C_7^2) = 33` (lift `231`).
  - **Causal `S_add`-penalized free ILS (`C_7^{4,5,6}`):** `105/325/959` vs unbiased `105/326/953` (all below `108/367/1120`; no causal boost!).

### 3. Part `51-D` — `[EXT-CONIC]` Binary-Subset `m_2^{qc}(s)` Diagnostic ([`m51d_m2_qc_s_diagnostic_wick.py`](m51d_m2_qc_s_diagnostic_wick.py))

*Fixed-$k$ `S29-A1.5` diagnostic only (`CLARABEL 0.11.1`, `chordal_decomposition_enable=False`). Because $P_x^2 = P_x, \sum P_x = \lambda I$ enforce binary indicator projections, `1/m_2^{qc}(s)` upper-bounds binary subsets $\max_I |I|^2 / (\mathbf{1}_I^\top W_s \mathbf{1}_I)$ and drops strictly below continuous classical $\Psi_2(s)$ in the fluid window.*

| Graph | Endpoints & Curve `psi_qc = 1 / m_2^{qc}` | Hard-Zero `alpha_ub` / Ref |
| :--- | :--- | :--- |
| **`C_5^2`** | `s=0.6180: 5.000000 · 0.70: 5.000000 · 0.85: 5.000000 · 1.00: 5.000000` | Exact `alpha = vt^2 = 5` |
| **`C_7^2`** | `u_1: 11.006916 (lam*=49) · 0.56: 10.958079 · 0.58: 10.768654 (< cl 10.8383) · 0.60: 10.653363 · 0.65: 10.495134 · 0.75: 10.329537 · 1.00: 10.257818` | **`10.259595`** (`< core_NPA2 10.3028`, vs `S29 10.0630`, `alpha 10`) |
| **`Cbar_7^2`** *(aniso)* | `t=0: 4.451747 · 0.10: 4.399578 · 0.25: 4.327275 · 0.50: 4.212882 · 1.00: 4.003053` | Only `+0.00305` above `alpha = 4`! |
| **`Q_H`** *(49v)* | `t=0: 5.216755 (lam*=49) · 0.25: 4.620139 · 0.50: 4.289752 · 1.00: 4.000000` | Exact `vt(Q_H) = 5.216755`, `alpha = 4` *(note: fixed `q_th` sign post-initial run)* |
| **`G_27`** *(SRG)* | `s=0.20: 9.000000 (lam*=27) · 0.25: 7.834115 · 0.50: 6.708204 · 0.75: 6.708204 · 1.00: 6.708204` | **`6.000046`** (`alpha = 6 < alpha_qc = 7 < vt = 9`) |

## Honest Takeaway & Next Direction

1. **`S4-PIVOT-2` (`S_add`-avoiding nonlinear foliations & `S_add`-penalized free ILS) is cleanly closed as negative** — `S_add` avoidance hurts `Q_F` (`21 -> 10`, `48 -> 33`) and gives zero free-`C_7^d` boost, confirming Move 50's `-106σ/-95σ` `loc_sadd_cond` anomaly is a finite-seed structural artifact rather than a capacity lever.
2. **`51-C` + `51-D` sharpen `Open Lemma T4-1` to its exact core:** fixed `k = 1` saturates at `O(1)` (`0.99377` at `0.580`, `0.95473` at `1.000`), `s_0 = 0.580` is masked by the fractional `p_2^*` fluid, and Theorem 2 kills exact $\delta(x) \equiv 0$ via $\sigma_2(u_1) = 2.2470 > 1$. The **real open target** is coupling **binary integrality** (`P_x^2 = P_x`, which already pushes `C_7^2` below continuous classical `10.8383 -> 10.7687` at `0.580`!) with $\sigma_2(\delta_n)$ growth across a **proportional** fraction $k \ge \theta_0 n$ of active coordinates.
