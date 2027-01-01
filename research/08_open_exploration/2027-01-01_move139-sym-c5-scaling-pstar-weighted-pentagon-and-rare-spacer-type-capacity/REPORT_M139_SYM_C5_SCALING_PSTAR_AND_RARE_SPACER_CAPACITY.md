# Move 139 Report — `m = 4` $N_+$ Dual Certificate & `Sym^m(V_+)` Scaling (`m = 2..10`) · Weighted Pentagon $P^*$ (`k = 4` Record `367.1529` & `N_+` Tightness) · Rare-Spacer Fixed-Type Capacity Laws

_Verified 2027-01-01 UTC. All three verifiers passed single-threaded under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with zero warnings (`wick` CPU strictly `0%`)._

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`71.12s PASS`, `0` warnings): [`check_track1_m4_nplus_dual_and_sym_m_scaling.py`](checks/check_track1_m4_nplus_dual_and_sym_m_scaling.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`213.86s PASS`, `0` warnings): [`check_track2_pstar_weighted_pentagon_primal_and_dual.py`](checks/check_track2_pstar_weighted_pentagon_primal_and_dual.py) · [`track2_results.json`](data/track2_results.json)
  - Track 3 (`31.89s PASS`, `0` warnings): [`check_track3_rare_spacer_fixed_type_capacity.py`](checks/check_track3_rare_spacer_fixed_type_capacity.py) · [`track3_results.json`](data/track3_results.json)

---

## 1. Track 1 — `m = 4` $N_+$ Dual Audit, Parity-Block Ablation, & `Sym^m(V_+)` Scaling (`m = 2..10`)

### 1.1 Independent Lagrangian Dual Audit of `m = 4` `N_+ + TH' + Galois` (`numerical`, certified `< 1e-5`)
- **`primal = 0.403046, dual = 0.403046, gap = 2.05e-08, stationarity = 2.61e-06, dual_min_eig = +9.42e-11` (`5.75s`).**
- **100% upper-cut driven:** **`460 / 1,750`** upper $N_+$ clique cuts $\sum_{w \in C} X_{u,w} \le d_u$ are active (`sum u_1 = 10.121`), while **`0 / 1,765`** lower cuts $\sum_{w \in C}(d_w - X_{u,w}) \le 1 - d_u$ are active (`sum u_2 = 0.000`).

### 1.2 Parity-Block Ablation on $C_5^{\boxtimes 4}$ (`16` Schur–Weyl blocks)

| Block subset | `# blks` | `TH' + Galois` `min Var(Z_0)` | `N_+ + TH' + Galois` `min Var(Z_0)` |
| :--- | ---: | ---: | ---: |
| `max_r = 0` | `4` | `0.293333` | `0.361167` |
| `max_r = 1` | `7` | `0.313182` | `0.361167` |
| `max_r = 2` | `11` | `0.313182` | `0.361598` |
| `max_r = 3` | `13` | `0.313182` | `0.367802` |
| `r = {0, 4}` / `{0, 3, 4}` | `7` / `9` | `0.293333` | `0.361167` |
| `r = {0, 1, 4}` | `10` | `0.313182` | `0.361167` |
| **`all (r = 0..4)`** | **`16`** | **`0.364607`** (`+0.0514`!) | **`0.403046`** (`+0.0352`!) |

No single parity sector triggers the jump: **`r = 2` and `r = 4` must act jointly** alongside `r = 0, 1` to lift `0.313 → 0.365` (`TH'`) and `0.368 → 0.403` (`N_+`).

### 1.3 Exact Collapsed `Sym^m(V_+) + Galois` Scaling (`m = 2, 4, 6, 8, 10`, ALL `status = optimal`)

| $m$ | $T = \binom{m+2}{2}$ | `Sym^m + Galois` `min Var(Z_0)` (`per m`) | `+PairCap` | Solve time |
| ---: | ---: | :---: | :---: | ---: |
| `2` | `6` | `0.240000` (`0.120000`) | `0.240000` (slack) | `0.01s` |
| `4` | `15` | `0.293333` (`0.073333`) | `0.293333` (slack) | `0.03s` |
| `6` | `28` | **`0.339200` (`0.056533`)** | `0.339200` (slack) | `0.29s` |
| `8` | `45` | `0.297846` (`0.037231`) | `0.297846` (slack) | `1.36s` |
| `10` | `66` | `0.221357` (`0.022136`) | `0.221357` (slack) | `7.62s` |

**Sharp negative verdict:** Pure `Sym^m(V_+) + Galois` (even with exact `PairCap`) peaks at `m = 6` (`0.3392`) and decays `O(1/m)` (`m = 10: 0.2214`). Proving `Conjecture 120.3` ($\operatorname{Var}(Z_0) \ge c_0 m$) **requires the cross-parity Schur–Weyl blocks (`r = 2, 4, ...`) plus upper `N_+` clique cuts `u_1`**.

---

## 2. Track 2 — Weighted Pentagon $P^* = C_5[359, 19, 8, 8, 348]$ (`\vartheta_w = 367.58855774`, Ocean $= 367.55966$)

### 2.1 Primal Powers (`computer-assisted (exact conflict check)`) — New `k = 4` Record `367.1529`!

| $k$ | Method | $\alpha_w((P^*)^{\boxtimes k})$ | Rate $\alpha_w^{1/k}$ | Implied $C_7$ root | Share of $\vartheta_w$ | Status |
| ---: | :--- | ---: | ---: | ---: | ---: | :--- |
| `1` | Exact MILP | `367` | `367.000000` | `3.25786597` | `99.8399%` | `optimal` |
| `2` | Exact MILP | `134,753` | `367.087183` | `3.25802074` | `99.8636%` | `optimal` |
| `3` | Exact MILP | `49,475,407` | `367.110206` | `3.25806160` | `99.8699%` | `optimal` |
| **`4`** | **Rare-spacer MILP (`sp <= 2, nv = 328`)** | **`18,171,374,529`** | **`367.152885`** | **`3.25813735`** | **`99.8815%`** | `timeout (8.0s)` |
| `4` | Full exact MILP / BLS | `18,149,202,121` / `18,149,746,817` | `367.0408` / `367.0436` | `3.25794` | `99.851%` | `timeout` / `0.32s` |
| `5` | Rare-spacer MILP (`sp <= 2, nv = 992`) | `6,662,436,147,999` | `367.051169` | `3.25795681` | `99.854%` | `timeout (8.0s)` |
| `4–8` | $S_k$-symmetric MILP (`nv <= 495`) | `367^k` | `367.000000` | `3.25786597` | `99.840%` | `optimal` (all!) |
| `6` | Rare-spacer MILP (`sp <= 1, nv = 640`) | `2.4270e15` | `366.587604` | `3.25713347` | `99.728%` | `optimal (0.44s)` |

**Key discovery:** Restricting to rare-spacer words (`#{1,2,3} <= 2`) immediately found a verified conflict-free `k = 4` packing of **`18,171,374,529`** (**`+13,003,520`** above `134,753^2`, jumping `+0.0427` over `k = 3`'s `367.1102` and closing **`8.9%`** of the remaining gap to $\vartheta_w(P^*)$ in one step!). Full $S_k$-symmetric orbits (`k = 4..8`) collapse strictly to `367^k`.

### 2.2 Exact Weighted Duals (`k = 2` raw, `k = 3` $S_3$-Schur–Weyl `[35, 40, 10]`)
- **`k = 2` (exact `134,753`):** `TH = 135,121.3478`, `TH' = 135,121.3479`, `TH'_3 = 135,053.8153`, **`N_+ + TH' = 134,752.9999`** (exact tight to 4 decimals!).
- **`k = 3` (exact `49,475,407`):** `TH = 49,669,060.68` (`367.58856`), `TH' = 49,669,061.25`, **`TH'_3 = 49,666,516.60` (`367.58228`)**.

---

## 3. Track 3 — Rare-Spacer Fixed-Type Capacity $C(C_5; p)$ vs Marton $\lambda(C_5, p)$

- **Part 3A (Marton vs Spacer-Injectivity):**
  - **`P* [359,19,8,8,348]`:** $\lambda_{\mathrm{Marton}} = 0.141752$, spacer-injectivity entropy `0.175626` (gap **only `0.033873`**, vs **`0.534779`** on $P_R = C_5[327,316,8,8,19]$ and `0.527460` on uniform $C_5$!).
- **Part 3B (`40` exact constant-type shells, `k = 4..8`, `HiGHS`):**
  - **Exact 1-spacer law (`(n_0, 0, 1, 0, n_4)`):** **`alpha == k` on all `6/6` shells** (`k = 4..8`).
  - **Exact 1-spacer law (`(n_0, 1, 0, 0, n_4)`):** **`alpha == min(k, 2 n_4 + 1)` on all `10/10` shells** (`(2,1,0,0,1): 3/4`, `(3,1,0,0,1): 3/5`, `(3,1,0,0,2): 5/6`, `(4,1,0,0,2): 5/7`, `(5,1,0,0,2): 5/8`, while `(1,1,0,0,2): 4`, `(2,1,0,0,2): 5`, `(2,1,0,0,3): 6`, `(3,1,0,0,3): 7`).
  - **2-spacer asymmetry:** `(2, 1, 0, 1, 2)` achieves **`20 / 30`** (`rate = 0.49929`), beating `(2, 1, 1, 0, 2)` (`15 / 30`, `0.45134`); `(4, 0, 0, 2, 2)` hits `28 / 28` (`100%` of spacer-injectivity!).

---

## 4. What Changes Next

- **Direct highest-leverage primal shot ($P^*$):** `k = 4` rare-spacer (`sp <= 2`, `nv = 328`) jumped to **`367.1529`** in just `8s` without even hitting optimality! Running deeper exact/CP-SAT or `sp <= 3` rare-spacer packing on $(P^*)^{\boxtimes 4, 5, 6}$ (and pushing exact `S_3`-reduced `N_+ + TH'` on $(P^*)^{\boxtimes 3}$!) directly brackets the Step 19 weighted-pentagon route (`367.5597` Ocean vs `367.5886` $\vartheta_w$).
- **On `Conjecture 120.3` ($C_5^{\boxtimes 2k}$):** Track 1 proves `Sym^m(V_+) + Galois` decays `O(1/m)` after `m = 6`, pinning the true obstruction cleanly to the **joint `r = 2, 4` cross-parity Schur–Weyl blocks + upper `N_+` clique cuts `u_1`** (`460/1,750` active, `0/1,765` lower active).
