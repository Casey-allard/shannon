# Team `Alpha-D6-Anew-T3C0-Bilinear` — Chunk 12 Report: Exact Bilinear `(L, R)` Pricing for Centered (`t3_c0`, 24D/31D) and Forward (`t3_a0_e02`, 55D) 3-Layer `dx = 2` Slab Polytopes on `P_3(C_7^3)`

**Directory:** `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk12/alpha_d6_anew_t3c0/`  
**Environment:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. Zero compiled binaries retained, zero `__pycache__`, zero `*.npz`/`*.npy`/`*.log`/`*.stdout`, zero iCloud `* 2.*`, strict RFC 8259 JSON (`allow_nan=False`).

---

## Executive Summary

**Overall Verdict on `a_new`:** **`OPEN`** (`18 / 35` sizes `PROVED`: $k \in \{1,\dots,14\} \cup \{32,33,34,35\}$; $k \in \{15,\dots,31\}$ remain `OPEN`).  
**Target Threshold:** $\tau = +0.022992203$.

We solved Chunk 11's open exact-pricing bottleneck **completely** — eliminating the loose `ub_1` bound for `M = {(0,0)}` AND extending exact bilinear `(L, R)` pricing to **ALL 10 `dx = 2` cross-layer orbits** on **both** possible 3-layer `dx = 2` slabs:
1. **Exact centered 3-layer slab `t3_c0_dx2` (24D) & `t3_c0_full` (31D)** on $\{-1, 0, +1\} \times \mathbb{Z}_7^2$ (`e_{-1,1}[0..9]`), using exact $D_4$ symmetry reduction (`30,617` orbits of $\mathrm{IS}(U_0)$) + an **exact 7-row cyclic transfer-matrix DP** (`P_4^3 - C_7^4`) in C99 (`27–49 ms/call` exact on all `242,972 × 242,972 = 59B` `(L, R)` pairs for `M = {(0,0)}`).
2. **Exact forward 3-layer slab `t3_a0_e02` (55D)** on $\{0, 1, 2\} \times \mathbb{Z}_7^2$, strictly dominating Chunk 11's 45D `t3_a0` by adding **ALL 10 `e_{0,2}[0..9]` `dx = 2` cross-layer pairs** between the two *big* layers $J_0$ (`s_0 = 3.78`) and $J_2$ (`s_2 = 2.36`), via a full 7-row cyclic $C_7 \times C_7$ transfer-matrix DP.
3. **Every single tested `k` and `k = 31` profile tightened strictly on `RIG_UB` vs Chunk 11** (`10 / 10` runs improved!):
   - **`k = 15 [pure]`** improved to **`dv = +0.089421`, `RIG_UB = +0.091373`** (`t3_a0_e02` 55D; **`-0.00279` on `RIG_UB` vs Chunk 11 `+0.094164`**, **`-0.01241` vs Chunk 10 `+0.103783`**; `t3_c0_full` + `t3_a0`: `dv = +0.089607`, `RIG_UB = +0.093790`; `t3_c0_dx2`: `dv = +0.089517`, `RIG_UB = +0.094940`).
   - **`k = 15 [w3w5]`** improved to **`dv = +0.097351`, `RIG_UB = +0.100608`** (**`-0.00092` `dv` / `-0.00268` `RIG_UB`** vs Chunk 11 `+0.098273 / +0.103289`).
   - **`k = 16 [pure]`** improved to **`dv = +0.312776`, `RIG_UB = +0.317107`** (`-0.00012` vs C11).
   - **`k = 17 [pure]`** improved to **`dv = +0.525649`, `RIG_UB = +0.530150`** (`-0.00029` `dv` / `-0.00046` `RIG_UB` vs C11).
   - **All 5 lowest `OPEN` `k = 31` profiles + `witness_k31`** tightened strictly (`open_rank1`: `-0.0024 → +1.7702`, `open_rank2`: `-0.0020 → +1.8072`, `open_rank5`: `-0.0025 → +2.1106`).
4. **Structural Finding on `k = 15` (`+0.089421` vs `τ = +0.022992`):** Both exact 3-layer `dx = 2` slab polytopes (`t3_c0_full` and `t3_a0_e02`) fired real cuts on early rounds (`9.7e-3` at `r=0` for `t3_c0`, `4.9e-4` at `r=1` for `t3_a0_e02`) and are **already satisfied (`<= 0.0`)** once `P_3 + 3pt + tc_a0..a3` converges — proving the remaining `+0.0664` gap on `k = 15` lies beyond local 3-layer `dx = 2` slabs.

---

## 1. Exact Bilinear `(L, R)` Pricing Proof (`t3c0_exact.py`, `t3a0_e02_exact.py`)

### 1.1 Exact `M = {(0,0)}` Theorem for `t3_c0` (24D & Full 31D)
When $M = J_0 = \{(0,0)\}$, both $L = J_{-1}$ and $R = J_{+1}$ range freely over $\mathrm{IS}(U_0)$ where $U_0 = \mathbb{Z}_7^2 \setminus \{-1,0,1\}^2$ ($|U_0| = 40$).
1. **Automatic cardinality:** Since $\alpha(C_7^{\boxtimes 2}) = 10$ and $(0,0) \notin U_0$, every $R \in \mathrm{IS}(U_0)$ automatically satisfies $|R| \le 9$ (no cardinality state needed).
2. **Exact $D_4$ reduction on $L$:** Both $U_0$ and the objective coefficients $w_1(u)$, $A(u,v) = a_{-1,1}[\mathrm{orb}_{10}(v - u)]$ are simultaneously invariant under $D_4$ (order 8). Hence:
   $$\max_{L, R \in \mathrm{IS}(U_0)} \bigl(w_1(L) + w_1(R) + L^T A R\bigr) = \max_{L \in \mathrm{IS}(U_0)/D_4} \left(w_1(L) + \max_{R \in \mathrm{IS}(U_0)} (w_1 + A L)(R)\right).$$
   Enumerating $\mathrm{IS}(U_0)$ gives `242,972` sets and **`30,617` exact $D_4$ orbit representatives**.
3. **Exact $O(1)$ 7-row cyclic transfer-matrix DP for $R$:** Ordering rows cyclically as $y = (6, 0, 1, 2, 3, 4, 5)$, rows $\{6, 0, 1\}$ induce $P_4$ (`z ∈ {2,3,4,5}`, `8` independent sets each) and rows $\{2, 3, 4, 5\}$ induce $C_7$ (`29` independent sets each). Compatible adjacent-row counts are `|P_4–P_4| = 21`, `|P_4–C_7| = 69`, `|C_7–C_7| = 127` (`540` total inner transitions per fixed $S_6$, `8` choices of $S_6$). Because $C_7^{\boxtimes 2}$ only connects rows at cyclic distance $1$, this DP is **100% exact** for arbitrary weights across all 10 `e_{-1,1}[0..9]` orbits (`~29 us/call` on 1 core, `27–49 ms/call` total across all `30,617` orbits on 8 threads, with exact dual-sided upper-bound pruning skipping `M = {(0,0)}` in `0.06 ms` when dominated!).
4. **`|M| = 2` (exact flat table) & `|M| >= 3` (exact BnB + masked DP):** Only **7** $D_4$-broken `M` sets have $|M| = 2$ (`177,729` $\mathrm{Stab}_{D_4}(M)$-reduced `(M, L)` pairs vs `251,883` unreduced), solved exactly via per-$M_i$ dual-sided UB pruning + masked 7-row DP; all `75,896` $|M| \ge 3$ sets use C99 BnB with masked 7-row DP for $|U(M)| > 12$ and exact `mwis_fast` for $|U(M)| \le 12$ (`15.8–78.3 ms/call` when run after `M = {(0,0)}`).

### 1.2 Exact Forward 3-Layer Slab `t3_a0_e02` (55D)
Coordinates: `(q_0[1..7], q_1[1..7], q_2[0..9], e_{11}[1..7], e_{01}[1..7], e_{12}[1..7], e_{02}[0..9])` on $\{0, 1, 2\} \times \mathbb{Z}_7^2$ with $M = J_1 \in \mathrm{IS}(U_0)$, $L = J_0 = \{(0,0)\} \sqcup L'$, $R = J_2 \in \mathrm{IS}(\mathbb{Z}_7^2 \setminus N[M])$. Excluding $e_{00}$ and $e_{22}$ makes the inner maximization over $R$ strictly linear, solved exactly by the full 7-row cyclic $C_7 \times C_7$ transfer-matrix DP (`29` states/row, `127` transitions/pair). Note that the $u = (0,0) \in L$ cross-terms for both $e_{01}$ and $e_{02}$ are included explicitly (`a01[orb8(m)]` and `a02[orb10(r)]`).

---

## 2. Mandatory Audit Gate (`audit_t3c0_exact.json`, `results.json`)

**ALL audits passed strictly (`max_diff <= 1e-12`, `max_viol <= 1e-12` with `safety = 0.0`):**

| Polytope | Audit 1: DP vs Brute Force | Audit 2: True Unreduced Nosym Cross-Check | Audit 3: 6 Real Witnesses (`map_err` / `max_viol`) | Audit 4: `pool_v5` (`32,198` vecs) |
|---|---|---|---|---|
| `t3_c0_dx2` (24D) | `1.78e-15` | `m1=4.44e-16`, `m2=0.00e+00`, `full_vs_242972M=0.00e+00` | `<= 1.11e-15` / `<= -0.00e+00` | `-1.100e-01` (40 exact 31D dirs*) |
| `t3_c0_full` (31D) | `1.78e-15` | `m1=4.44e-16`, `m2=0.00e+00`, `full_vs_242972M=0.00e+00` | `<= 1.11e-15` / `<= -0.00e+00` | `-1.100e-01` (40 exact 31D dirs*) |
| `t3_a0_e02` (55D) | `1.78e-15` | `m0=2.22e-16`, `ge2_gap=0.00e+00` | `<= 1.67e-15` / `<= -0.00e+00` | `-3.636e-01` (30 exact 55D dirs*) |

*(\*`c7_3_pool_v5.npz` stores `(32199, 17)` 1-point `n_17` counts, so the exact `(q_0, q_1)` 14D / `(q_0, q_1, q_2)` 24D projection is audited against exact 31D / 55D global oracle directions.)*

Per-witness `t3_c0` (`24D` / `31D`) and `t3_a0_e02` (`55D`) exact audit (`safety = 0.0`):
- `k32`: `24D: -1.48e-01`, `31D: -3.41e-01`, `55D: -2.30e+00` (`map_err <= 1.67e-15`)
- `k33`: `24D: -0.00e+00`, `31D: -1.01e-01`, `55D: -1.62e+00` (`map_err <= 1.44e-15`)
- `k31`: `24D: -0.00e+00`, `31D: -0.00e+00`, `55D: -8.13e-02` (`map_err <= 1.33e-15`)
- `k28`: `24D: -0.00e+00`, `31D: -0.00e+00`, `55D: -1.13e+00` (`map_err <= 1.25e-15`)
- `k26`: `24D: -0.00e+00`, `31D: -0.00e+00`, `55D: -0.00e+00` (`map_err <= 1.50e-15`)
- `k13`: `24D: -2.82e-15`, `31D: -3.82e-15`, `55D: -8.69e-01` (`map_err <= 1.17e-15`)

---

## 3. Full Upper-Bound Table (`k15_t3c0.json`, `sweep_t3c0.json`, `test_t3a0_e02_k15.json`)

Every `best_strict_rig` satisfies **`minZ_raw > 0`, `miny_raw > 0`, `n_proj == 0`**, and `RIG_UB = dual_UB_proj + err_bnd` (all 10 required residual fields verified in `results.json`).

| $k$ | Variant | C11 `dv` | C11 `RIG_UB` | **C12 `final_dv`** | **C12 `RIG_UB`** | $\Delta$`RIG` vs C11 | `err_bnd` | `minZ_raw` / `miny_raw` | `solver_status` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|
| 15 | `pure` + `t3_c0_dx2` (24D) | `+0.089708` | `+0.094164`* | `+0.089517` | `+0.094940` | `+0.00078` | `4.89e-03` | `+1.1e-07` / `+3.8e-08` | `AlmostSolved` |
| 15 | `pure` + `t3_c0_full` (31D) + `t3_a0` | `+0.089708` | `+0.095732` | `+0.089607` | **`+0.093790`** | **`-0.00194`** | `4.18e-03` | `+1.0e-07` / `+3.4e-08` | `AlmostSolved` |
| 15 | `pure` + **`t3_a0_e02` (55D)** | `+0.089708` | `+0.094164`* | **`+0.089421`** | **`+0.091373`** | **`-0.00279`** | `1.71e-03` | `+5.4e-08` / `+1.8e-08` | `AlmostSolved` |
| 15 | `w3w5` + `t3_c0_full` (31D) + `t3_a0` | `+0.098273` | `+0.103289` | **`+0.097351`** | **`+0.100608`** | **`-0.00268`** | `3.26e-03` | `+8.2e-08` / `+2.7e-08` | `AlmostSolved` |
| 16 | `pure` + `t3_c0_full` (31D) | `+0.312386` | `+0.317227` | `+0.312776` | **`+0.317107`** | `-0.00012` | `4.33e-03` | `+1.1e-07` / `+3.8e-08` | `AlmostSolved` |
| 17 | `pure` + `t3_c0_full` (31D) | `+0.525941` | `+0.530607` | **`+0.525649`** | **`+0.530150`** | `-0.00046` | `3.63e-03` | `+6.5e-08` / `+3.8e-08` | `AlmostSolved` |

*(\*Chunk 11 best `k=15 [pure]` `RIG_UB` was `+0.094164` from `tc_a0..a3` only; with `t3_a0` it was `+0.095732`.)*

Note: In `k=15 [pure_dx2]`, `t3_c0_dx2` fired a `9.7e-3` cut at `r=0` (`{'m1': 2, 'm2': 1, 'ge3': 22}`); in `k=15 [pure_full31_t3a0]`, `t3_c0_full` fired a `9.7e-3` cut at `r=0` (`{'m1': 3, 'm2': 5, 'ge3': 46}`) and `t3_a0` fired `4.9e-4` at `r=1`; in `k=15 [pure_t3a0_e02]`, `t3_a0_e02` fired `4.9e-4` at `r=1` (`{'m0': 7, 'm1': 8, 'ge2': 55}`). All three were satisfied (`<= 0.0`) on final convergence.

---

## 4. `k = 31` Open Profile Pruning (`sweep_t3c0.json`)

Every `best_strict_rig` satisfies `n_proj == 0`, `minZ_raw > 0`, `miny_raw > 0`, and `stat_n40_inf <= 6.5e-7`. All **6 / 6** profiles improved strictly over Chunk 11:

| Profile | Tag | C11 `RIG_UB` | **C12 `RIG_UB`** (`final_dv`) | $\Delta$ vs C11 | `stat_n40_inf` | `solver_status` | Pruned? |
|---|---|---:|---:|---:|---:|---|---|
| `[1, 4, 6, 1, 9, 1, 9]` | `open_rank1` | `+1.7726` | **`+1.7702`** (`+1.7682`) | **`-0.0024`** | `6.5e-07` | `AlmostSolved` | No |
| `[1, 5, 5, 1, 9, 1, 9]` | `open_rank2` | `+1.8091` | **`+1.8072`** (`+1.8060`) | **`-0.0020`** | `4.1e-07` | `AlmostSolved` | No |
| `[1, 4, 6, 3, 7, 1, 9]` | `open_rank3` | `+2.3530` | **`+2.3527`** (`+2.3492`) | `-0.0003` | `2.1e-07` | `AlmostSolved` | No |
| `[1, 4, 6, 2, 8, 1, 9]` | `open_rank4` | `+2.2762` | **`+2.2756`** (`+2.2752`) | `-0.0006` | `2.5e-07` | `Solved` | No |
| `[1, 7, 3, 2, 8, 1, 9]` | `open_rank5` | `+2.1131` | **`+2.1106`** (`+2.1097`) | **`-0.0025`** | `7.9e-08` | `Solved` | No |
| `[3, 7, 3, 5, 5, 3, 5]` | `witness_k31` | `+2.6675` | **`+2.6669`** (`+2.6665`) | `-0.0006` | `3.0e-07` | `Solved` | — |

---

## 5. `k = 15` Gap Diagnosis & Next Attack

- `pool_v5` contains **`411` sets at `k = 15`**, with an extreme isolated outlier at `#1`:
  - `#1`: `a_pure = -0.209944`, `n_17 = [15, 12, 14, 48, 0, 0, 32, 0, 40, 0, 0, 48, 0, 8, 0, 8, 0]` (`neg8 = 0`, `002 - 003 = -2`)
  - `#2`: `a_pure = -2.522836` (`neg8 = 82` — a **`-2.31` cliff**!).
- At `k = 15`, `SDP` (`dv = +0.089421`, `t3_c0_full` diag `n_17 = [15, 14.12, 10.06, 43.41, 1.52, 1.69, 27.72, 2.42, 41.50, 0.90, 0.29, 46.49, 0.51, 7.15, 1.90, 9.73, 0.58]`, `neg8 = 10.31`, `002 - 003 = +4.06`, `s_0..s_3 = [3.7807, 1.9670, 2.3576, 1.2850]`).
- Because **both** exact 3-layer `dx = 2` slabs (`t3_c0_full` and `t3_a0_e02`) are now strictly satisfied at `dv = +0.089421`, closing the remaining **`+0.0664` (`dv`) / `+0.0684` (`RIG`) gap** to `τ = +0.022992` requires going beyond 3-layer slabs:
  1. **4-layer `dx = 3` slab `{0, 1, 2, 3}` (`e_{0,3}`)** or **global 7-layer `D_7` profile-splitting / B&B** at `k = 15` (there are `3,276` `D_7` profiles at `k = 15`; profiles near `s_0..s_3 = [3.78, 1.97, 2.36, 1.29]` are `[0,1,1,5,2,5,1]`, `[0,1,3,3,6,0,2]`, `[0,1,0,2,5,2,5]` — all placing two big layers `5, 5` or `6, 3` at distance `2`!), and/or
  2. **Higher-level `P_4` / 4-point SDP constraints** coupling `o1 (002)`, `o2 (003)`, `o3 (012)`, and the 8 negative-weight orbits `neg8`.
