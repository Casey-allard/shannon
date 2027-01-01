# Move 141 — Asymmetric `P_R`/`P*` `k = 4..6` Search · Layered Rare-Spacer Theory · First-Ever `m = 6` Mixed-Parity `Z_2^6 ⋊ S_6` Schur–Weyl SDP

**Date:** 2027-01-01  
**Status:** active (all three tracks PASS, single-threaded `-W error`, zero warnings)  
**Certified $\Theta(C_7)$ corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954`

---

## Executive Summary

1. **New exact `P_R k = 4` weighted-pentagon records (`Track 1`, `242.76s`):**
   - **`P_R = C_5[327, 316, 8, 8, 19]` (`32 + \vartheta_w = 367.590362`):**
     - `k = 4, sp <= 3`: **proven optimal (`kOptimal`, `18.09s`)** at **`12,619,994,177`** (`eff = 367.169729`, `c7 = 3.25816726`, `|IS| = 19`).
     - `k = 4, full (625v)`: **`12,620,017,857`** (`eff = 367.169887`, `c7 = 3.25816754`, `|IS| = 21`, `kTimeLimit 30s`) — strictly above `P* k = 4` (`367.156640`).
   - **Asymmetric `k = 5, 6` search (`WBLS` + exact Clique-LNS):**
     - `P_R k = 5`: `4,227,709,056,143` (`eff = 367.135951`, `|IS| = 43`, hist `{'0': 1, '1': 5, '2': 14, '3': 14, '4': 7, '5': 2}`).
     - `P_R k = 6` (`sp<=2` + `sp=3` refill): `1,417,385,096,881,953` (`eff = 367.156755`, `|IS| = 48`, hist `{'0': 1, '1': 6, '2': 21, '3': 20}`).
     - `P* k = 5`: `6,666,959,519,471` (`367.100997`, `|IS| = 50`); `P* k = 6`: `2,449,298,950,275,489` (`367.147267`, `|IS| = 48`).
     - `P_pair k = 5 LNS`: `166,302` (`11.070812`, `|IS| = 45`).
2. **Why `0^k`-anchored families peak at finite `k` & `max_p C_GV` collapse (`Track 2`, `32.58s`):**
   - **Fixed-background ceiling (exact over all 16 partitions of `[4]`):** `P*` caps at `18,141,126,721 == 367^4`, `P_R` caps at `12,594,450,625 == 335^4`.
   - **Explicit arbitrary-$k$ `L1` family (`k = 4..32`, all verified conflict-free):** decays monotonically toward `w_0` (`P*: 366.91 → 365.20`, `P_R: 366.90 → 365.07`), explaining why single-peak `k = 5, 6` codes drop below `k = 4` (`367.1699`). Sustaining `> 367` asymptotically requires positive fraction of coordinates off `0^k` (block-recursive over `k = 4` guarantees `>= 367.169887` for all `k = 4m`, or mixed-shell coding near `p_opt`).
   - **`max_{p in Delta_5} [C_GV(C_5; p) + sum p_i ln w_i]`:** locks to exact `alpha_1` on all 5 pentagons (`C_5: 2.000`, `P*: 367.000005`, `P_R: 334.999911`, `P_tiny: 5.000`, `P_pair: 11.000`).
3. **First-ever `m = 6` mixed-parity `Z_2^6 \rtimes S_6` Schur–Weyl SDP solved to `OPTIMAL` (`Track 3`, `208.32s`):**
   - At `m = 4`, the `9` blocks of `Sym^r(V_-) x (2-row V_+)` capture **`99.98%`** of the full `16`-block optimum (`TH+Gal = 0.331295`, `TH'+Gal = 0.364240`, `N_++TH'+Gal = 0.402979`), and **every one of the `9` blocks is load-bearing** under leave-one-out (`+0.051` to `+0.071` on `TH'`, `+0.035` to `+0.053` on `N_+`).
   - Our new weight-space Casimir (`C_2 + 0.07 C_3`, separating `(3,3,0)` from `(4,1,1)` at `k = 6`!) + split-Kronecker builder matched Move 138's `m = 4` `min9` blocks to **`eig_diff <= 7.11e-14`** (`0.46s`), built `m = 6` (`n_orb = 8,688`, `16` blocks, `max_dim = 48`, `sum(dim^2) = 16,302`) in **`26.93s`**, and passed `S_2^{\times 3}` feasibility (`galois_err = 3.55e-15`, `min_eig = -3.08e-15`).
   - After SVD rank-reduction of the `56 x 28` Galois equality matrix to its `13` independent rows (`max_threads = 1`), **`CLARABEL` solved both `m = 6` SDPs to `status = optimal`**:
     - **`m = 6` `TH + Galois` = `0.399758` (`0.06663/m`, `49.84s`, `min_eig = -4.58e-7`)**
     - **`m = 6` `TH' + Galois` = `0.451606` (`0.07527/m`, `78.85s`, `min_eig = -4.90e-8`)** — **`+33.1%` above `Sym^6(V_+) = 0.3392`!**

---

## 1. Track 1 — Asymmetric `P_R`, `P*`, `P_pair` `k = 4, 5, 6` Search

Script: [`check_track1_asymmetric_pr_pstar_k56_search.py`](checks/check_track1_asymmetric_pr_pstar_k56_search.py) · Data: [`track1_results.json`](data/track1_results.json)

| Pentagon | `k` | Method / Status | Exact $\alpha_w$ | Effective rate | $C_7^{1/5}$ | `|IS|` | Histogram |
| :--- | ---: | :--- | ---: | ---: | ---: | ---: | :--- |
| `P_R` | 4 | `sp <= 2` (`kOptimal`) | `12,619,324,481` | `367.165283` | `3.25815936` | `15` | `1,4,10` |
| `P_R` | 4 | `sp <= 3` (**`kOptimal`**) | **`12,619,994,177`** | **`367.169729`** | **`3.25816726`** | `19` | `1,4,10,4` |
| `P_R` | 4 | full `625`v (`TL 30s`) | **`12,620,017,857`** | **`367.169887`** | **`3.25816754`** | `21` | `1,4,10,4,2` |
| `P_R` | 5 | `WBLS` + Clique-LNS | `4,227,709,056,143` | `367.135951` | `3.25810730` | `43` | `1,5,14,14,7,2` |
| `P_R` | 6 | `sp<=2` LNS + `sp=3` rf | `1,417,385,096,881,953` | `367.156755` | `3.25814422` | `48` | `1,6,21,20` |
| `P_star` | 5 | `WBLS` + Clique-LNS | `6,666,959,519,471` | `367.100997` | `3.25804526` | `50` | `1,5,13,17,12,2` |
| `P_star` | 6 | `sp<=2` LNS + `sp=3` rf | `2,449,298,950,275,489` | `367.147267` | `3.25812738` | `48` | `1,6,21,20` |
| `P_pair` | 5 | `WBLS` + Clique-LNS | `166,302` | `11.070812` | — | `45` | `1,5,15,12,10,2` |

Every reported independent set passed exact pairwise circular-$L_\infty \ge 2$ conflict checking and arbitrary-precision Python `int` weight summation.

---

## 2. Track 2 — Fixed-Background Ceiling, `k = 4..32` Layered Families & `max_p C_GV`

Script: [`check_track2_multilayer_rare_spacer_family.py`](checks/check_track2_multilayer_rare_spacer_family.py) · Data: [`track2_results.json`](data/track2_results.json)

- **Exact Fixed-Background Ceiling (all 16 partitions of `[4]`):** `P_star == 367^4` (`18,141,126,721`), `P_R == 335^4` (`12,594,450,625`).
- **Explicit Arbitrary-$k$ Family `L1` (`L1_alt` effective rate):**
  - `P_star`: `k=4: 366.9128`, `k=6: 366.7480`, `k=8: 366.5919`, `k=12: 366.3031`, `k=16: 366.0413`, `k=24: 365.5837`, `k=32: 365.1955`.
  - `P_R`: `k=4: 366.9045`, `k=6: 366.7249`, `k=8: 366.5556`, `k=12: 366.2444`, `k=16: 365.9646`, `k=24: 365.4801`, `k=32: 365.0737`.
- **Exact `max_{p in Delta_5} [C_GV(C_5; p) + sum p_i ln w_i]`:**
  - `C_5_unw`: `2.000000` (`alpha_1 = 2`, `p = [0, 0.5, 0, 0, 0.5]`).
  - `P_star`: `367.000005` (`alpha_1 = 367`, `p = [0.978, 0, 0.022, 0, 0]`).
  - `P_R`: `334.999911` (`alpha_1 = 335`, `p = [0.976, 0, 0.006, 0.018, 0]`).
  - `P_tiny`: `5.000000` (`alpha_1 = 5`); `P_pair`: `10.999997` (`alpha_1 = 11`).

---

## 3. Track 3 — `m = 4` Minimal `9`-Block Audit & `m = 6` Mixed-Parity `Z_2^6 \rtimes S_6` SDP

Script: [`check_track3_m4_minimal_dual_and_m6_schur_weyl.py`](checks/check_track3_m4_minimal_dual_and_m6_schur_weyl.py) · Data: [`track3_results.json`](data/track3_results.json)

### `m = 2 -> 4 -> 6` `Conjecture 120.3` Scaling Table (`Var(Z_0)` / `Var(Z_0) / m`)

| Relaxation | `m = 2` | `m = 4` | `m = 6` | `Δ(2→4)` | `Δ(4→6)` | `Var/m` at `m = 6` |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Degree-2 SDP (Move 136) | `0.2400` | `0.1600` | `0.0000` | `-0.0800` | `-0.1600` | `0.0000/m` |
| `Sym^m(V_+) + Galois` (Move 139) | `0.2400` | `0.2933` | `0.3392` | `+0.0533` | `+0.0459` | `0.0565/m` |
| **`TH + Galois` (`min_r` blocks)** | **`0.2400`** | `0.3314` (`0.3325` full) | **`0.399758` (`optimal`)** | `+0.0914` | `+0.0684` | **`0.0666/m`** |
| **`TH' + Galois` (`min_r` blocks)** | **`0.2400`** | `0.3643` (`0.3646` full) | **`0.451606` (`optimal`)** | `+0.1243` | `+0.0873` | **`0.0753/m`** |
| True `{0,1}` floor (`0.12 m`) | `0.2400` | `0.4800` | `0.7200` | `+0.2400` | `+0.2400` | `0.1200/m` |

- **Honest scaling read:** `TH' + Galois` jumps `+0.1124` (`+33.1%`) above `Sym^6(V_+)` and widens its margin over `TH + Galois` (`0.032 → 0.052`), yet its step increment decays (`+0.1246 → +0.0870`, ratio `0.70`), leaving `Var(Z_0)/m = 0.0753` below `0.12`.
- **`m = 4` leave-one-out (`min9`, `TH'+Gal = 0.364240`, `N_++TH'+Gal = 0.402979`):** Every single one of the `8` non-trivial blocks is load-bearing; dropping `(r=0, ce=2)` or `(r=1, ce=3)` collapses `TH'` to `0.293333`, and dropping any other block cuts `TH'` by `0.05106` and `N_+` by `0.03520–0.04590`.

---

## What Changes Next

1. **Corridor unchanged** (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`).
2. **On `Conjecture 120.3` (highest-leverage next step!):** Add **`N_+(u_1)` upper clique cuts** (zero `u_2`!) directly to our proven, `27s`-build `m = 6` mixed-parity `Z_2^6 \rtimes S_6` Schur–Weyl model (`8,688` vars, `optimal` in `79s` without cuts) to measure whether **`m = 6` `N_+(u_1) + TH' + Galois`** holds linear `~0.10/m` scaling (`0.4030 → ~0.60+`) or bends down like `TH' + Galois` (`0.3646 → 0.4516`).
3. **On Step 19 weighted pentagons (`P_R`, `P*`):** Single-peak `0^k`-anchored packing is now structurally understood (`k = 4` beats `k = 5, 6` and `L1` decays toward `w_0`). Any genuine push past `367.17` toward Ocean (`367.5597`) must target **mixed-type codes near `p_opt`** (not `0^k` perturbations) or **cross-block twisted lifts of the `k = 4` `21`-word `P_R` block (`12,620,017,857`)**.
