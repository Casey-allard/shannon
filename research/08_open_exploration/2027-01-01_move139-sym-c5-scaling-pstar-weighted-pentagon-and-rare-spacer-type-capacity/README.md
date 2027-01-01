# Move 139 — `m = 4` $N_+$ Dual Audit & `Sym^m(V_+)` Scaling · Weighted Pentagon $P^*$ (`367.1529`) · Rare-Spacer Fixed-Type Capacity

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Does `Sym^m(V_+)+Galois` scale linearly across `m = 2..10` and what is the exact `m = 4` $N_+$ dual certificate, can higher powers of $P^* = C_5[359,19,8,8,348]$ (`k = 4..12`) climb toward Ocean (`367.5597`) or does weighted `TH'`/`TH'_3`/`N_+` tighten below `367.5886`, and how does exact rare-spacer fixed-type capacity $C_k(C_5; p)$ compare to Marton's $\lambda(C_5, p_{\mathrm{opt}}) = 0.141752$? |
| Builds on | Step 19 `r3_pentagon_reduction_digest.md`, Move 138 (`REPORT_M138_SCHUR_WEYL_DUAL_NPLUS_C7_TH3_AND_H7_QUOTIENTS.md`) |
| Assumption it breaks | Isolates the exact parity-block source (`r = 2, 4` jointly) and upper-cut dominance (`u_1: 460/1,750, u_2: 0/1,765`) of Move 138's `0.4030` bound; applies rare-spacer pruning (`#{1,2,3} <= 2`) to $(P^*)^{\boxtimes 4..6}$ and exact $S_3$ Schur–Weyl duals to $(P^*)^{\boxtimes 3}$; measures exact fixed-type shell capacities against Marton. |

## Current decision

**Status:** `active` (all three Move 139 tracks passed single-threaded under `-W error`, zero warnings; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **What became provable / measured:**
  - `m = 4` `N_+ + TH' + Galois` dual audit certified **`primal = dual = 0.403046` (`gap = 2.05e-8, stat = 2.61e-6, me = +9.42e-11`)**, `u_1 = 460/1,750` active, `u_2 = 0/1,765` active. Parity ablation shows **`r = 2` and `r = 4` must act jointly** (`0.313 → 0.365` / `0.368 → 0.403`). Exact collapsed `Sym^m(V_+) + Galois` (+ `PairCap`, slack everywhere) peaks at `m = 6` (`0.3392`) and decays `O(1/m)` (`m = 10: 0.2214`).
  - **New exact $(P^*)^{\boxtimes 4}$ record:** rare-spacer MILP (`sp <= 2, nv = 328`) hit **`18,171,374,529` (`rate = 367.152885, c7 = 3.25813735, 99.8815%` of $\vartheta_w$, `st = 1, 8.0s`)**, jumping **`+0.0427`** over `k = 3`'s `367.1102`. Duals: `k = 2` `N_+ + TH' = 134,752.9999` (exact `134,753`!), `k = 3` $S_3$-reduced `TH'_3 = 49,666,516.60` (`367.58228`).
  - Rare-spacer constant-type shells (`40` exact MILPs): **`alpha(n_0, 0, 1, 0, n_4) = k`** (`6/6`), **`alpha(n_0, 1, 0, 0, n_4) = min(k, 2 n_4 + 1)`** (`10/10`), and `P*`'s `inj - lam` gap is only **`0.0339`** (vs `0.535` on $P_R$).
- **What changes next:** Push $(P^*)^{\boxtimes 4, 5}$ rare-spacer packing (`sp <= 2, 3`, deeper search/solver) to see if `P*` climbs past `367.2+` toward Ocean (`367.5597`), AND test $S_3$-reduced `N_+ + TH'` on $(P^*)^{\boxtimes 3}$ (and `m = 6` cross-parity `r = 2, 4` on $C_5^{\boxtimes 6}$).

## Evidence

- **Full report:** [`REPORT_M139_SYM_C5_SCALING_PSTAR_AND_RARE_SPACER_CAPACITY.md`](REPORT_M139_SYM_C5_SCALING_PSTAR_AND_RARE_SPACER_CAPACITY.md)
- **Track 1 (`71.12s PASS`, `0` warnings):** [`check_track1_m4_nplus_dual_and_sym_m_scaling.py`](checks/check_track1_m4_nplus_dual_and_sym_m_scaling.py) · [`track1_results.json`](data/track1_results.json)
  - `N_+` dual audit: `0.403046` (`gap = 2.05e-8`, `u1 = 460/1750, u2 = 0/1765`).
  - `Sym^m(V_+)+Galois`: `m = 2: 0.2400`, `4: 0.2933`, `6: 0.3392`, `8: 0.2978`, `10: 0.2214` (all `optimal`, `+PairCap` slack).
- **Track 2 (`213.86s PASS`, `0` warnings):** [`check_track2_pstar_weighted_pentagon_primal_and_dual.py`](checks/check_track2_pstar_weighted_pentagon_primal_and_dual.py) · [`track2_results.json`](data/track2_results.json)
  - **`k = 4` rare-spacer (`sp <= 2`): `18,171,374,529` (`367.152885`, `3.25813735`)**; `k = 2` `N_+ + TH' = 134,752.9999`; `k = 3` `TH'_3 = 49,666,516.60`.
- **Track 3 (`31.89s PASS`, `0` warnings):** [`check_track3_rare_spacer_fixed_type_capacity.py`](checks/check_track3_rare_spacer_fixed_type_capacity.py) · [`track3_results.json`](data/track3_results.json)
  - `P*`: `lam = 0.141752, inj = 0.175626`; exact shell laws `(n_0, 0, 1, 0, n_4) = k` and `(n_0, 1, 0, 0, n_4) = min(k, 2 n_4 + 1)`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `m=4` `N_++TH'+Gal = 0.403046` dual audit (`u2=0`) & ablation | numerical (`gap=2.05e-8`, `stat=2.61e-6`) | `track1_results.json` | `check_track1...py` | $C_5^4$ |
| `Sym^m(V_+)+Galois` (+ `PairCap`) peaks at `m=6` (`0.3392`), decays `O(1/m)` | numerical (`optimal` all `m=2..10`) | `track1_results.json` | `check_track1...py` | $C_5^{2..10}$ |
| $(P^*)^{\boxtimes 4}$ rare-spacer IS `18,171,374,529` (`367.1529`) | computer-assisted (exact conflict check) | `track2_results.json` | `check_track2...py` | $P^{*1..4}$ |
| $(P^*)^{\boxtimes 2}$ `N_++TH'=134,753` & $(P^*)^{\boxtimes 3}$ `TH'_3=49,666,517` | numerical | `track2_results.json` | `check_track2...py` | $P^{*2,3}$ |
| Shell laws `(n_0,0,1,0,n_4)=k` & `(n_0,1,0,0,n_4)=min(k,2n_4+1)` | computer-assisted (exact `HiGHS`) | `track3_results.json` | `check_track3...py` | $C_5^{4..8}$ (`40` shells) |

## Closing summary

Move 139 remains `active` as the latest session anchor; Move 138 was marked `closed`. The corridor is unchanged. Rare-spacer pruning jumped $(P^*)^{\boxtimes 4}$ to **`367.1529`**, while `m = 4` `N_+` dual audit proved `100%` upper-cut dominance and `r = 2, 4` cross-parity synergy.
