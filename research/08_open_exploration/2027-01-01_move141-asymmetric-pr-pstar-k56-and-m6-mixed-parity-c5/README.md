# Move 141 — Asymmetric `P_R`/`P*` `k = 4..6` · Layered Rare-Spacer Theory · First-Ever `m = 6` Mixed-Parity `Z_2^6 ⋊ S_6` SDP

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Can asymmetric weighted-BLS + maximal-clique LNS-MILP push `P_R` and `P*` at `k = 4, 5, 6` past `367.17+`, what rates do explicit arbitrary-`k` adaptive-background layered families achieve, and does the first-ever `m = 6` mixed-parity `Z_2^6 \rtimes S_6` Schur–Weyl SDP climb past `Sym^6(V_+) = 0.3392` toward linear scaling on `Conjecture 120.3`? |
| Builds on | Move 140 (`REPORT_M140_PSTAR_CLIQUE_CPSAT_S3_NPLUS_AND_CROSS_PARITY_C5.md`), Move 139 dual certificate |
| Assumption it breaks | Drops `Z_k`-cyclic symmetry for asymmetric `k = 4..6` packing (`WBLS` + exact Clique-LNS) and tests `max_p C_GV`; builds the first-ever `m = 6` mixed-parity `Z_2^6 \rtimes S_6` Schur–Weyl SDP (`16` `Sym^r(V_-) x 2-row V_+` blocks via weight-space `C_2 + 0.07 C_3` Casimir + split-Kronecker caching + SVD rank-reduced Galois equalities). |

## Current decision

**Status:** `active` (all three Move 141 tracks passed single-threaded under `-W error`, zero warnings; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **What became provable / measured:**
  - **New `P_R k = 4` records (Track 1):** `sp <= 3` **proven optimal (`18.09s`)** at **`12,619,994,177`** (`eff = 367.169729`, `|IS|=19`); full `625`v **`12,620,017,857`** (`eff = 367.169887`, `c7 = 3.25816754`, `|IS|=21`). Asymmetric `k = 5, 6` reached `367.1360` / `367.1568` (`P_R`) and `367.1010` / `367.1473` (`P*`).
  - **Turnover mechanism & `max_p C_GV` collapse (Track 2):** Exact fixed-background ceiling caps all 16 `k=4` partitions at `367^4` (`P*`) / `335^4` (`P_R`). Explicit arbitrary-`k` `L1` families (`k=4..32`, all verified) decay monotonically toward `w_0` (`366.91 -> 365.20` on `P*`, `366.90 -> 365.07` on `P_R`). `max_{p} [C_GV(C_5; p) + sum p_i ln w_i]` locks to exact `alpha_1` on all 5 pentagons.
  - **First-ever `m = 6` mixed-parity `Z_2^6 \rtimes S_6` SDP (`OPTIMAL`, Track 3):** `m = 4 min9` captures `99.98%` of 16-block optimum (all 9 blocks load-bearing). Weight-space Casimir builder matches `m = 4` to `7.11e-14`, builds `m = 6` (`n_orb = 8,688, 16 blks, max_dim = 48`) in `26.93s`, passes `S_2^3` (`galois_err = 3.55e-15`), and with SVD rank-13 Galois reduction solves **`OPTIMAL`**: **`TH+Gal = 0.399758` (`49.8s`, `0.0666/m`)**, **`TH'+Gal = 0.451606` (`78.9s`, `0.0753/m`, `+33.1%` above `Sym^6 = 0.3392`)**. Increments are sub-linear (`+0.1246 -> +0.0870`).
- **What changes next:** Add **`N_+(u_1)` upper clique cuts** (zero `u_2`!) to the fast `m = 6` `Z_2^6 \rtimes S_6` model to test whether `0.4030 -> ~0.60+` linear scaling holds; on weighted pentagons, shift from single-peak `0^k` perturbations to **mixed-shell `p_opt` codes** or **cross-block twisted lifts of the `k = 4` `21`-word `P_R` block**.

## Evidence

- **Full report:** [`REPORT_M141_ASYMMETRIC_PR_PSTAR_K56_AND_M6_MIXED_PARITY_C5.md`](REPORT_M141_ASYMMETRIC_PR_PSTAR_K56_AND_M6_MIXED_PARITY_C5.md)
- **Track 1 (`242.76s PASS`, `0` warnings):** [`check_track1_asymmetric_pr_pstar_k56_search.py`](checks/check_track1_asymmetric_pr_pstar_k56_search.py) · [`track1_results.json`](data/track1_results.json)
- **Track 2 (`32.58s PASS`, `0` warnings):** [`check_track2_multilayer_rare_spacer_family.py`](checks/check_track2_multilayer_rare_spacer_family.py) · [`track2_results.json`](data/track2_results.json)
- **Track 3 (`208.32s PASS`, `0` warnings):** [`check_track3_m4_minimal_dual_and_m6_schur_weyl.py`](checks/check_track3_m4_minimal_dual_and_m6_schur_weyl.py) · [`track3_results.json`](data/track3_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `P_R k=4 sp<=3`: `12,619,994,177` (`kOptimal`); full: `12,620,017,857` (`367.1699`) | computer-assisted (exact conflict + big-int) | `track1_results.json` | `verify_c5_pts` | `P_R, P*, P_pair k=2..3` exact |
| Fixed-bg ceiling `367^4 / 335^4`, `L1` decay `k=4..32`, `max_p C_GV == alpha_1` | computer-assisted / numerical | `track2_results.json` | `verify_c5_pts` | `C_5_unw = 2.0 == ln(5/3)` |
| `m=4 min9` (`99.98%`, all 9 load-bearing) & `m=6` `TH+Gal=0.3998`, `TH'+Gal=0.4516` | numerical (`optimal`, `min_eig >= -4.6e-7`) | `track3_results.json` | `m4` `eig_diff <= 7.1e-14`, `S_2^3` | `C_5^4, C_5^6` |

## Closing summary

Move 141 remains `active` as the latest session anchor; Move 140 was marked `closed`. The corridor is unchanged. Track 1 pushed `P_R k = 4` to **`367.1699`**, Track 2 explained the `0^k`-anchored finite-`k` turnover and `max_p C_GV == alpha_1` collapse, and Track 3 achieved the **first-ever `OPTIMAL` `m = 6` mixed-parity `Z_2^6 \rtimes S_6` Schur–Weyl SDP (`TH+Gal = 0.3998`, `TH'+Gal = 0.4516`, `+33.1%` above `Sym^6`)**.
