# Move 147 — `Q5a` Ambient-Rank-Capped LP & Torus-Closure Obstruction Seam + `Q2` `H_49` `2`-Covered Crystal & `2D_7x192` Fast-BLS (`1,095` / `1,094`)

| Field | Value |
| :--- | :--- |
| Status | closed (set in `research/campaigns.json`) |
| Started | 2027-01-01 |
| Question | `Q5a` ambient-rank-capped 2D cross-tube polymatroid LP & minimal obstruction-core ladder on `Cbar_7^{*2}[K_3]` (`r=14`) and `[K_4]` (`r=19`) over `F_2/F_3` + `Q2` `d=6` release of `H_49` (`1,078`) and `7xN_2` / `49xN_3` Beatty fast-BLS beyond `1,083`. |
| Builds on | Move 146 (`U_49` `R=4.90`, `K`-pivot `ff_noncirc_minrk.c`, `2D_7x191 -> 1,083`), Stage 25 `d6_ladder_best.json` (`H_49`, `1,078`), Move 142 gap anatomy |
| Assumption it breaks | Fixes Move 146's missing `x_k <= R` ambient-rank cap in the polymatroid LP, maps the exact `0/1`-impossibility torus-closure seam `S_k0_42 -> S_k7_49`, explains why `d6_ladder_best.json` never moves under `1-1` BLS (`m=1` count `== 0`), and sweeps `7xN_2` / `49xN_3` Beatty seeds |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain `[Open]`).
- **`Q5a`:** Ambient-rank-capped `DFZ+capR` LP (`294` orbits, `20` meets, `49,432 + 1,168` rows, `viols <= 3.11e-15`) stays at `14/3`. Core ladder proves **`S_k0_42` (`{0..5}×Z_7`, `85.7%` of torus, `126`v/`168`v) is exact `SAT` (`ver_rk = 14, 19`) over both `F_2` and `F_3`**, with `best_E` jumping sharply only at the `x = 6` wrap-around seam (`k=2: 8/8`, `k=5: 20/20`, `k=6: 28/26`, `k=7: 28/30, 36/36`; no parity split).
- **`Q2`:** **`2D_7x192_SA` (`N = 1,344`, `mis = 679 kOptimal`) hit `1,095` in `4.0s` (`340k/s`) and `1,094` in `45s` (`V_6 = 0.21893`, `span = 64`)** — `+12` over Move 146 (`1,083`), `+17` over `1,078`, `+94` over random. Stage 25 `d6_ladder_best.json` (`1,078`) halted at **`step 1` (`nt == 0`)**: **`0` vertices have `m == 1`** across all `116,571` non-codewords. `15/15` slab cavities (`kOptimal`) gave `0` gains.

## Evidence

- Full report: [`REPORT_M147_Q5A_CORE_OBSTRUCTION_AND_Q2_D6_H7_H49_RELEASE.md`](REPORT_M147_Q5A_CORE_OBSTRUCTION_AND_Q2_D6_H7_H49_RELEASE.md)
- Track 1 verifiers & data: [`checks/check_track1_q5a_core_obstruction_and_capr_lp.py`](checks/check_track1_q5a_core_obstruction_and_capr_lp.py) (`75.34s PASS`, [`data/track1_results.json`](data/track1_results.json)), [`checks/check_track1c_torus_seam_42_to_49.py`](checks/check_track1c_torus_seam_42_to_49.py) (`204.97s PASS`, [`data/track1c_seam_results.json`](data/track1c_seam_results.json))
- Track 2 verifier & data: [`checks/d6_h7_h49_fast_bls.c`](checks/d6_h7_h49_fast_bls.c), [`checks/check_track2_q2_d6_h7_h49_beatty_release.py`](checks/check_track2_q2_d6_h7_h49_beatty_release.py) (`225.93s PASS`, [`data/track2_results.json`](data/track2_results.json))

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `DFZ+capR` (`x_k <= R`, `294` orb, `20` meets) locks at `14/3` | computer-assisted (exact LP) | `49,432+1,168` rows, `viols <= 3.11e-15` on `R=5.0, 4.90` | HiGHS `kOptimal` + dual-realization check | `C_5^{*2} == 5.000000` (`viol=0.0`) |
| `S_k0_42` (`126`v `b=3 r=14`, `168`v `b=4 r=19`) is `SAT` over `F_2` & `F_3` | computer-assisted (exact) | `ver_rk = 14, 19` on `S_k0_42` and all `14..29` base cores | `verify_dumped_matrix` (`0` err, exact GF rank) | `V_14 r=13 (E=6), r=18 (E=4)` |
| `x = 6` wrap-around seam jumps `0 -> 8 -> 28/36` with no `F_2/F_3` split | numerical + exact `alpha(S)` | `k=5: 14.1>14`, `k=6: 19.2>19`; `F_2 vs F_3` within `2` | Exact HiGHS `alpha(S_k)` | `S_k0_42` `SAT` |
| `2D_7x192_SA` reaches `1,095` (`4s`) / `1,094` (`45s`, `V_6=0.21893`) | numerical (0-conflict verified) | `15.16M` steps (`337k/s`), `15/15` slabs `kOptimal` `0` gain | Pairwise conflict check | `H49_ladder: nt=0` (`0` `m=1` verts) |

## Closing summary

Pinned the `Q5a` obstruction strictly to the global `x = 6` wrap-around seam (`S_k0_42` `85.7%` of torus is exact `SAT` at `r=14, 19` over both `F_2` and `F_3`), and pushed unpolarized `d=6` fast-BLS to **`1,095` (`4s`) / `1,094` (`45s`, `V_6 = 0.21893`)** via `2D_7x192_SA` while diagnosing `d6_ladder_best.json` (`1,078`) as a `2`-covered crystal (`0` `m=1` vertices). Certified corridor unchanged. Next: warm-start `ff_noncirc_minrk` from `S_k0_42` across `k=2..7` on `Q5a`, and run multi-seed `2D_7x192` + explicit symmetry-breaking burst release of `d6_ladder_best.json` (`1,078`, `wt/d = 0.7790`, `span = 0`) on `Q2`.
