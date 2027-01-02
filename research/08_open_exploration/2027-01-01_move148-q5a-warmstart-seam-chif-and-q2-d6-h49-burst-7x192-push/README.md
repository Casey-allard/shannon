# Move 148 — `Q5a` Exact $\chi_f(S_k)$ & Warm-Start Seam Continuation + `Q2` `H_49` Rigid-Crystal Burst Test & `2D_7x192` Push (`1,101`)

| Field | Value |
| :--- | :--- |
| Status | closed (set in `research/campaigns.json`) |
| Started | 2027-01-01 |
| Question | `Q5a` exact fractional chromatic number `chi_f(S_k)` and stepwise warm-start continuation `S_k0_42 -> S_k7_49` on `Cbar_7^{*2}[K_3]` (`r=14`) and `[K_4]` (`r=19`) over `F_2/F_3` + `Q2` explicit burst release of `2`-covered `H_49` crystal (`1,078`) and multi-seed `2D_7x192` `fast_bls` push toward `1,120`. |
| Builds on | Move 147 (`S_k0_42` `SAT`, `x=6` seam, `2D_7x192 -> 1,095/1,094`, `H49_1078` `0` `m=1` verts), Move 146 (`K`-pivot WalkSAT) |
| Assumption it breaks | Replaces `|S|/alpha` lower bound with exact `chi_f(S_k)` over all `83,181` maximal ISs of `C_7^2`, tests warm-start continuation across `k=0..7`, adds `init_burst_k` + `nt==0` escape kicks to test `H_49` crystal rigidity, and scales `largekick` (`k_rem=12..22`) on `M147_7x192` |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (both `<` and `=` remain `[Open]`).
- **`Q5a`:** Exact `chi_f(S_k) = 14/3` for `k = 0..4`, jumping to `4.70` (`k=5`), `4.80` (`k=6`), `4.90` (`k=7`). Stepwise warm-start continuation from exact `S_k0_42` `SAT` (`ver_rk=14, 19`) hits a clockwork `+4` error/vertex wall even at `k=1` (`b=3: 0,4,8,12,16,22,26,26 vs 0,4,6,12,16,20,22,28`; `b=4: 0,2,8,12,18,22,26,36 vs 0,2,6,12,16,22,28,36`), zero `F_2/F_3` parity split.
- **`Q2`:** **`2D_7x192_M147_s1_km1` (`largekick` `12..22`) reached `1,101` (`== 3×367` without `I_367`!, `rate=3.213398`, `V_6=0.21118`, `span=46`, `wt/d=0.6547`)** — `+6` over Move 147 (`1,095`), `+33` over `s0_km0` (`1,068`), only `19` short of `1,120`. All `8` `H_49` burst runs (`k=6..32`, `8×2`) snapped straight back to `1,078, span=0` (`124k–127k` `nt==0` escapes). `20/20` slab cavities (`kOptimal`, `max_free=538`) gave `0` gains.

## Evidence

- Full report: [`REPORT_M148_Q5A_WARMSTART_SEAM_CHIF_AND_Q2_D6_H49_BURST_7X192.md`](REPORT_M148_Q5A_WARMSTART_SEAM_CHIF_AND_Q2_D6_H49_BURST_7X192.md)
- Track 1 verifier & data: [`checks/ff_noncirc_warmstart.c`](checks/ff_noncirc_warmstart.c), [`checks/check_track1_q5a_warmstart_seam_and_chif.py`](checks/check_track1_q5a_warmstart_seam_and_chif.py) (`351.88s PASS`), [`data/track1_results.json`](data/track1_results.json)
- Track 2 verifier & data: [`checks/d6_burst_bls.c`](checks/d6_burst_bls.c), [`checks/check_track2_q2_d6_h49_burst_and_7x192_push.py`](checks/check_track2_q2_d6_h49_burst_and_7x192_push.py) (`461.46s PASS`), [`data/track2_results.json`](data/track2_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| $\chi_f(C_7^{\boxtimes 2}[S_k]) = 14/3$ (`k=0..4`), `4.70/4.80/4.90` (`k=5/6/7`) | proved (computer-assisted, exact LP) | `83,181` maximal ISs of `C_7^2` (`0.09s`), HiGHS `kOptimal` | Asserts `S_0=14/3`, `S_7=49/10` | Complete max-IS enumeration |
| Warm-start from `S_k0_42` stalls at `+4`/vertex from `k=1` (no `F_2/F_3` split) | numerical | `0` beyond-$\chi_f$ SAT hits; `k=1..7` exact curve | `S_k0_42` `verify_dumped_matrix` (`14,19`) | `b=3,4 × F_2,F_3` |
| `2D_7x192_M147_s1_km1` reaches `1,101` (`rate=3.213398`, `V_6=0.21118`) | numerical (0-conflict verified) | `11.09M` steps (`317k/s`), `20/20` slabs `kOptimal` `0` gain | Pairwise conflict check | `s0_km0: 1,068` vs `s2_km2: 1,096` |
| `H_49` `1,078` self-heals from `k=6..32` and `8×2` bursts | numerical (0-conflict verified) | `8/8` runs snapped to `1,078, span=0` (`124k–127k` escapes) | `m=1` count `0` (Move 147) | `2D_7x192` unlocks `11M` steps |

## Closing summary

Exact $\chi_f(S_k)$ confirms `k=5, 6, 7` jump past `14/3` and `19/4`, warm-start continuation hits a `+4`/vertex wall immediately at `k=1` with zero `F_2/F_3` split, `H_49` `1,078` self-heals against bursts up to `k=32`, and `largekick` (`12..22`) lifted **`2D_7x192_M147` to `1,101`** (`== 3×367` without `I_367`, `V_6 = 0.21118`, `19` short of `1,120`). Certified corridor unchanged. Next: exact CDCL/Nullstellensatz on `wick` (if authorized) for `Q5a`, and longer multi-seed `largekick` (`k_rem=12..28`) push on `M147_7x192` + randomized-refill escape for `H_49` on `Q2`.
