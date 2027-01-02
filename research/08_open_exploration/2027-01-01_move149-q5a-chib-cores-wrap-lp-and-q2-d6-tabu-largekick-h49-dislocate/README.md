# Move 149 — `Q5a` Exact $\chi_b(S_k)$, Critical Cores $H_{\min}$ & Global-Wrap LP + `Q2` `H_49` Dislocation & Tabu-Refill Two-Center `largekick` Push

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Q5a exact chi_b(S_k), minimum chi_f-critical cores H_min, global-wrap DFZ+capR LP & true-boundary warm-start + Q2 d=6 H_49 non-greedy dislocation & tabu-respecting two-center largekick push |
| Builds on | Move 148 (`chi_f(S_k)`, `S_k0_42` warm-start, `2D_7x192 -> 1,101`, `H_49` burst self-heal), Move 147 (`DFZ+capR`, `M147_7x192`), Move 146 (`U_49`, `M146_7x191`, `K`-pivot WalkSAT), Stage 25 `d6_ladder_best.json` (`H_49`, `1,078`) |
| Assumption it breaks | Replaces Move 148's rigid `S_0` warm-start and `83k`-col set-cover MILP with exact `K_4`-pinned vertex-color MILPs and true-boundary `0/1` witnesses; tests global torus-wrap meets in `DFZ+capR`; replaces greedy refill on `H_49` and single-center kicks on `7×192`/`7×191` with exact `m=2`-cluster cavities, non-greedy dislocation bursts, tabu two-pass refill, and simultaneous `2×` kicks |

## Current decision

Closed (no certified corridor change: `3.258858884021 < Theta(C_7) <= 3.3176672073940954`). Track 1 corrected Move 148's `k=1` warm-start artifact by proving exact all-field `0/1` realizations cover **`46/49` vertices (`chi_3(S_4)=14`)** and **`47/49` vertices (`chi_4(H_min^(14/3))=19`)** while exhaustively proving **`H_min^(19/4) == 48v`**. Global-wrap `DFZ+capR` (`281` orb, `54,164` rows, `28/28` global meets, `viols <= 3.11e-15`) stays locked at `14/3` with `I_10 = 1.0`. Track 2 proved `H_49` (`1,078`) strictly locally optimal on `10/10` `<= 44`-codeword ball cavities (`uncon=1,078, disloc=1,077`) and self-healing across `4/4` non-greedy dislocation bursts, pushed `2D_7x191_M146` to **`1,097` (`+14`)**, and reached **`1,099`** on `2D_7x192_M147` (`km=4, rm=1`; `25/25` slabs `kOptimal` `0` gain, `2` below Move 148's `1,101`).

## Evidence

- Report: [`REPORT_M149_Q5A_CHIB_CORES_WRAP_LP_AND_Q2_D6_TABU_LARGEKICK.md`](REPORT_M149_Q5A_CHIB_CORES_WRAP_LP_AND_Q2_D6_TABU_LARGEKICK.md)
- Track 1 (`394.41s PASS`): [`checks/check_track1_q5a_chib_cores_and_wrap_lp.py`](checks/check_track1_q5a_chib_cores_and_wrap_lp.py) → [`data/track1_results.json`](data/track1_results.json)
- Track 2 (`725.75s PASS`): [`checks/d6_v2_bls.c`](checks/d6_v2_bls.c), [`checks/check_track2_q2_d6_h49_dislocate_and_tabu_largekick.py`](checks/check_track2_q2_d6_h49_dislocate_and_tabu_largekick.py) → [`data/track2_results.json`](data/track2_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| Exact `\|D_10\| = 7` (`980` size-`10` ISs), `\|V\D_10\| = 42`, `chi_f = 14/3`; all `9` `47v` orbits have `chi_f = 4.70` -> `H_min^(19/4) == 48v` (`chi_f = 4.80`) | computer-assisted (exact LP/MILP) | `data/track1_results.json` | `HiGHS kOptimal`, all size-10 ISs hit, `alpha = 9` asserted | N/A (exact $C_7^{\boxtimes 2}$ subgraph) |
| Exact `chi_3(S_k) = 14` (`k=0..4`, `46v`), `15` (`k=5..7`); `chi_4(S_k) = 19` (`k=0..3`, `45v`), `20` (`k=6..7`); `chi_4(H_min^(14/3)) = 19` (`47v`) | computer-assisted (exact MILP) | `data/track1_results.json` | `verify_bfold_coloring` + `K_4`-clamped `rk_F2 = rk_F3 = r` | `chi_1=5, chi_2=10` all `k=0..7` |
| Global-wrap `DFZ+capR` LP (`281` orb, `54,164` rows, `28/28` global meets) = `14/3` | computer-assisted (exact LP) | `data/track1_results.json` | `viols: U_5=3.11e-15, U_49=8.88e-16` | `C_5^{*2} == 5.000000` |
| `H_49` (`1,078`): `10/10` `<= 44`-cw ball cavities `kOptimal` (`uncon=1,078, disloc=1,077`); `4/4` non-greedy bursts self-heal to `1,078` | numerical / exact local MILP | `data/track2_results.json` | `verify_independent_set` + `post_burst_hamming > 0` | `d=4` cal `106` (`2.02M/s`) |
| `2D_7x191_M146 -> 1,097` (`+14`); `2D_7x192_M147 km=4 rm=1 -> 1,099` (`25/25` slabs `kOptimal` `0` gain) | numerical | `data/track2_results.json` | `verify_independent_set` (`0` conflicts) | `d=4` cal `106` (`2.02M/s`) |

## Closing summary

Exact all-field `0/1` witnesses now reach `47/49` vertices (`chi_4 = 19`), narrowing `Crack 2A` on $\overline{C_7}^{*2}[K_4]$ to the last `2` vertices, while `DFZ+capR` remains pinned at `14/3` with `I_10 = 1.0`. On `Q2`, both `7×191` (`1,097`) and `7×192` (`1,099`, M148 `1,101`) sit tightly around `1,100` while `H_49` (`1,078`) resists every `<= 44`-cw cavity and non-greedy burst. Next: exact CDCL/SAT/Nullstellensatz on `H_min^(19/4)[K_4]` (`48v`) / `Cbar_7^{*2}[K_4]` (`49v`) on `wick` (if authorized) for `Q5a`, and parallel short-horizon multi-seed coprime sweeps / FFT $\Psi_I$-variance descent on `Q2`.
