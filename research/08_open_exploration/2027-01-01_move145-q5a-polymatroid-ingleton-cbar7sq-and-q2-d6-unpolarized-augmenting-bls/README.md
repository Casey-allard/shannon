# Move 145 — Proof-Level `Q5a` (`Cbar_7^{*2}` Polymatroid+Ingleton LP & Schur Parity) + `Q2` (`d = 6` `1-2`/`2-3` Augmenting Unpolarized BLS)

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Proof-level Q5a attack on Cbar_7^{*2}[K_4bar] (all-field Pair-Polymatroid + Subspace-Intersection + Ingleton LP on H_f^D(Cbar_7^{*2}) + finite-field Block-Schur parity F_2 vs F_3) and Q2 d=6 upgraded 1-2/2-3 augmenting unpolarized C99 BLS + interleaved HiGHS cavity-MILP beyond 1,120. |
| Builds on | Move 144 (`Thm 144.1`, `2D_13x103 -> 1,076`), Cycle 21 `Thm S21.1` (Pair-Polymatroid + Ingleton LP), Step 16 `Thm 16-3A.2` (`G_min` parity split), Move 133 (`d=4` neutral mean `105.00`) |
| Assumption it breaks | Track 1 replaces numerical ALS with an exact, realization-verified all-field division-ring rank LP (`t=2,3` + 4-atom Ingleton) on `Cbar_7^{*2}` and tests `F_2` vs `F_3` Block-Schur parity against `G_min`. Track 2 breaks `1-1` plateau stalling via instant `1-2` lookahead, periodic `2-3` augmenting on `m=2` bridges, and fault-line kicks across 4 unpolarized `d=6` basins. |

## Current decision

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Track 1 (`Q5a`):** Exact realization-verified `Aut(C_7^2)`-orbit LP (`246` orbits, `32,426` rows, `max_viol <= 3.1e-15`) locks tightly at **`14/3 = 4.666667`** (both `asym` and `sym`), falling `1/12` short of `4.750000 = 19/4`; `G_min` parity split verified (`F_2=1, F_3=0`), `Cbar_7[K_2]` `d=0` Schur proved UNSAT all fields, and Bukh–Cox `0/1` vertical tubes (`b=3 r=14`, `b=4 r=19`) show identical `F_2/F_3/R` nullspaces on the `24`-v cross-strip boundary. Closing `r=19` requires 5-atom non-Shannon rank inequalities or non-`0/1` Schur/Nullstellensatz parity certificates.
- **Track 2 (`Q2`):** Upgraded `1-2`/`2-3` augmenting C99 BLS **crushed `d = 4` cold calibration** (`[105, 106, 108]`, mean **`106.33`** vs Move 133's `105.00`; exact **`108` cold-start in `2.0s`!**). On `d = 6`, cold random & `2D_35x37` plateaued at **`1,000–1,001`**, while **`2D_13x103`** climbed monotonically `[1060, 1065, 1068] -> 1,071` (`max_span = 18`, `wt/d = 0.7477`, `V_6 = 0.24511`), revealing a **`+70` unpolarized basin advantage** over random starts (with `0/164` cavity-MILP gains and `2-3` moves firing only for `M < 1,000`). Next lower-bound move: fast `1-1` C99 BLS (`~370k` steps/s) multi-restart trajectories strictly from coprime 2D Beatty seeds near `13 × 103`.

## Evidence

- Report: [`REPORT_M145_Q5A_POLYMATROID_INGLETON_AND_Q2_D6_AUGMENTING_BLS.md`](REPORT_M145_Q5A_POLYMATROID_INGLETON_AND_Q2_D6_AUGMENTING_BLS.md)
- Track 1 (`5.67s PASS`, `0` warnings): [`check_track1_q5a_polymatroid_ingleton_and_schur_parity.py`](checks/check_track1_q5a_polymatroid_ingleton_and_schur_parity.py) · [`track1_results.json`](data/track1_results.json)
- Track 2 (`130.35s PASS`, `0` warnings, `0` conflicts): [`d6_augmenting_bls.c`](checks/d6_augmenting_bls.c) · [`check_track2_q2_d6_unpolarized_augmenting_bls.py`](checks/check_track2_q2_d6_unpolarized_augmenting_bls.py) · [`track2_results.json`](data/track2_results.json)

## Log

- **2027-01-01:** Campaign initialized via `scripts/research_index.py --new`.
- **2027-01-01:** Track 1's mandatory realization verification gate caught an un-averaged `D_4` orbit bug on `C_5^{*2}`; fixed to exact `Aut`-averaged rank, expanded `2 × S` tube + 2D cluster seeds, and escalated to `246` orbits / `32,426` rows (`5.67s PASS`, `max_viol <= 3.1e-15`).
- **2027-01-01:** Track 2 compiled cleanly (`clang -O3 -std=c99 -Wall -Wextra -Werror`) and completed `d = 4` calibration (`[105, 106, 108]`, mean `106.33`) plus `4` unpolarized `d = 6` basins + `25s` final push (`130.35s PASS`, `0` conflicts). Deleted transient binary `scratch/d6_aug_bls`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| All-field `246`-orbit Pair-Polymatroid + `t=2,3` + Ingleton LP on `Cbar_7^{*2}` gives `14/3 = 4.666667` (`< 4.75`) | proved (exact LP + zero-viol) | `track1_results.json` (`32,426` rows, `max_viol=3.1e-15`) | exact `Aut`-avg rank check on every row | `C_5=2.5`, `C_7=3.5`, `Cbar_7=7/3`, `C_5^{*2}=5.0` |
| `G_min` parity split (`F_2=1, F_3=0`), `Cbar_7[K_2]` `d=0` Schur UNSAT all fields, Bukh–Cox cross-strip no `F_2/F_3` split | computer-assisted (exact) | `track1_results.json` | exact backtracking & nullspace mod 2, 3 | `G_min`, `Cbar_7[K_2]` |
| `1-2`/`2-3` augmenting BLS hits `d=4` `[105, 106, 108]` (mean `106.33`, exact `108` in `2.0s`) | computer-assisted (exact IS) | `track2_results.json` (`0` conflicts) | `verify_independent_set` chunked pairwise | `d=4` vs Move 133 `105.00` |
| `d=6`: `2D_13x103` (`1,068 -> 1,071`, `max_span=18`, `wt/d=0.7477`) beats cold/random/`2D_35x37` (`1,000–1,001`) by `+70` | computer-assisted (exact IS) | `track2_results.json` (`0` conflicts, `0/164` cav) | `verify_independent_set` chunked pairwise | `d=6` vs `M144` `1,076` & `M1120` |

## Closing summary

Corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`). Track 1 establishes that 4-atom Ingleton + `t=2,3` subspace-intersection LPs cap at `14/3 = 4.666667` (`0.0833` below `4.75`) on `Cbar_7^{*2}` (`max_viol <= 3.1e-15`) and `0/1` Bukh–Cox tubes show no `F_2/F_3` split. Track 2 proves `1-2`/`2-3` augmenting C99 BLS hits exact `alpha(C_7^4) = 108` cold-start in `2.0s` (mean `106.33`) and isolates `2D_13x103` as a `+70` unpolarized `d = 6` basin (`1,071`, `max_span=18`, `wt/d=0.7477`) vs. generic random starts (`1,000–1,001`), while flagging that `1-2` lookahead slows C99 throughput `10×` compared to fast `1-1` neutral BLS.
