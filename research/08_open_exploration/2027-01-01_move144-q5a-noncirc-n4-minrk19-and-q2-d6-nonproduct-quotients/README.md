# Move 144 — Non-Circulant `Q5a` (`n = 4, r = 19` on $\overline{C_7}^{*4}$ & `196`-v $\overline{C_7}^{*2}[\overline{K_4}]$) + `Q2` (`d = 6` Non-Translation Point-Group Quotients & 1D/2D Abelian Beatty-MIS)

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Q5a non-circulant n=4 r=19 minrank test on Cbar_7^{*4} and its 196-v blow-up Cbar_7^{*2}[K_4bar] (char 0 vs char 2/3) + Q2 d=6 non-translation point-group quotients and 1D/2D abelian Beatty-MIS search beyond 1,120. |
| Builds on | Move 143 (`Thm 143.1`, `S_401`-lift closure), Move 142 (Gap Anatomy), Move 138 (`C_7^6/H_7 = 1,050`), Move 133 (`d=6` BLS + cavity-MILP), Step 12 `Thm A2` (border-minrank `2^n`) |
| Assumption it breaks | Track 1 breaks circulant symmetry (testing full non-circulant block ALS on the exact `196`-v necessary subgraph `Cbar_7^{*2}[K_4bar]`, full `2,401`-v ALS, block-circulant `F_29`/`F_2`, and `242` small quotients `C_7^2 -> H_2`). Track 2 breaks translation periodicity (testing non-translation point-group quotients `B_6` + 2D non-cyclic Abelian Beatty projections escaping `Stage 17 Thm R3.4`'s 1D doubling obstruction). |

## Current decision

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Track 1 (`Q5a`):** `Thm 144.1` verified `0` mismatches (`H_{4,2} = Cbar_7^2[K_4]` `196`v, `C_5^4` contains `C_5[K_8]` so `minrk_F(C_5^{*4}) >= 20`, and `H_f^F(Cbar_7^2) >= 14/3 = 4.666667 > 4.451747 = theta_bar_7^2`). Every live sub-`5b` ALS run (`b=3, r=14` and `b=4, r=19`) diverged into border-rank (`max|M| = 27–157`, `err >= 2.69e-2`) just like proved-impossible controls (`r=13, 18`); block-circulant `F_29`/`F_2` gave `0` rank-19 hits; all `242` small quotients `C_7^2 -> H_2` stayed at `theta(H_bar) >= 5.000`. Next proof-level target for `Crack 2A`: exact affine Nullstellensatz / parity test on the **`196`-v** subgraph `Cbar_7^{*2}[K_4]` (not `2,401`v!).
- **Track 2 (`Q2`):** Non-translation `C12_negacyc_aff` hit `1,053 -> 1,056` (beating Move 138's `C_7^6/H_7 = 1,050`, still locked at `max_span = 36`), and exhaustive 1D geometric Beatty (`538,318` pairs) peaked at `N = 1,328 -> 1,003 -> 1,037`. By contrast, the unpolarized 2D non-cyclic seed `2D_13x103` jumped **`+231` (`845 -> 1,076`)** in `12s` of C99 BLS (`4.41M` steps, `max_span = 21`, `V_6 = 0.23932`, `R2_mult_Ic = 0.05774`, `wt/d = 0.73684`). No witness exceeded `1,120`. Next lower-bound move: longer unpolarized 6D BLS + cavity-MILP runs (once `wick` releases CPU from `r4`).

## Evidence

- Report: [`REPORT_M144_Q5A_NONCIRC_N4_MINRK19_AND_Q2_D6_NONPRODUCT_QUOTIENTS.md`](REPORT_M144_Q5A_NONCIRC_N4_MINRK19_AND_Q2_D6_NONPRODUCT_QUOTIENTS.md)
- Track 1 (`279.51s PASS`, `0` warnings): [`check_track1_q5a_noncirc_n4_minrk19.py`](checks/check_track1_q5a_noncirc_n4_minrk19.py) · [`track1_results.json`](data/track1_results.json)
- Track 2 (`197.87s PASS`, `0` warnings, `0` conflicts): [`d6_beatty_and_orbit_search.c`](checks/d6_beatty_and_orbit_search.c) · [`check_track2_q2_d6_nonproduct_quotients.py`](checks/check_track2_q2_d6_nonproduct_quotients.py) · [`track2_results.json`](data/track2_results.json)

## Log

- **2027-01-01:** Campaign initialized via `scripts/research_index.py --new`.
- **2027-01-01:** Track 1 calibration caught two real solver traps before trusting runs: (a) cold-start ALS at `reg = 1e-2` drops into border-rank on `Cbar_7^2 r=5` (`max|M|=50..99`), cured by starting at `reg = 1e-1` (`2.70e-7, max|M|=1.00`); (b) `2,401`-v ALS at `w_diag = 1` collapsed rows to `0` (`err=1.0`), cured by `w_diag = 4.0` + BLAS `np.matmul`. Completed Track 1 (`279.51s`, exit `0`, `-W error`).
- **2027-01-01:** Track 2 compiled cleanly (`clang -O3 -std=c99 -Wall -Wextra -Werror`). Fixed `d = 4` calibration assertion (`(108, [1,3,10,30])` has `6` edges / `MIS = 102`), deduplicated `geom6` (`top_k = 40`), fixed `R2_mult_Ic` schema key, and completed Track 2 (`197.87s`, exit `0`, `-W error`). Deleted transient binary `scratch/d6_beatty_orbit`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `Thm 144.1`: `H_{4,2} = Cbar_7^2[K_4]` (`196`v), `C_5^4` `minrk >= 20`, `H_f^F(Cbar_7^2) >= 14/3 > 4.4517` | proved (computer-assisted exact) | `track1_results.json` (`0` mismatches, `19,110` pairs) | pair-by-pair check in `check_track1` | `C_5`, `C_5^4`, `Cbar_7`, `Cbar_7^2` |
| Non-circulant `Cbar_7^2[K_3]` `r=14` & `Cbar_7^2[K_4]` `r=19` diverge into border-rank | numerical | `track1_results.json` (`max|M|=27..157`, `err>=2.69e-2`) | exact controls `r=15,20` (`max|M|=1.00`) | `G_27`, `Cbar_7^2`, `C_5^2[K_4]` |
| `d=6` block-circulant `F_29`/`F_2` (`r=19`), `242` quotients `C_7^2 -> H_2` (`theta >= 5.0`) | numerical / exact small-graph | `track1_results.json` (`0/500`, `0/200`, `0/500`, `0/250`, min `5.0`) | `CLARABEL` `theta(C_5)=sqrt(5)` | `C_5`, `C_7^2` |
| `d=6` `C12_negacyc_aff = 1,053 -> 1,056`, `1D geom N=1328 = 1,003 -> 1,037`, `2D_13x103 = 845 -> 1,076` | computer-assisted (exact IS) | `track2_results.json` (`0` conflicts) | `verify_independent_set` chunked pairwise | `d=3,4,5` (`PS382=355`) |

## Closing summary

Corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`). Move 144 tightened `Q5a`'s necessary test from `2,401`v down to the `196`-v subgraph `Cbar_7^{*2}[K_4]` (with `H_f^F(Cbar_7^2) >= 14/3` unconditionally proved, and all numerical/block-circulant/quotient probes negative at `r = 19`) and showed on `Q2` that unpolarized 2D non-cyclic seeds (`2D_13x103 -> 1,076`, `max_span = 21`) outperform rigid negacyclic (`1,056`) and 1D geometric Beatty (`1,037`) traps under unfrozen C99 BLS.
