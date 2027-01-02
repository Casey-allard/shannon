# Move 143 — `Q5a` All-Field $\mathrm{minrk}(\overline{C_7}^{*3}) \ge 10$ Proof (`n = 4` Probe) & `Q2` $d = 6$ `S_401`-Lift / Lovász-Homotopy Audit

| Field | Value |
| :--- | :--- |
| Status | closed |
| Started | 2027-01-01 |
| Question | Test Q5a (all-field minrk(Cbar_7^{*3})>=10 proof + n=4 char-2 vs char-0 minrank probe) and Q2 (d=6 S_401-lift + Lovasz-homotopy global search & gap anatomy) |
| Builds on | [`docs/SOCRATIC_NOTEBOOK.md`](../../../docs/SOCRATIC_NOTEBOOK.md), [`r6_branchB.md`](../../06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchB.md), [`move142`](../2027-01-01_move142-gap-anatomy-fourier-realspace-g27-and-binary-leakage/README.md) |
| Assumption it breaks | Replaces `r6_branchB.md`'s open `n = 3` (`minrk <= 9`) target with exact blow-up bound `Thm 143.1` (`minrk >= 10` all fields), and replaces `m(u)`-guided `d = 6` search with exact `S_401..S_500 ⊠ C_7` lifts + Lovász-homotopy (`V_free` + slice balance) |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 143 results ([`REPORT_M143_Q5A_CBAR7_MINRANK_AND_Q2_D6_HOMOTOPY.md`](REPORT_M143_Q5A_CBAR7_MINRANK_AND_Q2_D6_HOMOTOPY.md)):**
  - **Track 1 (`Q5a`, `18.10s`, `PASS`):** Proved **`Thm 143.1`** (`H_n = {0,1}^{n-1} × Z_7` induces $\overline{C_7}[\overline{K_{2^{n-1}}}]$ inside $\overline{C_7}^{*n}$, giving $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n}) \ge \lceil 2^{n-1}\cdot 7/3\rceil$ for all fields $\mathbb{F}$). Unconditionally closes `n = 3` (`10 > 9.39281 = \bar{\vartheta}_7^3`) and pins **`n = 4` (`r = 19 < 19.81805`)** as the exact first live sub-$\bar{\vartheta}$ dimension. Exact `n = 2` calibration passes (`minrk = 5` across $\mathbb{F}_2, \mathbb{F}_3, \mathbb{F}_5, \mathbb{F}_7, \mathbb{R}$). Circulant probes yield `0` hits at `n = 3` (`k = 10..12`) and `n = 4` (`r = 19`: `0/800` $\mathbb{C}/\mathbb{F}_{29}$, `0/1,500` $\mathbb{F}_2$).
  - **Track 2 (`Q2`, `20.67s`, `PASS`):** Exact `HiGHS` lifts prove `alpha(S_M ⊠ C_7) == 1,101` (`Optimal`) for `S_367`, `S_401` (`V_free = 0.09020, 124` edges), `S_450` (`391` edges), and `S_500` (`641` edges), cleanly refuting the `S_401`-lift hypothesis. Single-threaded C99 Lovász-homotopy (`7` runs, `M_target = 1,150..1,220`) stalls at `385–457` edges (`982–1,001` polished; `gamma = 0` spontaneously polarizes to `span = 299`). Cavity-MILP polish leaves `S_lift_1101` at `1,101` (`18/18` solved, `0` improvements; `beat_1120 = False`, `beat_ocean_1198 = False`).

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M143_Q5A_CBAR7_MINRANK_AND_Q2_D6_HOMOTOPY.md` | Full results, `Thm 143.1` proof, tables, and conclusions | yes |
| `checks/check_track1_q5a_cbar7_or_minrank.py` | Track 1 standalone verifier (`PASS`, `-W error`, `18.10s`) | yes |
| `checks/d6_lovasz_homotopy.c` | Single-threaded C99 Lovász-homotopy solver on $C_7^{\boxtimes 6}$ | yes |
| `checks/check_track2_q2_d6_s401_lift_and_lovasz_homotopy.py` | Track 2 orchestrator, `HiGHS` lifts, pure-Python IS check, FFT gap anatomy (`PASS`, `20.67s`) | yes |
| `data/track1_results.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_results.json` | Track 2 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_q5a_cbar7_or_minrank.py`, `PASS`, `18.10s`):** All `H_n` pairs (`21, 91, 378, 1540`) + 2-factor `196`v + `C_5^{*3}` `20`v verified; `n = 2` pullback coloring `[10,10,10,10,9]` verified rank `5` over `F_2, F_3, F_5, F_7, R`; `n = 3` `I_33` translate cover `<= 15`, circulant probes `0` hits; `n = 4` `r = 19` circulant probes `0/800` (`C/F_29`), `0/1500` (`F_2`); `calibration_suite.run_selftest()` passed.
2. **Track 2 (`check_track2_q2_d6_s401_lift_and_lovasz_homotopy.py`, `PASS`, `20.67s`):** `clang -O3 -Wall -Wextra -std=c99` clean compile, binary deleted from `scratch/`; `HiGHS` `Optimal` `1,101` on `S_367, S_401, S_450, S_500`; `S_600` `1,086` (`Time limit`); `7` C99 homotopy runs `982..1,001` (`0` conflicts verified in pure Python); `18/18` cavity MILPs `1,101 -> 1,101`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M143.1` (`Thm 143.1`: $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*n}) \ge \lceil 2^{n-1}\cdot 7/3\rceil$)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M143` §1.1 | `checks/check_track1_q5a_cbar7_or_minrank.py` | `C_5^{*3}=10, n=2 minrk=5, calibration_suite` `PASS` |
| **`M143.2` (`n = 3, 4` circulant minrank probes)** | `computer-assisted (exact arithmetic)` | `REPORT_M143` §1.2 | `checks/check_track1_q5a_cbar7_or_minrank.py` | `F_2, F_3, F_5, F_7, F_29, C` `PASS` |
| **`M143.3` (`S_367..S_500 ⊠ C_7` exact `Optimal = 1,101` & Lovász-homotopy audit)** | `computer-assisted (exact arithmetic)` | `REPORT_M143` §2 | `checks/check_track2_q2_d6_s401_lift_and_lovasz_homotopy.py` | Pure-Python pairwise $C_7^{\boxtimes 6}$ `0`-edge check `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/checks/check_track1_q5a_cbar7_or_minrank.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move143-q5a-cbar7-or-minrank-and-q2-d6-s401-lovasz-homotopy/checks/check_track2_q2_d6_s401_lift_and_lovasz_homotopy.py
```

## Closing summary

Move 143 unconditionally closes `Q5a` at `n = 3` (`Thm 143.1`: $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*3}) \ge 10 > \bar{\vartheta}_7^3$ over all fields), pinning `n = 4, r = 19` (non-circulant) as the exact first live `Crack 2A` test, and cleanly closes the `S_401`-lift hypothesis on `Q2` (exact `HiGHS Optimal = 1,101` across `S_367..S_500`, short C99 Lovász-homotopy stalling at `385–457` edges and spontaneously polarizing to `span = 299` at `gamma = 0`). Certified corridor unchanged.
