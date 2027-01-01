# Move 140 — Weighted-Pentagon Primal/Dual Pinch (`P*`, `P_R`, `P_tiny`, `P_pair`) & `m = 4` Even-Parity `Conjecture 120.3` Ablation

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Can maximal-clique HiGHS MILP and `Z_k` cyclic orbits push `P*` and `P_R` powers (`k = 4..7`) toward Ocean (`367.5597`), how tightly does $S_3$-reduced `N_+ + TH'` pinch weighted pentagons at `k = 3`, and do `r in {0,2,4}` (and `mult == 1` `Sym` blocks) carry the full `m = 4` `Conjecture 120.3` jump? |
| Builds on | Step 19 `r3_dual_prover.md`, Move 139 (`REPORT_M139_SYM_C5_SCALING_PSTAR_AND_RARE_SPACER_CAPACITY.md`) |
| Assumption it breaks | Replaces pairwise-edge rare-spacer MILPs with maximal $2^k$-clique constraints + exact warm starts (`highspy`, `threads = 1`) and tests `Z_k`-cyclic asymmetry across 4 weighted pentagons; lifts `N_+ + TH'` from `k = 2` to $S_3$-reduced `k = 3` (`[35, 40, 10]`) with full raw `15,625`-cut audits; tests whether odd `r in {1, 3}` sectors are dispensable in `m = 4` `Conjecture 120.3`. |

## Current decision

**Status:** `active` (all three Move 140 tracks passed single-threaded under `-W error`, zero warnings; corridor unchanged at `3.258858884021 < Theta(C_7) <= 3.3176672073940954`).

- **What became provable / measured:**
  - **New exact `k = 4` weighted-pentagon records (Track 1, `highspy` maximal-$2^k$-clique MILP):**
    - **`P* = C_5[359,19,8,8,348]`:** `sp <= 3` **proven optimal (`17.89s`)** at **`18,172,109,761`** (`rate = 367.156599`, `c7 = 3.25814395`, `|IS| = 19`), full `625`v **`18,172,117,953`** (`rate = 367.156640`, `|IS| = 21`, nested histogram `{'0': 1, '1': 4, '2': 10, '3': 4, '4': 2}`, `26.61%` closed).
    - **`P_R = C_5[327,316,8,8,19]`:** `sp <= 2` **proven optimal (`4.60s`)** at **`12,619,324,481`** (`eff = 367.165283`, `c7 = 3.25815936`, `|IS| = 15`, `28.00%` closed — leads `P*` at `k = 4`!).
    - **`Z_k`-cyclic orbits** collapse to `<= 367.012` (`k = 4..7`) and unweighted-optimal `25`-ISs stay strictly below the asymmetric rare-spacer optima on all 4 weighted pentagons.
  - **Exact `k = 2` duals & $S_3$-reduced `k = 3` `N_+ + TH'` pinch (Track 2):**
    - `k = 2` `N_+ + TH'` hits exact $\alpha_w$ on all 4 weighted pentagons (`gap_rel = 1.2e-8`–`1.5e-7`, `me >= 4.1e-12`).
    - `k = 3` `N_+ + TH'` (`[35, 40, 10]`, all `15,625` raw cuts audited) kills **`97.4%`** (`P*`: `49,480,411` vs `49,475,407`), **`97.1%`** (`P_R`: `37,640,399` vs `37,635,823`), **`100%`** (`P_tiny`: `129.0000`), and **`85.0%`** (`P_pair`: `1,356.8686` vs `1,351`), speeding up `CLARABEL` `5–8x`. Per-letter gaps to $\vartheta_w$ shrink monotonically `k = 2 -> 3` (`0.501 -> 0.466` on `P*`, `0.495 -> 0.457` on `P_R`).
  - **Hypothesis refuted (`m = 4` even-parity ablation, Track 3A):** Dropping odd `r in {1, 3}` kills the entire `Conjecture 120.3` jump (`r in {0, 2, 4}` collapses to `TH'+Gal = 0.293333`, `N_+ = 0.361598` vs `0.364607 / 0.403046`). `u_2` is `0` active in all 12 subsets tested.
  - **Constant-type `C_GV` vs Marton (Track 3B):** `C_GV(Unif) = 0.510826 == ln(5/3)`. `P*`: `Marton = 0.141752`, `C_GV = 0.078808` (`M - GV = 0.062944`), `k = 4` gap `0.001176` nats/letter.
- **What changes next:** Push **asymmetric** `k = 5, 6` rare-spacer / skewed-type constructions on `P_R` and `P*` (seeded from the nested `1 + 4 + 10 + 4 + 2` `k = 4` motif, no `Z_k`-cyclic constraint), and keep mixed-parity sectors (with `u_1` cuts only) for any `m = 6` `Conjecture 120.3` SDP.

## Evidence

- **Full report:** [`REPORT_M140_PSTAR_CLIQUE_CPSAT_S3_NPLUS_AND_CROSS_PARITY_C5.md`](REPORT_M140_PSTAR_CLIQUE_CPSAT_S3_NPLUS_AND_CROSS_PARITY_C5.md)
- **Track 1 (`204.65s PASS`, `0` warnings):** [`check_track1_pstar_clique_cpsat_and_cyclic_orbits.py`](checks/check_track1_pstar_clique_cpsat_and_cyclic_orbits.py) · [`track1_results.json`](data/track1_results.json)
- **Track 2 (`244.52s PASS`, `0` warnings):** [`check_track2_pstar_s3_nplus_and_dual_cert.py`](checks/check_track2_pstar_s3_nplus_and_dual_cert.py) · [`track2_results.json`](data/track2_results.json)
- **Track 3 (`68.44s PASS`, `0` warnings):** [`check_track3_even_parity_c5_and_type_capacity.py`](checks/check_track3_even_parity_c5_and_type_capacity.py) · [`track3_results.json`](data/track3_results.json)

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| `P* k=4 sp<=3` `18,172,109,761` (`kOptimal`) & full `18,172,117,953` (`367.1566`) | computer-assisted (exact conflict + big-int) | `track1_results.json` | `verify_c5_pts` | `P* k=1..3` exact |
| `P_R k=4 sp<=2` `12,619,324,481` (`kOptimal`, `eff=367.1653`) | computer-assisted (exact conflict + big-int) | `track1_results.json` | `verify_c5_pts` | `P_R k=1..3` exact |
| `Z_k`-cyclic orbits `<=367.012` (`k=4..7`); `25`-IS strictly beaten | computer-assisted (exact) | `track1_results.json` | `verify_c5_pts` | `P*, P_R, P_tiny, P_pair` |
| `k=2` `N_++TH' == alpha_w` & `k=3` $S_3$ `N_++TH'` kills `85–100%` of `TH'-alpha_w` | numerical (dual-audited `k=2`, raw `15,625`-cut audited `k=3`) | `track2_results.json` | `check_track2...py` | `C_5_unw` + 4 weighted |
| Odd `r in {1,3}` essential at `m=4` (`r in {0,2,4}` drops to `0.293/0.362`); `u_2=0` | numerical (`optimal`/`optimal_inaccurate`) | `track3_results.json` | `check_track3...py` | `all = 0.3646/0.4030` |
| `C_GV(C_5; p_opt)` vs Marton (`P*: 0.0788 vs 0.1418`, `Unif = ln 5/3`) | numerical | `track3_results.json` | `check_track3...py` | `C_5_unw` exact |

## Closing summary

Move 140 remains `active` as the latest session anchor; Move 139 was marked `closed`. The corridor is unchanged. Track 1 advanced `k = 4` weighted pentagons to **`367.1566`** (`P*`, `|IS|=21`) and **`367.1653`** (`P_R`, `kOptimal` on `sp<=2`), while proving `Z_k`-cyclic symmetry kills the gain. Track 2 showed `N_+ + TH'` kills `97.4%` (`P*`) / `97.1%` (`P_R`) of the `k = 3` gap to $\alpha_w$ with shrinking per-letter gap to $\vartheta_w$. Track 3 refuted the even-parity reduction at `m = 4` (`r in {1, 3}` are essential; `u_2 = 0` everywhere).
