# Move 133 — Lovász $u_1$-Multiplicity Parseval Law, Narrow `S1` `n = 6`, Expanded Cubic-Unit $\mathcal{O}_K$, & Cross-Pollinated `BLS + Targeted 2^d-Clique Cavity-MILP` Hybrid

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Does the Lovasz u1-multiplicity Parseval law explain why s=1 variance minimization stalls, does S1 Delta_6(s) hold at s=0.58, and can cross-pollinating neutral BLS plateau walks with fault-line/u1-defect-targeted 2^d-clique cavity-MILP crack d=4=108 from random and push d=6 past 1,120? |
| Builds on | [`move132`](../2027-01-01_move132-trackm-proportional-rank-s1-entropy-and-d6-cavity-milp/README.md), [`cograph_bls.cpp`](../../../01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track1_cograph/cograph_bls.cpp), Move 114 Galois Non-Tiling |
| Assumption it breaks | Replaces `s = 1` box-multiplicity variance with the exact Lovász `s = u_1` Parseval defect law, extends `S1` to `n = 6`, and pairs fast neutral BLS plateau walks with fault-line/`|m_{u_1}-1|`/`max_m`-targeted exact `2^d`-clique cavity-MILP |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 133 results ([`REPORT_M133_U1_MULTIPLICITY_S1_N6_AND_BLS_CAVITY_MILP.md`](REPORT_M133_U1_MULTIPLICITY_S1_N6_AND_BLS_CAVITY_MILP.md)):**
  - **Theorem 133.1 (Lovász $u_1$-Multiplicity Parseval Law, `17.24s PASS`):** Exact Parseval identity (`<= 2.4e-16`) & exact all-$d$ bound $E_{u_1} \le 1 - M/\vartheta_p^d$ (`0` violations across `9` codes). `C5_2`, `C5_4_lin`, and **`C5_4_kf`** hit `E_{u_1} = 0.00000` (despite `s = 1` `var_m = 0.622–0.889`), whereas all `6` $C_7$ codes (`I_3..d6_M1120`) have **`0` exact zeros on $I^c$** and land exactly on the discrete algebraic floors $\delta_{\min}(d, m_{\max})$ (`0.10992, 0.10992, 0.00836, 0.00836, 0.00206, 0.00051`).
  - **Theorem 133.2 (Narrow `S1` `n = 6`):** At `s = 0.56, 0.58, 0.60`, `n = 6` locks onto `prod_2x2x2` (`root = 3.31200, 3.29216, 3.27461`, **`Delta_6 = 0.21568, 0.19734, 0.18153`**), keeping `s ∈ (0.554958, 0.60)` as the active `S1` upper window.
  - **Theorem 133.3 (`d = 4` Head-to-Head, `3` cold seeds, `3.0s`):** `min_s1` `[104, 105, 106]` (`mean 105.00`), `min_u1` `[104, 104, 103]` (`mean 103.67`), `neutral` `[105, 105, 105]` (`mean 105.00`), `hybrid` `[104, 105, 105]` (`mean 104.67`) — smooth 1-1 `min_u1` traps harder; single-seed `105 vs 106` is seed noise.
  - **Theorems 133.4 & 133.5 (Cubic-Unit $\mathcal{O}_K$ & `d = 6` Cross-Pollinated Hybrid, `80.14s PASS`):** `23` cyclic $\mathcal{O}_K$ moduli reproduce `988`; on unpolarized seeds, **both** BLS and targeted `2^6`-clique cavity-MILP contribute strict improvements: **`Z[i]_993 → 1,024 (+31)`** (`bls_imp=24, milp_imp=4, m1: 896→441`, `+10` over M132's cavity-only `1,014`) and **`O_K_988 → 1,004 (+16)`** (`bls_imp=12, milp_imp=4, m1: 973→529`). `I_367×I_3` (`1,101`) and `d6_M1120` (**`2,736` swaps + `50/50` targeted exact cavities, `0` imp.**) remain locked.
- **Next step:** Prove/test `S1` bounds inside **`s ∈ (0.554958, 0.60)`** and run longer C99/multi-core hybrid BLS + targeted `2^6`-clique cavity-MILP from `Z[i]_1024` / `O_K_1004` (on `wick` once `r4` frees CPU).

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M133_U1_MULTIPLICITY_S1_N6_AND_BLS_CAVITY_MILP.md` | Full proofs & tables for Thms 133.1–133.5, prior-art credits, honest scope | yes |
| `checks/check_track1_u1_multiplicity_law_and_s1_n6.py` | Track 1 standalone verifier (`PASS`, `-W error`, `17.24s`) | yes |
| `checks/check_track2_bls_cavity_milp_and_cubic_ok.py` | Track 2 standalone verifier (`PASS`, `-W error`, `80.14s`) | yes |
| `data/track1_results.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_results.json` | Track 2 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_u1_multiplicity_law_and_s1_n6.py`, `PASS`, `17.24s`):** Exact $u_1$-multiplicity Parseval law (`<= 2.4e-16`) & gap bound (`0` viol.) across `9` codes; `C_5` hits `0.00000` while all `6` $C_7$ codes hit exact algebraic floors; `S1` `n=6` locks to `prod_2x2x2` (`Delta_6 = 0.2157, 0.1973, 0.1815`).
2. **Track 2 (`check_track2_bls_cavity_milp_and_cubic_ok.py`, `PASS`, `80.14s`):** `d=4` 3-seed comparison shows `min_u1` worst (`103.67`) and `min_s1`/`neutral` tied (`105.00`); `d=6` hybrid lifts **`Z[i]_993→1,024 (+31)`** and **`O_K_988→1,004 (+16)`** with both engines contributing (`milp_imp=4` each), while `d6_M1120` survives `2,736` swaps + `50/50` targeted exact cavities.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M133.1` (Lovász $u_1$-multiplicity Parseval law & floors)** | `proved (written)` + `computer-assisted` | `REPORT_M133` §1 | `checks/check_track1_u1_multiplicity_law_and_s1_n6.py` | `C5_2/lin/kf` + `I_3..d6_M1120` `PASS` |
| **`M133.2` (Narrow `S1` `n=6` `prod_2x2x2` lock)** | `computer-assisted` | `REPORT_M133` §2 | `checks/check_track1_u1_multiplicity_law_and_s1_n6.py` | Supermult `PASS` |
| **`M133.3` (`d=4` 3-seed BLS/hybrid comparison)** | `computer-assisted (exact arithmetic)` | `REPORT_M133` §3 | `checks/check_track2_bls_cavity_milp_and_cubic_ok.py` | Pairwise IS verified `PASS` |
| **`M133.4–5` ($\mathcal{O}_K$ & `d=6` hybrid BLS+cavity-MILP)** | `computer-assisted (exact arithmetic)` | `REPORT_M133` §4 | `checks/check_track2_bls_cavity_milp_and_cubic_ok.py` | `4` basins pairwise IS `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move133-u1-multiplicity-law-s1-n6-and-bls-cavity-milp-hybrid/checks/check_track1_u1_multiplicity_law_and_s1_n6.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move133-u1-multiplicity-law-s1-n6-and-bls-cavity-milp-hybrid/checks/check_track2_bls_cavity_milp_and_cubic_ok.py
```

## Closing summary

Move 133 proves the exact Lovász $u_1$-multiplicity Parseval law ($E_{u_1} \le 1 - M/\vartheta_p^d$, separating `C_5 = 0` from all `6` $C_7$ codes hitting exact algebraic floors), shows `S1` `n = 6` stays on `prod_2x2x2` across `s ∈ [0.56, 0.60]` (`Delta_6 = 0.1815..0.2157`), benchmarks 3-seed `d = 4` BLS variants honestly (`min_u1` worst, `min_s1`/`neutral` tied at `105.00`), and demonstrates genuine `BLS + targeted 2^6-clique cavity-MILP` synergy on unpolarized `d = 6` seeds (`Z[i]_993 → 1,024`, `O_K_988 → 1,004`, while `d6_M1120` survives `2,736` swaps + `50/50` exact cavities).
