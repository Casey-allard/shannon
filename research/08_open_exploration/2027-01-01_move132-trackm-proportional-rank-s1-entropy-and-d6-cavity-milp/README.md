# Move 132 — Seam `S6` Track M (`d = 6`), Seam `S1` Entropy Floor $\Delta_n(s)$, Cubic-Unit $\mathbb{Z}[2\cos\frac{2\pi}{7}]$ Phason Tori, & Exact `2^6`-Clique Cavity-MILP LNS

| Field | Value |
| :--- | :--- |
| Status | active |
| Started | 2027-01-01 |
| Question | Does Track M at proportional rank (6,3) beat Fekete/alpha*vt^3, how does S1's global-minimizer entropy floor Delta_n(s) scale across n=1..5 and s in (u1,1), and can cubic-unit Z[2cos(2pi/7)] phason tori or exact 2^6-clique cavity-MILP LNS break d=6 basin lock past 1,120? |
| Builds on | [`move131`](../2027-01-01_move131-kleinian-bispectrum-weighted-galois-amgm-and-shifted-complex-phason/README.md), [`trackm_simplex.py`](../2026-12-19_psd-signrank-and-trackm-nondnn/checks/trackm_simplex.py), [`06_A2_conv9_blueprint.md`](../2026-12-24_convocation9-post-move37-review-board-and-blackboard/memos/06_A2_conv9_blueprint.md), [`PROOF_NOTE_M91.md`](../2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md) |
| Assumption it breaks | Replaces decaying pointwise `N(k)>=1` upper cuts with global `n`-scaling Seams `S6` Track M (`(6,3)`) & `S1` ($\Delta_n(s)$), and replaces square `Z[i]` rounding / heuristic swaps with cubic-unit $\mathcal{O}_K$ Minkowski tori & exact `HiGHS` `2^6`-clique cavity-MILP LNS |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 132 results ([`REPORT_M132_TRACKM_S1_ENTROPY_AND_D6_CAVITY_MILP.md`](REPORT_M132_TRACKM_S1_ENTROPY_AND_D6_CAVITY_MILP.md)):**
  - **Theorem 132.1 (Track M `d = 6` Curve, `51.96s PASS`):** Exact `C_5` calibration `(2,1)=5, (4,2)=25, (6,3)=125` (`kkt<=1e-13`). On `C_7`, every `d = 6` mixed optimum (`k = 1..5`: `1276.42, 1237.32, 1227.87, 1221.59, 1217.58`) locks to the trivial `(1,0) × (5,k)` Fekete product (`(6,3) = 1227.873077`, `ratio/(alpha_3 vt^3) = 1.018922`, `log` second diffs strictly convex across `k=0..5`); `(3,1)` improved to `34.788180` (`+0.0633` vs prior).
  - **Theorem 132.2 (`S1` $\Delta_n(s)$ Phase Transition):** Exact `C_5` calibration `Delta=0` (`<=1.1e-16`). On `C_7` (`n=1..5`), **a razor-sharp crossover occurs at `s in (0.58, 0.60]`**: at `s = 0.56, 0.58`, `n = 5` locks onto `n = 2` fluid products (`Delta_5 = 0.2383, 0.2239`, roots `3.3117, 3.2905`), whereas at **`s = 0.60`**, blurred `I_367` breaks the `20^2 × 5` product (`root: 3.2746 -> 3.2767`, `supp: 2000 -> 664`, **`Delta_5: 0.1815 -> 0.0450`**), and `s = 0.65, 0.75` collapse toward `0` (`0.0135, 0.0032`).
  - **Theorem 132.3 (Cubic-Unit $\mathbb{Z}[2\cos\frac{2\pi}{7}]$ Phason Tori, `42.91s PASS`):** `d = 3` (`172` moduli): exact MIS `29` (`M = 41`). `d = 6` (`20` moduli, `1,600` pairs): **`988`** unshifted (`M = 1163`, `-11-4r-r^2`, `g = 3`), nearly tying M131's shifted `Z[i]` (`993`).
  - **Theorem 132.4 (Exact `HiGHS` `2^6`-Clique Cavity-MILP LNS):** `Z[i]_993` climbed **`993 -> 1,014 (+21)`** (`25/25` solved, `10` strict imp., `10` plateau drifts, `E_I: 2.265 -> 2.196`, unpolarized `ax0_span=10, max=14`); `I_33^2` (`1,089`), `I_367×I_3` (`1,101`), and `d6_M1120` (`1,120`, **`67/67` exact cavities solved, `0` imp.**) stayed locked at their initial sizes.
- **Next step:** Narrow `S1` upper-bound proofs strictly to **`s in (0.554958, 0.60)`**, and run a broader shifted cubic-unit $\mathcal{O}_K$ sweep + longer unpolarized `Z[i]_1014` cavity-MILP LNS on `d = 6` (on `wick` once `r4` releases CPU).

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M132_TRACKM_S1_ENTROPY_AND_D6_CAVITY_MILP.md` | Full results for Thms 132.1–132.4, tables, prior-art credits, honest scope | yes |
| `checks/check_track1_trackm_d6_and_s1_entropy_floor.py` | Track 1 standalone verifier (`PASS`, `-W error`, `51.96s`) | yes |
| `checks/check_track2_cubic_phason_and_d6_cavity_milp.py` | Track 2 standalone verifier (`PASS`, `-W error`, `42.91s`) | yes |
| `data/track1_results.json` | Track 1 curated JSON (`allow_nan=False`) | yes |
| `data/track2_results.json` | Track 2 curated JSON (`allow_nan=False`) | yes |

## Evidence

1. **Track 1 (`check_track1_trackm_d6_and_s1_entropy_floor.py`, `PASS`, `51.96s`):** `C_5` Track M & `S1` exact calibrations pass (`<= 1.1e-13`); complete `C_7` `d=6` Track M curve locks to `(1,0)×(5,k)` Fekete (`(6,3)=1227.873077`); `S1` $\Delta_n(s)$ pinpoints the sharp `n=5` crossover to `s in (0.58, 0.60]` (`Delta_5: 0.2239 -> 0.0450`).
2. **Track 2 (`check_track2_cubic_phason_and_d6_cavity_milp.py`, `PASS`, `42.91s`):** Cubic-unit $\mathcal{O}_K$ yields `29` (`d=3`) and `988` (`d=6`, unshifted); exact `HiGHS` `2^6`-clique cavity-MILP LNS lifts `Z[i]_993` to **`1,014 (+21)`** unpolarized and confirms `d6_M1120` is exact-cavity-optimal across `67/67` solved cavities.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M132.1` (Track M `d=6` curve & `(6,3)` Fekete lock)** | `computer-assisted` | `REPORT_M132` §1 | `checks/check_track1_trackm_d6_and_s1_entropy_floor.py` | `C_5 (2,1),(4,2),(6,3)` exact `PASS` |
| **`M132.2` (`S1` $\Delta_n(s)$ crossover at `(0.58, 0.60]`)** | `computer-assisted` | `REPORT_M132` §2 | `checks/check_track1_trackm_d6_and_s1_entropy_floor.py` | `C_5 n=2,4` `Delta=0` exact `PASS` |
| **`M132.3` (Cubic-unit $\mathbb{Z}[2\cos\frac{2\pi}{7}]$ phason tori)** | `computer-assisted (exact arithmetic)` | `REPORT_M132` §3 | `checks/check_track2_cubic_phason_and_d6_cavity_milp.py` | `d=3` exact MIS, `d=6` pairwise `PASS` |
| **`M132.4` (Exact `2^6`-clique cavity-MILP LNS)** | `computer-assisted (exact arithmetic)` | `REPORT_M132` §4 | `checks/check_track2_cubic_phason_and_d6_cavity_milp.py` | `4` independent `d=6` basins `PASS` |

## Reproduction

```sh
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move132-trackm-proportional-rank-s1-entropy-and-d6-cavity-milp/checks/check_track1_trackm_d6_and_s1_entropy_floor.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move132-trackm-proportional-rank-s1-entropy-and-d6-cavity-milp/checks/check_track2_cubic_phason_and_d6_cavity_milp.py
```

## Closing summary

Move 132 completes the `d = 6` Track M curve (locking `k = 1..5` to `(1,0) × (5,k)` Fekete with `(6,3) = 1,227.873077`), pinpoints Seam `S1`'s exact `n = 5` entropy-floor phase transition to `s ∈ (0.58, 0.60]` (`Delta_5: 0.2239 -> 0.0450`), discovers unshifted `988` cubic-unit $\mathbb{Z}[2\cos\frac{2\pi}{7}]$ phason packings at `d = 6`, and uses exact `HiGHS` `2^6`-clique cavity-MILP LNS to lift unpolarized `Z[i]_993` to `1,014 (+21)` while proving `d6_M1120` survives `67/67` exact cavities.
