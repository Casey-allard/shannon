# Move 125 — Complete $C_5 \boxtimes C_p \boxtimes C_q$, Quadratic $E_{(q^2+1)/q}^{\boxtimes 2}$ Rigidity & $C_5^{\boxtimes 3} \boxtimes C_p$ / $C_5 \boxtimes E_{11/3}$

| Field | Value |
| :--- | :--- |
| Status | closed (followed by [`move126`](../2027-01-01_move126-weighted-lovasz-curvature-legendre-hierarchy-and-signed-tiling/README.md)) |
| Started | 2027-01-01 |
| Question | Prove the complete all-$(p,q)$ formula for $\alpha(C_5 \boxtimes C_p \boxtimes C_q)$, linear-subgroup uniqueness & infinite two-parameter slack rigidity for $E_{(q^2+1)/q}^{\boxtimes 2}$, and exact all-$p$ laws for $C_5^{\boxtimes 3} \boxtimes C_p$ and $C_5 \boxtimes E_{11/3} \boxtimes C_p$ |
| Builds on | [`move124`](../2027-01-01_move124-odd-cycle-slack-invariant-and-all-p-phase-laws/README.md) |
| Assumption it breaks | Upgrades single-variable all-$p$ stabilization (Move 124) to **two-parameter Double-Stabilization** solving $C_5 \boxtimes C_p \boxtimes C_q$ for **all** odd pairs $(p, q) \ge (3, 3)$ and proves linear-in-$q$ odd-cycle slack rigidity $\sigma_{\mathrm{odd}}(E_{(q^2+1)/q}^{\boxtimes 2}) \ge q + 1$ for all odd $q \ge 3$ |

## Current decision

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Move 125 results ([`REPORT_M125_ALL_PQ_AND_QUADRATIC_RIGIDITY.md`](REPORT_M125_ALL_PQ_AND_QUADRATIC_RIGIDITY.md)):**
  - **Theorem 125.1 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Complete closed-form solution of $\alpha(C_5 \boxtimes C_p \boxtimes C_q)$ for **all odd $3 \le p \le q$** via exact `C_5 ⊠ C_9` transition (`p_0 = 9`, `40`-IS) and Double-Stabilization (verified directly for `(9,9)..(13,13)` = `40, 49, 58, 60, 71, 84` and `p = 3` boundaries).
  - **Theorem 125.2 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Exact permutation classification of all $p$-ISs of $E_{(q^2+1)/q}^{\boxtimes 2}$ for `q = 2..5` (`10, 20, 34, 52 = 2p`, `100%` linear cosets, exact overlap histograms); full slack-0 census for `q = 2, 3`; $\sigma_{\mathrm{odd}} \ge 3$ for even `q = 2, 4` (isolated-$K_2$ proof); unconditional zero-computer **$\sigma_{\mathrm{odd}} \ge q + 1$ for ALL odd $q \ge 3$** ($K_q$-window proof); exact **$\alpha(E_{10/3}^{\boxtimes 2} \boxtimes C_5) = 20$** (slack `10 = alpha`).
  - **Theorem 125.3 (`proved (written)` + `computer-assisted (exact arithmetic)`):** Zero-computer **$\alpha(C_5^{\boxtimes 3} \boxtimes C_p) = 5p$** for all odd $p \ge 5$ (verified `p=5..13`); exact **`C_5 ⊠ E_{11/3}`** transition **`p_0 = 13`** (`45`-IS, matching `C_5 ⊠ C_7`!).
- **Honest scope note:** In `REPORT_M125` §2.1, the full permutation-uniqueness classification of $E_{(q^2+1)/q}^{\boxtimes 2}$ is rigorously verified for `q = 2..5` (not yet proved for arbitrary `q >= 6` without assuming permutation structure); the odd-$q$ lower bound $\sigma_{\mathrm{odd}} \ge q + 1$ is 100% unconditional for **all** odd $q \ge 3$.
- **Next step (`Move 126`):** Target the open **self-contained** algebraic proof of `E_{(q^2+1)/q}^2` coset uniqueness for all $q \ge 6$ (AND check the non-$C_5$ product **`C_7 ⊠ C_9`** exact transition threshold — is $p_0(C_7 \boxtimes C_9) > 25$?!) OR pivot back directly to growing-dimension **$\Theta(C_7)$** rate bounds (`S1`/`S4`) using the `M122–M125` cross-cycle insights.

### Independent question

Why do `C_5 ⊠ C_7` and `C_5 ⊠ E_{11/3}` both hit the exact same transition threshold `p_0 = 13`, while `C_5 ⊠ C_9` jumps down to `p_0 = 9` and `C_5 ⊠ E_{10/3}` jumps down to `p_0 = 5` (`sigma_odd = 0`)?

## Folder layout

| Path | What goes here | Committed? |
| :--- | :--- | :--- |
| `README.md` | This file: Current decision, Evidence, Claims, Reproduction | yes |
| `REPORT_M125_ALL_PQ_AND_QUADRATIC_RIGIDITY.md` | Proofs of Theorems 125.1–125.3, Lovász table, and honest scope notes | yes |
| `checks/check_track1_c5_cp_cq_and_c5cube.py` | Track 1 standalone verifier (`PASS`, `exit 0` under `-W error`, `4.50s`) | yes |
| `checks/check_track2_quadratic_epq_rigidity.py` | Track 2 standalone verifier (`PASS`, `exit 0` under `-W error`, `0.35s`) | yes |

## Evidence

1. **Track 1 (`check_track1_c5_cp_cq_and_c5cube.py`, `PASS`, `4.50s`):** Exhaustive `C_5 ⊠ C_9` (`560` bit-0 hits -> `p_0 = 9`, `40`-IS, `z = 8`); Double-Stabilization verified directly for `(9,9)..(13,13)` = `40, 49, 58, 60, 71, 84` plus `p = 3` boundaries; zero-computer `C_5^3 ⊠ C_p = 5p` verified for `p = 5..13`; exhaustive `C_5 ⊠ E_{11/3}` (`5,136` bit-0 hits -> `p_0 = 13`, `45`-IS, `z = 12`).
2. **Track 2 (`check_track2_quadratic_epq_rigidity.py`, `PASS`, `0.35s`):** Exact permutation backtracking for `q = 2..5` (`10, 20, 34, 52 = 2p`, `100%` linear cosets, exact ALL-pair overlap histograms); full slack-0 census for `q = 2, 3`; exact `alpha(E_{10/3}^2 ⊠ C_5) = 20`; exact `CLARABEL` Lovász theta table for `q = 2..6`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| **`M125.1` (Theorem 125.1: Complete all-$(p,q)$ formula for $\alpha(C_5 \boxtimes C_p \boxtimes C_q)$)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M125` §1 | `check_track1_c5_cp_cq_and_c5cube.py` Part A | `p=3,5,7,9,11,13` |
| **`M125.2` (Theorem 125.2: $E_{(q^2+1)/q}^{\boxtimes 2}$ uniqueness `q=2..5`, $\sigma_{\mathrm{odd}} \ge 3$ even `q=2,4`, $\sigma_{\mathrm{odd}} \ge q+1$ ALL odd $q \ge 3$, `E_{10/3}^2 ⊠ C_5 = 20`)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M125` §2 | `check_track2_quadratic_epq_rigidity.py` | `q = 2..6` |
| **`M125.3` (Theorem 125.3: $C_5^{\boxtimes 3} \boxtimes C_p = 5p$ $\forall$ odd $p \ge 5$, `C_5 ⊠ E_{11/3}` `p_0 = 13`)** | `proved (written)` + `computer-assisted (exact arithmetic)` | `REPORT_M125` §3 | `check_track1_c5_cp_cq_and_c5cube.py` Parts B–C | `p = 5..13`, `E_{11/3}` |

## Reproduction

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move125-complete-c5-cp-cq-and-quadratic-epq-uniqueness/checks/check_track1_c5_cp_cq_and_c5cube.py
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2027-01-01_move125-complete-c5-cp-cq-and-quadratic-epq-uniqueness/checks/check_track2_quadratic_epq_rigidity.py
```

## Closing summary

*(Active — awaiting Move 126 decision: `C_7 ⊠ C_9` / `q >= 6` algebraic uniqueness vs direct growing-dimension $\Theta(C_7)$ attack.)*
